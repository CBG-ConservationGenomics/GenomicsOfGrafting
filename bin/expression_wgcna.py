#!/usr/bin/env python3
"""Prepare, collect, and report WGCNA for one study at a time.

Groups are (study_id, species_id). Samples are never pooled across studies
or species. A group smaller than --min-samples is written as skipped. The
Spearman neighborhood in network_edges.tsv is left as it is.

The matrix handed to R is log2(median-of-ratios count + 1) for genes that
are expressed in the group and have variance above a small cutoff. R runs
pickSoftThreshold and writes module membership, eigengenes, the power, and
the eigengene-versus-class table.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from expression_common import locus_key, read_tsv, variance, write_tsv
from expression_de import load_counts, size_factors
from expression_manifest import CURATED_CLASSES
from expression_network import sample_groups
from expression_timecourse import format_hour, to_hours
from gff_genes import annotation_maps
from write_summary_pages import esc, mix, page, refresh_report_nav


DEFAULT_MIN_SAMPLES = 15
MIN_VARIANCE = 1e-4
MIN_GENES = 4
MAX_MODULE_GENES = 40
MAX_MODULE_TERMS = 25
MAX_LINKS_PER_GENE = 8
MIN_ADJACENCY = 0.02
UNASSIGNED_MODULES = {"grey", "gray"}
WAIT_NOTE = "class correlation waited for the sample sheet"
ONE_CLASS_NOTE = "only one graft class is filled, so the eigengene correlation was not estimated"
COLOR_ID_NOTE = (
    "WGCNA assigns arbitrary color names (such as turquoise or blue) as module IDs; "
    "a color carries no biological meaning. Interpret each module using its gene annotations, "
    "enriched GO terms, and eigengene behavior across experimental conditions. "
    "Grey is the unassigned set."
)

GROUP_FIELDS = (
    "study_id",
    "species_id",
    "n_samples",
    "min_samples",
    "n_genes",
    "status",
    "reason",
)
MODULE_FIELDS = ("study_id", "species_id", "gene_id", "module", "kME", "is_target")
EIGEN_FIELDS = ("study_id", "species_id", "sample", "module", "eigengene")
POWER_FIELDS = (
    "study_id",
    "species_id",
    "n_samples",
    "n_genes",
    "power",
    "scale_free_r2",
    "mean_connectivity",
    "power_note",
)
TRAIT_FIELDS = (
    "study_id",
    "species_id",
    "module",
    "control_class",
    "correlation",
    "pvalue",
    "n_samples",
    "note",
)
LINK_FIELDS = ("study_id", "species_id", "module", "gene_a", "gene_b", "adjacency")
ENRICHMENT_FIELDS = (
    "study_id",
    "species_id",
    "module",
    "go_id",
    "term",
    "n_module",
    "module_annotated",
    "n_background",
    "background_annotated",
    "fold_enrichment",
    "pvalue",
    "fdr",
)
SUMMARY_FIELDS = (
    "study_id",
    "species_id",
    "module",
    "n_genes",
    "n_targets",
    "target_genes",
    "top_hub_genes",
    "top_go_terms",
    "top_correlation",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    prepare_cmd = commands.add_parser("prepare")
    prepare_cmd.add_argument("--counts", required=True)
    prepare_cmd.add_argument("--samples", required=True)
    prepare_cmd.add_argument("--min-samples", type=int, default=DEFAULT_MIN_SAMPLES)
    prepare_cmd.add_argument("--out-dir", required=True)

    assemble_cmd = commands.add_parser("assemble")
    assemble_cmd.add_argument("--groups", required=True)
    assemble_cmd.add_argument("--results", required=True)
    assemble_cmd.add_argument("--samples", default="", help="Sample sheet for eigengene condition/time profiles")
    assemble_cmd.add_argument("--gff", nargs="*", default=[], help="<species>.gff3 files for gene annotations and GO terms")
    assemble_cmd.add_argument("--targets", default="")
    assemble_cmd.add_argument("--plan", default="")
    assemble_cmd.add_argument("--out-dir", required=True)
    assemble_cmd.add_argument("--report-dir", default="")
    return parser.parse_args()


def graft_class(row: dict) -> str:
    """Class used for the eigengene correlation.

    control_class wins when it is filled. The analysis sheet stores that
    same label in condition once the manifest has been curated.
    """
    explicit = (row.get("control_class") or "").strip()
    if explicit:
        return explicit
    condition = (row.get("condition") or "").strip()
    if condition in CURATED_CLASSES:
        return condition
    return ""


def group_slug(study_id: str, species_id: str) -> str:
    raw = f"{study_id}__{species_id}" if species_id else (study_id or "unassigned")
    slug = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in raw).strip("_")
    return slug or "group"


def _unique_slugs(pairs: list[tuple[str, str]]) -> dict[tuple[str, str], str]:
    used: set[str] = set()
    slugs = {}
    for pair in pairs:
        base = group_slug(*pair)
        slug = base
        suffix = 2
        while slug in used:
            slug = f"{base}_{suffix}"
            suffix += 1
        used.add(slug)
        slugs[pair] = slug
    return slugs


def _expressed_matrix(
    genes: list[str],
    matrix: list[list[float]],
    indexes: list[int],
) -> tuple[list[str], list[list[float]]]:
    """Genes with counts in this group, variance kept, then log2 normalized."""
    seen: set[str] = set()
    kept_genes: list[str] = []
    kept_rows: list[list[float]] = []
    for gene, row in zip(genes, matrix):
        if gene in seen:
            continue
        values = [row[index] for index in indexes]
        if all(value == 0.0 for value in values):
            continue
        if variance(values) < MIN_VARIANCE:
            continue
        seen.add(gene)
        kept_genes.append(gene)
        kept_rows.append(values)
    if not kept_rows:
        return kept_genes, []
    factors = size_factors(kept_rows)
    logged = []
    for row in kept_rows:
        logged.append(
            [
                math.log2((value / factor if factor else value) + 1.0)
                for value, factor in zip(row, factors)
            ]
        )
    return kept_genes, logged


def prepare(counts_path: str, samples_path: str, out_dir: str, min_samples: int = DEFAULT_MIN_SAMPLES) -> list[dict]:
    dest = Path(out_dir)
    group_root = dest / "groups"
    group_root.mkdir(parents=True, exist_ok=True)
    genes, samples, matrix = load_counts(counts_path)
    sheet = read_tsv(samples_path)
    by_sample = {row.get("sample") or "": row for row in sheet}
    grouped = sample_groups(samples, sheet)
    slugs = _unique_slugs(list(grouped))
    rows = []
    for (study_id, species_id), indexes in grouped.items():
        sample_names = [samples[index] for index in indexes]
        kept_genes, logged = _expressed_matrix(genes, matrix, indexes)
        n_samples = len(indexes)
        n_genes = len(kept_genes)
        if n_samples < min_samples:
            status = "skipped"
            reason = f"fewer than {min_samples} samples"
        elif n_genes < MIN_GENES:
            status = "skipped"
            reason = f"fewer than {MIN_GENES} genes with variance across the samples"
        else:
            status = "run"
            reason = ""
        record = {
            "study_id": study_id,
            "species_id": species_id,
            "n_samples": str(n_samples),
            "min_samples": str(min_samples),
            "n_genes": str(n_genes),
            "status": status,
            "reason": reason,
        }
        rows.append(record)
        label = f"{study_id} {species_id}".strip()
        if status == "skipped":
            print(f"[wgcna] skip {label}: {reason} ({n_samples} samples)", flush=True)
            continue
        print(f"[wgcna] run {label}: {n_samples} samples, {n_genes} genes", flush=True)
        folder = group_root / slugs[(study_id, species_id)]
        folder.mkdir(parents=True, exist_ok=True)
        matrix_rows = []
        for gene, values in zip(kept_genes, logged):
            row = {"gene_id": gene}
            for sample, value in zip(sample_names, values):
                row[sample] = f"{value:.6g}"
            matrix_rows.append(row)
        write_tsv(folder / "matrix.tsv", matrix_rows, ["gene_id", *sample_names])
        write_tsv(
            folder / "samples.tsv",
            [
                {"sample": sample, "control_class": graft_class(by_sample.get(sample, {}))}
                for sample in sample_names
            ],
            ("sample", "control_class"),
        )
        write_tsv(
            folder / "meta.tsv",
            [
                {
                    "study_id": study_id,
                    "species_id": species_id,
                    "n_samples": str(n_samples),
                    "n_genes": str(n_genes),
                }
            ],
            ("study_id", "species_id", "n_samples", "n_genes"),
        )
    if not rows:
        print("[wgcna] no sample groups in the count matrix", flush=True)
    write_tsv(dest / "wgcna_groups.tsv", rows, GROUP_FIELDS)
    return rows


def _result_dirs(path: Path) -> list[Path]:
    if not path.is_dir():
        return []
    return sorted(item for item in path.iterdir() if item.is_dir() and (item / "meta.tsv").is_file())


def _one(path: Path) -> dict:
    rows = read_tsv(path)
    if not rows:
        raise SystemExit(f"[wgcna] {path} has no rows")
    return rows[0]


def _target_keys(targets: list[dict], species_id: str) -> dict[str, str]:
    names: dict[str, str] = {}
    for row in targets:
        row_species = (row.get("species_id") or "").strip()
        if species_id and row_species and row_species != species_id:
            continue
        label = (row.get("gene") or row.get("locus_id") or "").strip()
        for value in (row.get("locus_id") or "", row.get("protein_id") or "", row.get("sequence_id") or ""):
            key = locus_key(value)
            if key and key not in names:
                names[key] = label or key
    return names


def _pearson(left: list[float], right: list[float]) -> float:
    count = len(left)
    if count < 3 or len(right) != count:
        return 0.0
    mean_left = sum(left) / count
    mean_right = sum(right) / count
    numerator = sum((a - mean_left) * (b - mean_right) for a, b in zip(left, right))
    left_scale = math.sqrt(sum((a - mean_left) ** 2 for a in left))
    right_scale = math.sqrt(sum((b - mean_right) ** 2 for b in right))
    if left_scale == 0 or right_scale == 0:
        return 0.0
    return numerator / (left_scale * right_scale)


def _signed_adjacency(correlation: float, power: int) -> float:
    """WGCNA signed adjacency: (0.5 + 0.5 * cor) ^ power."""
    base = 0.5 + 0.5 * max(-1.0, min(1.0, correlation))
    return base ** power


def _kme(row: dict) -> float:
    try:
        return abs(float(row.get("kME") or 0))
    except ValueError:
        return 0.0


def _log_matrix(path: Path) -> dict[str, list[float]]:
    rows = read_tsv(path)
    if not rows:
        return {}
    samples = [key for key in rows[0] if key and key != "gene_id"]
    matrix: dict[str, list[float]] = {}
    for row in rows:
        gene = (row.get("gene_id") or "").strip()
        if not gene:
            continue
        values = []
        for sample in samples:
            try:
                values.append(float(row.get(sample) or 0))
            except ValueError:
                values.append(0.0)
        matrix[gene] = values
    return matrix


def module_edges(directory: Path, membership: list[dict], power_text: str) -> list[dict]:
    """Signed adjacency among the genes drawn for each WGCNA module.

    Grey is the unassigned set and is not linked. Each module keeps its
    characterized genes and the highest-|kME| genes, capped, then the
    strongest adjacencies at the soft-threshold power.
    """
    try:
        power = int(float(power_text))
    except ValueError:
        return []
    if power < 1 or not membership:
        return []
    matrix_path = directory / "matrix.tsv"
    if not matrix_path.is_file():
        return []
    matrix = _log_matrix(matrix_path)
    if not matrix or len(next(iter(matrix.values()))) < 3:
        return []
    by_module: dict[str, list[dict]] = {}
    for row in membership:
        module = (row.get("module") or "").strip()
        gene = (row.get("gene_id") or "").strip()
        if not module or not gene or module.lower() in UNASSIGNED_MODULES or gene not in matrix:
            continue
        by_module.setdefault(module, []).append(row)
    links = []
    study_id = membership[0].get("study_id") or ""
    species_id = membership[0].get("species_id") or ""
    for module, rows in by_module.items():
        targets = sorted((row for row in rows if row.get("is_target") == "yes"), key=lambda row: (-_kme(row), row.get("gene_id") or ""))
        others = sorted((row for row in rows if row.get("is_target") != "yes"), key=lambda row: (-_kme(row), row.get("gene_id") or ""))
        chosen = [row.get("gene_id") or "" for row in (targets + others)[:MAX_MODULE_GENES]]
        scores: dict[str, list[tuple[float, str]]] = {gene: [] for gene in chosen}
        for index, left in enumerate(chosen):
            for right in chosen[index + 1 :]:
                adjacency = _signed_adjacency(_pearson(matrix[left], matrix[right]), power)
                scores[left].append((adjacency, right))
                scores[right].append((adjacency, left))
        seen: set[tuple[str, str]] = set()
        for gene, partners in scores.items():
            partners.sort(key=lambda item: (-item[0], item[1]))
            for adjacency, other in partners[:MAX_LINKS_PER_GENE]:
                if adjacency < MIN_ADJACENCY:
                    continue
                pair = tuple(sorted((gene, other)))
                if pair in seen:
                    continue
                seen.add(pair)
                links.append(
                    {
                        "study_id": study_id,
                        "species_id": species_id,
                        "module": module,
                        "gene_a": pair[0],
                        "gene_b": pair[1],
                        "adjacency": f"{adjacency:.4f}",
                    }
                )
    return links


def assemble(
    groups: list[dict],
    results_dir: str,
    targets: list[dict],
) -> tuple[list[dict], list[dict], list[dict], list[dict], list[dict]]:
    found = {}
    for directory in _result_dirs(Path(results_dir)):
        meta = _one(directory / "meta.tsv")
        key = (meta.get("study_id") or "", meta.get("species_id") or "")
        found[key] = directory
    modules: list[dict] = []
    eigengenes: list[dict] = []
    power_rows: list[dict] = []
    traits: list[dict] = []
    links: list[dict] = []
    for group in groups:
        key = (group.get("study_id") or "", group.get("species_id") or "")
        if group.get("status") != "run":
            power_rows.append(
                {
                    "study_id": key[0],
                    "species_id": key[1],
                    "n_samples": group.get("n_samples") or "",
                    "n_genes": group.get("n_genes") or "",
                    "power": "",
                    "scale_free_r2": "",
                    "mean_connectivity": "",
                    "power_note": group.get("reason") or "",
                }
            )
            continue
        directory = found.get(key)
        if directory is None:
            raise SystemExit(
                f"[wgcna] {key[0]} {key[1]} passed the sample gate but has no WGCNA result"
            )
        names = _target_keys(targets, key[1])
        power = _one(directory / "power.tsv")
        power_rows.append(
            {
                "study_id": key[0],
                "species_id": key[1],
                "n_samples": power.get("n_samples") or group.get("n_samples") or "",
                "n_genes": power.get("n_genes") or group.get("n_genes") or "",
                "power": power.get("power") or "",
                "scale_free_r2": power.get("scale_free_r2") or "",
                "mean_connectivity": power.get("mean_connectivity") or "",
                "power_note": power.get("power_note") or "",
            }
        )
        membership = read_tsv(directory / "membership.tsv")
        if not membership:
            raise SystemExit(f"[wgcna] {directory / 'membership.tsv'} has no rows")
        for row in membership:
            gene_id = (row.get("gene_id") or "").strip()
            modules.append(
                {
                    "study_id": key[0],
                    "species_id": key[1],
                    "gene_id": gene_id,
                    "module": row.get("module") or "",
                    "kME": row.get("kME") or "",
                    "is_target": "yes" if locus_key(gene_id) in names else "no",
                }
            )
        links.extend(
            module_edges(
                directory,
                [row for row in modules if (row["study_id"], row["species_id"]) == key],
                power.get("power") or "",
            )
        )
        eigen_rows = read_tsv(directory / "eigengenes.tsv")
        if not eigen_rows:
            raise SystemExit(f"[wgcna] {directory / 'eigengenes.tsv'} has no rows")
        for row in eigen_rows:
            eigengenes.append(
                {
                    "study_id": key[0],
                    "species_id": key[1],
                    "sample": row.get("sample") or "",
                    "module": row.get("module") or "",
                    "eigengene": row.get("eigengene") or "",
                }
            )
        trait_rows = read_tsv(directory / "traits.tsv")
        if not trait_rows:
            raise SystemExit(f"[wgcna] {directory / 'traits.tsv'} has no rows")
        for row in trait_rows:
            traits.append(
                {
                    "study_id": key[0],
                    "species_id": key[1],
                    "module": row.get("module") or "",
                    "control_class": row.get("control_class") or "",
                    "correlation": row.get("correlation") or "",
                    "pvalue": row.get("pvalue") or "",
                    "n_samples": row.get("n_samples") or "",
                    "note": row.get("note") or "",
                }
            )
    modules.sort(key=lambda row: (row["study_id"], row["species_id"], row["is_target"] != "yes", row["gene_id"]))
    return modules, eigengenes, power_rows, traits, links


def _number(value: str, digits: int = 3) -> str:
    text = (value or "").strip()
    if not text:
        return ""
    try:
        number = float(text)
    except ValueError:
        return text
    if digits == 3 and abs(number) < 0.001 and number != 0:
        return f"{number:.1e}"
    return f"{number:.{digits}f}"


def load_dendrograms(results_dir: str) -> dict[tuple[str, str], list[dict]]:
    """Per (study_id, species_id): blocks of {merge, heights, leaves} written by expression_wgcna.R."""
    found: dict[tuple[str, str], list[dict]] = {}
    for directory in _result_dirs(Path(results_dir)):
        merges = read_tsv(directory / "dendrogram.tsv")
        leaves = read_tsv(directory / "dendrogram_leaves.tsv")
        if not merges or not leaves:
            continue
        meta = _one(directory / "meta.tsv")
        key = (meta.get("study_id") or "", meta.get("species_id") or "")
        blocks: dict[str, dict] = {}
        for row in merges:
            block = blocks.setdefault(row.get("block") or "1", {"merge": [], "leaves": []})
            try:
                block["merge"].append((int(row["step"]), int(row["left"]), int(row["right"]), float(row["height"])))
            except (KeyError, TypeError, ValueError):
                continue
        for row in leaves:
            block = blocks.setdefault(row.get("block") or "1", {"merge": [], "leaves": []})
            try:
                leaf, position = int(row["leaf"]), int(row["position"])
            except (KeyError, TypeError, ValueError):
                continue
            block["leaves"].append(
                {
                    "leaf": leaf,
                    "position": position,
                    "gene_id": row.get("gene_id") or "",
                    "dynamic": row.get("dynamic") or "",
                    "merged": row.get("merged") or "",
                    "dynamic_hex": row.get("dynamic_hex") or "#999999",
                    "merged_hex": row.get("merged_hex") or "#999999",
                }
            )
        ordered = []
        for name in sorted(blocks, key=lambda b: int(b) if b.isdigit() else 0):
            block = blocks[name]
            block["merge"].sort()
            if len(block["leaves"]) >= 2 and len(block["merge"]) == len(block["leaves"]) - 1:
                ordered.append({"block": name, "merge": block["merge"], "leaves": block["leaves"]})
        if ordered:
            found[key] = ordered
    return found


def _color_runs(leaves: list[dict], field: str) -> list[tuple[int, int, str, str]]:
    """(first position, last position, hex, module) runs along the dendrogram order."""
    ordered = sorted(leaves, key=lambda leaf: leaf["position"])
    runs: list[tuple[int, int, str, str]] = []
    for leaf in ordered:
        color, name = leaf[f"{field}_hex"], leaf[field]
        if runs and runs[-1][2] == color:
            runs[-1] = (runs[-1][0], leaf["position"], color, name)
        else:
            runs.append((leaf["position"], leaf["position"], color, name))
    return runs


def dendrogram_svg(block: dict, width: int = 1000, tree_height: int = 300) -> str:
    """WGCNA-style gene dendrogram (1 - TOM) above Dynamic Tree Cut and merged module color bars."""
    merge = block["merge"]
    leaves = block["leaves"]
    n = len(leaves)
    left_pad, right_pad, top_pad = 128, 12, 14
    plot_w = width - left_pad - right_pad
    bar_h, bar_gap = 22, 6
    heights = [h for _s, _l, _r, h in merge]
    h_min, h_max = min(heights), max(heights)
    span = (h_max - h_min) or 1.0
    hang = 0.03 * span
    low = h_min - hang

    def y_of(value: float) -> float:
        return top_pad + (h_max - value) / (h_max - low) * tree_height

    def x_of(position: float) -> float:
        return left_pad + (position - 0.5) / n * plot_w

    leaf_x = {leaf["leaf"]: x_of(leaf["position"]) for leaf in leaves}
    node_x: dict[int, float] = {}
    node_h: dict[int, float] = {}
    parts: list[str] = []
    for step, left, right, height in merge:
        ends = []
        for child in (left, right):
            if child < 0:
                ends.append((leaf_x.get(-child, left_pad), height - hang))
            else:
                ends.append((node_x.get(child, left_pad), node_h.get(child, height)))
        (xl, hl), (xr, hr) = ends
        node_x[step] = (xl + xr) / 2.0
        node_h[step] = height
        top = y_of(height)
        parts.append(f"M{xl:.1f} {y_of(hl):.1f}V{top:.1f}H{xr:.1f}V{y_of(hr):.1f}")
    stroke = 0.35 if n > 2000 else (0.6 if n > 300 else 1.0)
    svg = [
        f'<svg class="wgcna-dendro" viewBox="0 0 {width} {top_pad + tree_height + 2 * (bar_h + bar_gap) + 34}" '
        f'role="img" aria-label="Gene dendrogram and module colors, block {esc(block["block"])}">'
        f'<path d="{"".join(parts)}" fill="none" stroke="#1c1915" stroke-width="{stroke}"/>'
    ]
    for i in range(5):
        value = low + (h_max - low) * i / 4
        y = y_of(value)
        svg.append(
            f'<line x1="{left_pad - 6}" y1="{y:.1f}" x2="{left_pad - 2}" y2="{y:.1f}" stroke="#5e584e"/>'
            f'<text x="{left_pad - 9}" y="{y + 3:.1f}" text-anchor="end" font-size="10" fill="#5e584e">{value:.2f}</text>'
        )
    svg.append(
        f'<line x1="{left_pad - 2}" y1="{top_pad}" x2="{left_pad - 2}" y2="{top_pad + tree_height}" stroke="#5e584e"/>'
        f'<text transform="translate(16 {top_pad + tree_height / 2:.0f}) rotate(-90)" text-anchor="middle" '
        'font-size="11" fill="#5e584e">Height (1 − TOM)</text>'
    )
    y = top_pad + tree_height + bar_gap
    for field, label in (("dynamic", "Dynamic Tree Cut"), ("merged", "Merged dynamic")):
        svg.append(
            f'<text x="{left_pad - 8}" y="{y + bar_h / 2 + 4:.1f}" text-anchor="end" font-size="11" fill="#1c1915">{label}</text>'
        )
        half = plot_w / n / 2
        for first, last, color, name in _color_runs(leaves, field):
            x0 = x_of(first) - half
            x1 = x_of(last) + half
            svg.append(
                f'<rect x="{x0:.1f}" y="{y}" width="{max(0.4, x1 - x0):.1f}" height="{bar_h}" fill="{esc(color)}">'
                f"<title>{esc(name)}: {last - first + 1} genes</title></rect>"
            )
        svg.append(
            f'<rect x="{left_pad}" y="{y}" width="{plot_w}" height="{bar_h}" fill="none" stroke="rgba(0,0,0,0.25)"/>'
        )
        y += bar_h + bar_gap
    svg.append("</svg>")
    return "".join(svg)


def _dendrogram_html(
    groups: list[dict],
    dendrograms: dict[tuple[str, str], list[dict]] | None,
    plan_by: dict[str, dict],
) -> str:
    ran = [(g.get("study_id") or "", g.get("species_id") or "") for g in groups if g.get("status") == "run"]
    if not ran:
        return ""
    dendrograms = dendrograms or {}
    figures = []
    for key in ran:
        blocks = dendrograms.get(key) or []
        if not blocks:
            figures.append(
                f"<h3>{_study_label(key[0], plan_by)} · {esc(key[1])}</h3>"
                '<p class="note">No dendrogram was saved for this run. It is written on the next WGCNA run.</p>'
            )
            continue
        for block in blocks:
            leaves = block["leaves"]
            dynamic = len({leaf["dynamic"] for leaf in leaves if leaf["dynamic"] not in UNASSIGNED_MODULES})
            merged = len({leaf["merged"] for leaf in leaves if leaf["merged"] not in UNASSIGNED_MODULES})
            block_note = f" · block {esc(block['block'])} of {len(blocks)}" if len(blocks) > 1 else ""
            figures.append(
                f"<h3>{_study_label(key[0], plan_by)} · {esc(key[1])}{block_note}</h3>"
                f'<p class="note">{len(leaves):,} genes. Dynamic Tree Cut found {dynamic} modules; merging modules whose '
                f"eigengenes correlate above 0.75 (mergeCutHeight 0.25) left {merged}. Grey is unassigned.</p>"
                f'<div class="scroller">{dendrogram_svg(block)}</div>'
            )
    return (
        '<section class="panel"><h2>Gene dendrogram and module colors</h2>'
        '<p class="note">Average-linkage clustering of genes on 1 − TOM (signed). The upper bar is the Dynamic Tree Cut '
        "result; the lower bar is the modules after merging similar eigengenes, which are the modules used on this page. "
        "WGCNA splits large gene sets into blocks; each block has its own tree. Hover a color for the module ID and size.</p>"
        "<style>.wgcna-dendro { width: 100%; min-width: 720px; height: auto; display: block; }"
        ".wgcna-dendro text { font-family: \"Avenir Next\", \"Segoe UI\", sans-serif; }</style>"
        + "".join(figures)
        + "</section>"
    )


def _study_label(study_id: str, plan_by: dict[str, dict]) -> str:
    citation = (plan_by.get(study_id, {}).get("citation") or "").strip()
    if citation and citation != study_id:
        return f"{esc(citation)}<small>{esc(study_id)}</small>"
    return esc(study_id or "This study")


def _drawn_members(members: list[dict], link_rows: list[dict]) -> list[dict]:
    linked = set()
    for row in link_rows:
        linked.add(row.get("gene_a") or "")
        linked.add(row.get("gene_b") or "")
    linked.discard("")
    targets = [row for row in members if row.get("is_target") == "yes"]
    others = [row for row in members if row.get("is_target") != "yes"]
    others.sort(key=lambda row: (-_kme(row), row.get("gene_id") or ""))
    ordered = targets + [row for row in others if (row.get("gene_id") or "") in linked] + others
    chosen = []
    seen: set[str] = set()
    for row in ordered:
        gene = row.get("gene_id") or ""
        if not gene or gene in seen:
            continue
        seen.add(gene)
        chosen.append(row)
        if len(chosen) >= MAX_MODULE_GENES:
            break
    return chosen


def _log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def _hypergeom_sf(x: int, bg_total: int, bg_hits: int, mod_total: int) -> float:
    """One-sided hypergeometric p-value P(X >= x) in log space."""
    upper = min(bg_hits, mod_total)
    if x > upper:
        return 1.0
    if x <= max(0, bg_hits + mod_total - bg_total):
        return 1.0
    denom = _log_choose(bg_total, mod_total)
    total = 0.0
    for i in range(x, upper + 1):
        total += math.exp(_log_choose(bg_hits, i) + _log_choose(bg_total - bg_hits, mod_total - i) - denom)
    return min(1.0, total)


def _bh_fdr(pvalues: list[float]) -> list[float]:
    m = len(pvalues)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda idx: pvalues[idx])
    adjusted = [1.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        val = min(running, pvalues[idx] * m / rank)
        running = min(1.0, val)
        adjusted[idx] = running
    return adjusted


def _normalize_annotations(raw: dict[str, dict[str, dict]] | None) -> dict[str, dict[str, dict]]:
    out: dict[str, dict[str, dict]] = {}
    for species_id, mapping in (raw or {}).items():
        bucket: dict[str, dict] = {}
        for gene, entry in mapping.items():
            key = locus_key(gene)
            if not key:
                continue
            cur = bucket.setdefault(key, {"symbol": "", "description": "", "go_terms": {}})
            if entry.get("symbol") and not cur["symbol"]:
                cur["symbol"] = entry["symbol"]
            if entry.get("description") and not cur["description"]:
                cur["description"] = entry["description"]
            for go_id, label in (entry.get("go_terms") or {}).items():
                if go_id not in cur["go_terms"] or (cur["go_terms"][go_id] == go_id and label != go_id):
                    cur["go_terms"][go_id] = label
        out[species_id] = bucket
    return out


def enrichment_from(
    modules: list[dict],
    annotations: dict[str, dict[str, dict]] | None,
    min_overlap: int = 2,
) -> list[dict]:
    """GO over-representation per non-grey WGCNA module (hypergeometric + BH FDR)."""
    norm = _normalize_annotations(annotations)
    if not norm:
        return []
    by_study: dict[tuple[str, str], list[dict]] = {}
    for row in modules:
        by_study.setdefault((row.get("study_id") or "", row.get("species_id") or ""), []).append(row)
    results: list[dict] = []
    for (study_id, species_id), rows in sorted(by_study.items()):
        ann = norm.get(species_id)
        if not ann:
            continue
        bg_genes: set[str] = set()
        bg_term_counts: dict[str, int] = {}
        term_labels: dict[str, str] = {}
        for row in rows:
            key = locus_key(row.get("gene_id") or "")
            if not key or key in bg_genes:
                continue
            entry = ann.get(key)
            terms = (entry or {}).get("go_terms") or {}
            if not terms:
                continue
            bg_genes.add(key)
            for go_id, label in terms.items():
                bg_term_counts[go_id] = bg_term_counts.get(go_id, 0) + 1
                if go_id not in term_labels or (term_labels[go_id] == go_id and label != go_id):
                    term_labels[go_id] = label
        bg_total = len(bg_genes)
        if bg_total < 2:
            continue
        by_mod: dict[str, set[str]] = {}
        for row in rows:
            mod = (row.get("module") or "").strip()
            if not mod or mod.lower() in UNASSIGNED_MODULES:
                continue
            key = locus_key(row.get("gene_id") or "")
            if key in bg_genes:
                by_mod.setdefault(mod, set()).add(key)
        for mod, mod_genes in sorted(by_mod.items()):
            mod_total = len(mod_genes)
            if mod_total < min_overlap:
                continue
            mod_counts: dict[str, int] = {}
            for key in mod_genes:
                for go_id in ann[key]["go_terms"]:
                    mod_counts[go_id] = mod_counts.get(go_id, 0) + 1
            tested = []
            for go_id, x in mod_counts.items():
                bg_hits = bg_term_counts.get(go_id, 0)
                if x < min_overlap or bg_hits < min_overlap or bg_hits >= bg_total:
                    continue
                pval = _hypergeom_sf(x, bg_total, bg_hits, mod_total)
                fold = (x / mod_total) / (bg_hits / bg_total)
                tested.append((go_id, x, bg_hits, fold, pval))
            fdrs = _bh_fdr([item[4] for item in tested])
            mod_rows = []
            for (go_id, x, bg_hits, fold, pval), fdr in zip(tested, fdrs):
                mod_rows.append(
                    {
                        "study_id": study_id,
                        "species_id": species_id,
                        "module": mod,
                        "go_id": go_id,
                        "term": term_labels.get(go_id, go_id),
                        "n_module": str(x),
                        "module_annotated": str(mod_total),
                        "n_background": str(bg_hits),
                        "background_annotated": str(bg_total),
                        "fold_enrichment": f"{fold:.2f}",
                        "pvalue": f"{pval:.6g}",
                        "fdr": f"{fdr:.6g}",
                    }
                )
            mod_rows.sort(key=lambda r: (float(r["pvalue"]), -float(r["fold_enrichment"]), r["go_id"]))
            results.extend(mod_rows)
    return results


def module_summary_rows(
    modules: list[dict],
    traits: list[dict],
    enrichment: list[dict],
    targets: list[dict],
    annotations: dict[str, dict[str, dict]] | None = None,
) -> list[dict]:
    """One summary row per (study, species, module) linking hubs, GO terms, and trait correlation."""
    norm = _normalize_annotations(annotations)
    grouped: dict[tuple[str, str, str], list[dict]] = {}
    for row in modules:
        mod = (row.get("module") or "").strip()
        if not mod:
            continue
        grouped.setdefault((row.get("study_id") or "", row.get("species_id") or "", mod), []).append(row)
    enrich_by: dict[tuple[str, str, str], list[dict]] = {}
    for row in enrichment:
        enrich_by.setdefault((row["study_id"], row["species_id"], row["module"]), []).append(row)
    trait_by: dict[tuple[str, str, str], list[dict]] = {}
    for row in traits:
        mod = (row.get("module") or "").strip()
        if mod and (row.get("correlation") or "").strip():
            trait_by.setdefault((row.get("study_id") or "", row.get("species_id") or "", mod), []).append(row)
    names_cache: dict[str, dict[str, str]] = {}
    out: list[dict] = []
    for (study_id, species_id, mod), members in grouped.items():
        if species_id not in names_cache:
            names_cache[species_id] = _target_keys(targets, species_id)
        names = names_cache[species_id]
        ann = norm.get(species_id) or {}
        t_rows = [r for r in members if r.get("is_target") == "yes"]
        t_labels = sorted({names.get(locus_key(r["gene_id"]), r["gene_id"]) for r in t_rows})
        hubs = sorted(members, key=lambda r: (-abs(_kme(r)), r["gene_id"]))[:3]
        hub_bits = []
        for r in hubs:
            gid = r["gene_id"]
            info = ann.get(locus_key(gid)) or {}
            label = names.get(locus_key(gid)) or info.get("symbol") or gid
            desc = (info.get("description") or "").strip()
            if len(desc) > 48:
                desc = desc[:45].rstrip() + "..."
            bit = f"{label} ({_number(r.get('kME') or '', 2)})"
            if desc:
                bit += f": {desc}"
            hub_bits.append(bit)
        go_rows = enrich_by.get((study_id, species_id, mod), [])
        sig_go = [r for r in go_rows if float(r["fdr"]) <= 0.05] or go_rows[:3]
        go_bits = [f"{r['term']} (FDR={_number(r['fdr'])})" for r in sig_go[:3]]
        c_rows = trait_by.get((study_id, species_id, mod), [])
        top_corr = ""
        if c_rows:
            best = max(c_rows, key=lambda r: abs(float(r["correlation"])))
            top_corr = f"{best['control_class']}: r={_number(best['correlation'], 2)}, p={_number(best['pvalue'])}"
        out.append(
            {
                "study_id": study_id,
                "species_id": species_id,
                "module": mod,
                "n_genes": str(len(members)),
                "n_targets": str(len(t_rows)),
                "target_genes": "; ".join(t_labels[:8]) + (f" (+{len(t_labels) - 8})" if len(t_labels) > 8 else ""),
                "top_hub_genes": "; ".join(hub_bits),
                "top_go_terms": "; ".join(go_bits),
                "top_correlation": top_corr,
            }
        )
    out.sort(key=lambda r: (r["study_id"], r["species_id"], r["module"].lower() in UNASSIGNED_MODULES, -int(r["n_genes"]), r["module"]))
    return out


def _corr_style(r: float) -> str:
    """Colorblind-safe diverging blue (-1) -> light neutral (0) -> vermilion (+1)."""
    t = max(-1.0, min(1.0, r))
    if t >= 0:
        rgb = mix((247, 245, 240), (213, 94, 0), t)
    else:
        rgb = mix((247, 245, 240), (0, 114, 178), -t)
    ink = "#ffffff" if abs(t) > 0.58 else "#1c1915"
    return f"background:rgb({rgb[0]},{rgb[1]},{rgb[2]});color:{ink}"


def _trait_heatmap_html(numeric: list[dict], plan_by: dict[str, dict]) -> str:
    by_study: dict[tuple[str, str], list[dict]] = {}
    for row in numeric:
        by_study.setdefault((row.get("study_id") or "", row.get("species_id") or ""), []).append(row)
    blocks = []
    for (study_id, species_id), rows in sorted(by_study.items()):
        classes = sorted({row.get("control_class") or "" for row in rows if row.get("control_class")})
        mods = sorted(
            {row.get("module") or "" for row in rows if row.get("module")},
            key=lambda m: (m.lower() in UNASSIGNED_MODULES, m),
        )
        if not classes or not mods:
            continue
        lookup = {(row["module"], row["control_class"]): row for row in rows}
        head = "".join(f"<th>{esc(cls)}</th>" for cls in classes)
        body = []
        for mod in mods:
            cells = []
            for cls in classes:
                row = lookup.get((mod, cls))
                if not row:
                    cells.append("<td></td>")
                    continue
                try:
                    rval = float(row["correlation"])
                except ValueError:
                    cells.append("<td></td>")
                    continue
                pval = _number(row.get("pvalue") or "")
                title = f"{mod} vs {cls}: r={rval:.3f}, p={pval}"
                cells.append(
                    f'<td style="{_corr_style(rval)};text-align:center;font-variant-numeric:tabular-nums" title="{esc(title)}">'
                    f"<b>{rval:+.2f}</b><small style=\"color:inherit;opacity:0.85\">p={esc(pval)}</small></td>"
                )
            swatch = f'<span class="mod-dot" style="background:{esc(mod) if mod.isalpha() else "#666"}"></span>'
            body.append(f"<tr><td>{swatch}{esc(mod)}</td>{''.join(cells)}</tr>")
        blocks.append(
            f"<h3>{_study_label(study_id, plan_by)} · {esc(species_id)}</h3>"
            '<p class="note">Diverging scale: blue (r = &minus;1) to neutral (0) to vermilion (r = +1).</p>'
            f'<div class="scroller"><table><thead><tr><th>Module ID</th>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'
        )
    return "".join(blocks)


def _eigengene_series(
    eigen_rows: list[dict],
    sample_meta: dict[str, dict],
) -> dict:
    """Package eigengene values for JS: time-course series if hours exist, else by control class."""
    points = []
    has_time = False
    for row in eigen_rows:
        sample = (row.get("sample") or "").strip()
        try:
            val = float(row.get("eigengene") or "")
        except ValueError:
            continue
        meta = sample_meta.get(sample) or {}
        control = graft_class(meta) or "unlabeled"
        side = (meta.get("sampled_side") or "").strip()
        hour = to_hours(meta.get("time_value") or "", meta.get("time_unit") or "")
        if hour is not None:
            has_time = True
        points.append({"sample": sample, "val": val, "control": control, "side": side, "hour": hour})
    if not points:
        return {"mode": "none", "series": []}
    distinct_hours = sorted({p["hour"] for p in points if p["hour"] is not None})
    if has_time and len(distinct_hours) >= 2:
        grouped: dict[tuple[str, str], dict[float, list[float]]] = {}
        for p in points:
            if p["hour"] is None:
                continue
            grouped.setdefault((p["control"], p["side"]), {}).setdefault(p["hour"], []).append(p["val"])
        series = []
        for (control, side), by_h in sorted(grouped.items()):
            pts = [
                {"h": h, "hl": format_hour(h), "v": round(sum(vals) / len(vals), 4), "n": len(vals)}
                for h, vals in sorted(by_h.items())
            ]
            label = " · ".join(bit for bit in (control, side) if bit)
            series.append({"label": label, "control": control, "side": side, "pts": pts})
        return {"mode": "time", "series": series}
    grouped_c: dict[str, list[dict]] = {}
    for p in points:
        grouped_c.setdefault(p["control"], []).append({"s": p["sample"], "v": round(p["val"], 4)})
    series = [
        {"label": cls, "control": cls, "vals": vals, "mean": round(sum(x["v"] for x in vals) / len(vals), 4)}
        for cls, vals in sorted(grouped_c.items())
    ]
    return {"mode": "class", "series": series}


def _module_payload(
    modules: list[dict],
    links: list[dict],
    power_rows: list[dict],
    targets: list[dict],
    plan: list[dict],
    eigengenes: list[dict] | None = None,
    samples: list[dict] | None = None,
    annotations: dict[str, dict[str, dict]] | None = None,
    enrichment: list[dict] | None = None,
) -> dict:
    plan_by = {row.get("study_id") or "": row for row in plan}
    power_by = {(row.get("study_id") or "", row.get("species_id") or ""): row for row in power_rows}
    norm_ann = _normalize_annotations(annotations)
    sample_meta = {(row.get("sample") or "").strip(): row for row in (samples or [])}
    names_by_species: dict[str, dict[str, str]] = {}
    grouped: dict[tuple[str, str, str], list[dict]] = {}
    for row in modules:
        module = (row.get("module") or "").strip()
        if not module:
            continue
        grouped.setdefault((row.get("study_id") or "", row.get("species_id") or "", module), []).append(row)
    link_groups: dict[tuple[str, str, str], list[dict]] = {}
    for row in links:
        link_groups.setdefault((row.get("study_id") or "", row.get("species_id") or "", row.get("module") or ""), []).append(row)
    eigen_groups: dict[tuple[str, str, str], list[dict]] = {}
    for row in (eigengenes or []):
        eigen_groups.setdefault((row.get("study_id") or "", row.get("species_id") or "", row.get("module") or ""), []).append(row)
    enrich_groups: dict[tuple[str, str, str], list[dict]] = {}
    for row in (enrichment or []):
        enrich_groups.setdefault((row.get("study_id") or "", row.get("species_id") or "", row.get("module") or ""), []).append(row)
    studies: dict[tuple[str, str], dict] = {}
    for key, members in grouped.items():
        study_id, species_id, module = key
        study = studies.setdefault(
            (study_id, species_id),
            {
                "id": study_id,
                "species": species_id,
                "label": (
                    f"{(plan_by.get(study_id, {}).get('citation') or '').strip()} · {species_id}"
                    if (plan_by.get(study_id, {}).get("citation") or "").strip() not in {"", study_id}
                    else f"{study_id} · {species_id}".strip(" ·")
                ),
                "power": (power_by.get((study_id, species_id), {}).get("power") or ""),
                "has_gff": species_id in norm_ann,
                "modules": [],
            },
        )
        if species_id not in names_by_species:
            names_by_species[species_id] = _target_keys(targets, species_id)
        names = names_by_species[species_id]
        ann = norm_ann.get(species_id) or {}
        link_rows = link_groups.get(key, [])
        drawn = _drawn_members(members, link_rows)
        drawn_ids = {row.get("gene_id") or "" for row in drawn}
        edges = []
        for row in link_rows:
            left = row.get("gene_a") or ""
            right = row.get("gene_b") or ""
            if left not in drawn_ids or right not in drawn_ids:
                continue
            try:
                weight = float(row.get("adjacency") or 0)
            except ValueError:
                continue
            edges.append({"a": left, "b": right, "w": round(weight, 4)})
        top_hubs = sorted(members, key=lambda r: (-abs(_kme(r)), r.get("gene_id") or ""))[:MAX_MODULE_GENES]
        hub_payload = []
        for r in top_hubs:
            gid = r.get("gene_id") or ""
            lkey = locus_key(gid)
            info = ann.get(lkey) or {}
            hub_payload.append(
                {
                    "id": gid,
                    "name": names.get(lkey) or info.get("symbol") or "",
                    "kME": _number(r.get("kME") or ""),
                    "target": r.get("is_target") == "yes",
                    "desc": info.get("description") or "",
                    "n_go": len(info.get("go_terms") or {}),
                }
            )
        go_payload = [
            {
                "id": r["go_id"],
                "term": r["term"],
                "x": r["n_module"],
                "k": r["module_annotated"],
                "K": r["n_background"],
                "N": r["background_annotated"],
                "fold": r["fold_enrichment"],
                "p": _number(r["pvalue"]),
                "fdr": _number(r["fdr"]),
            }
            for r in enrich_groups.get(key, [])[:MAX_MODULE_TERMS]
        ]
        study["modules"].append(
            {
                "name": module,
                "unassigned": module.lower() in UNASSIGNED_MODULES,
                "total": len(members),
                "n_targets": sum(1 for r in members if r.get("is_target") == "yes"),
                "genes": [
                    {
                        "id": row.get("gene_id") or "",
                        "name": names.get(locus_key(row.get("gene_id") or ""), "")
                        or (ann.get(locus_key(row.get("gene_id") or "")) or {}).get("symbol", ""),
                        "desc": (ann.get(locus_key(row.get("gene_id") or "")) or {}).get("description", ""),
                        "kME": _number(row.get("kME") or ""),
                        "target": row.get("is_target") == "yes",
                    }
                    for row in drawn
                ],
                "hubs": hub_payload,
                "go": go_payload,
                "eig": _eigengene_series(eigen_groups.get(key, []), sample_meta),
                "links": edges,
            }
        )
    ordered = []
    for study in studies.values():
        study["modules"].sort(key=lambda item: (item["unassigned"], -item["total"], item["name"]))
        ordered.append(study)
    ordered.sort(key=lambda item: (item["id"], item["species"]))
    return {"studies": ordered}


_MODULE_SCRIPT = r"""
<style>
  .mod-controls { display: flex; flex-wrap: wrap; gap: 0.85rem 1.2rem; align-items: end; margin: 0.2rem 0 0.9rem; }
  .mod-controls label { display: flex; flex-direction: column; gap: 0.25rem; font-size: 0.75rem; letter-spacing: 0.04em; text-transform: uppercase; color: var(--muted); font-weight: 600; }
  .mod-controls select { font: inherit; text-transform: none; letter-spacing: 0; color: var(--ink); font-weight: 500; background: var(--paper); border: 1px solid var(--line); border-radius: 8px; padding: 0.35rem 0.5rem; }
  .mod-dot { display: inline-block; width: 0.65rem; height: 0.65rem; border-radius: 50%; margin-right: 0.4rem; vertical-align: middle; border: 1px solid rgba(0,0,0,0.2); }
  #wgcna-eig { width: 100%; height: auto; display: block; max-width: 780px; margin: 0.25rem 0 0.75rem; }
  #wgcna-cy { width: 100%; height: 600px; background: #fffdf8; border: 1px solid var(--line); border-radius: 10px; }
  #wgcna-net { width: 100%; height: auto; display: block; min-width: 640px; }
  #wgcna-net text, #wgcna-eig text { font-family: "Avenir Next", "Segoe UI", sans-serif; }
  .cy-toolbar { display: flex; flex-wrap: wrap; gap: 0.5rem 0.75rem; align-items: end; margin: 0.2rem 0 0.5rem; }
  .cy-toolbar label { display: flex; flex-direction: column; gap: 0.2rem; font-size: 0.72rem; letter-spacing: 0.04em; text-transform: uppercase; color: var(--muted); font-weight: 600; }
  .cy-toolbar select, .cy-toolbar button { font: inherit; font-size: 0.85rem; text-transform: none; letter-spacing: 0; color: var(--ink); font-weight: 500; background: var(--paper); border: 1px solid var(--line); border-radius: 8px; padding: 0.32rem 0.65rem; cursor: pointer; }
  .cy-toolbar button:hover { background: #efe9dd; }
  #wgcna-links td.num, #wgcna-links th.num, #wgcna-hubs td.num, #wgcna-hubs th.num, #wgcna-go td.num, #wgcna-go th.num { text-align: right; font-variant-numeric: tabular-nums; }
  .mod-subhead { margin: 1.15rem 0 0.35rem; font-size: 0.98rem; }
</style>
<section class="panel" id="module-network">
  <h2>Module explorer</h2>
  <p class="note">WGCNA color names are arbitrary module IDs, not biological labels. Edges are the signed adjacency at that study's soft-threshold power, among the characterized genes and the highest-kME genes. The study menu names the species in that experiment. Grey is unassigned and is not linked. The Spearman page is a different graph.</p>
  <div class="mod-controls">
    <label>Study <select id="wgcna-study"></select></label>
    <label>Module ID <select id="wgcna-module"></select></label>
  </div>
  <p class="note" id="wgcna-module-summary"></p>
  <div id="wgcna-eig-wrap">
    <h3 class="mod-subhead">Eigengene behavior across conditions</h3>
    <p class="legend-pills" id="wgcna-eig-legend"></p>
    <svg id="wgcna-eig" viewBox="0 0 720 210" role="img" aria-label="Module eigengene profile"></svg>
  </div>
  <h3 class="mod-subhead">Enriched GO terms</h3>
  <p class="note" id="wgcna-go-note"></p>
  <div class="scroller"><table id="wgcna-go"><thead><tr><th>GO term</th><th>ID</th><th class="num">In module</th><th class="num">In background</th><th class="num">Fold</th><th class="num">p</th><th class="num">FDR</th></tr></thead><tbody></tbody></table></div>
  <h3 class="mod-subhead">Top annotated hub genes (highest |kME|)</h3>
  <div class="scroller"><table id="wgcna-hubs"><thead><tr><th>Gene</th><th>Locus</th><th class="num">kME</th><th>Role</th><th>Annotation (GFF3)</th><th class="num">GO terms</th></tr></thead><tbody></tbody></table></div>
  <h3 class="mod-subhead">Co-expression network (signed adjacency)</h3>
  <div class="cy-toolbar" id="wgcna-cy-bar">
    <label>Layout <select id="wgcna-layout">
      <option value="cose">Force-directed (CoSE)</option>
      <option value="concentric">Concentric (hubs center)</option>
      <option value="circle">Circle</option>
      <option value="grid">Grid</option>
      <option value="breadthfirst">Breadthfirst</option>
    </select></label>
    <button type="button" id="wgcna-fit">Fit view</button>
    <button type="button" id="wgcna-png">Export PNG</button>
    <button type="button" id="wgcna-graphml">Export GraphML (Cytoscape Desktop)</button>
  </div>
  <p class="note" id="wgcna-cy-info">Click a gene to highlight its neighbors; drag nodes, scroll to zoom. Click background to reset.</p>
  <div id="wgcna-cy" role="img" aria-label="Interactive Cytoscape.js WGCNA module"></div>
  <div class="net-stage"><svg id="wgcna-net" viewBox="0 0 1000 640" role="img" aria-label="WGCNA module" hidden></svg></div>
  <div class="scroller"><table id="wgcna-links"><thead><tr><th>Gene</th><th>Gene</th><th class="num">Adjacency</th><th class="num">kME</th></tr></thead><tbody></tbody></table></div>
</section>
<script src="https://cdn.jsdelivr.net/npm/cytoscape@3.30.4/dist/cytoscape.min.js"></script>
<script type="application/json" id="wgcna-module-data">__PAYLOAD__</script>
<script>
(function () {
  const data = JSON.parse(document.getElementById("wgcna-module-data").textContent);
  const studyBox = document.getElementById("wgcna-study");
  const moduleBox = document.getElementById("wgcna-module");
  const summary = document.getElementById("wgcna-module-summary");
  const eigWrap = document.getElementById("wgcna-eig-wrap");
  const eigLegend = document.getElementById("wgcna-eig-legend");
  const eigSvg = document.getElementById("wgcna-eig");
  const goNote = document.getElementById("wgcna-go-note");
  const goTable = document.getElementById("wgcna-go");
  const goBody = goTable.querySelector("tbody");
  const hubsBody = document.querySelector("#wgcna-hubs tbody");
  const cyEl = document.getElementById("wgcna-cy");
  const cyBar = document.getElementById("wgcna-cy-bar");
  const cyInfo = document.getElementById("wgcna-cy-info");
  const layoutBox = document.getElementById("wgcna-layout");
  const svg = document.getElementById("wgcna-net");
  const tableBody = document.querySelector("#wgcna-links tbody");
  const NS = "http://www.w3.org/2000/svg";
  let cy = null;
  const fallback = { grey60: "#8d8d8d", gray60: "#8d8d8d" };
  const okabe = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#333333"];
  const seriesColors = {
    "intact|both": "#333333", "intact|": "#333333",
    "homograft|scion": "#0072B2", "homograft|rootstock": "#56B4E9", "homograft|both": "#0072B2", "homograft|": "#0072B2",
    "wound|scion": "#D55E00", "wound|rootstock": "#E69F00", "wound|both": "#D55E00", "wound|": "#D55E00",
    "compatible_heterograft|scion": "#009E73", "compatible_heterograft|rootstock": "#009E73",
    "incompatible_heterograft|scion": "#CC79A7", "incompatible_heterograft|rootstock": "#CC79A7"
  };

  function study() { return data.studies[Number(studyBox.value)] || null; }
  function moduleOf() {
    const current = study();
    if (!current) return null;
    return current.modules[Number(moduleBox.value)] || null;
  }
  function labelOf(node) { return node.name || node.id; }
  function colorOf(name) {
    if (fallback[name]) return fallback[name];
    return /^[a-zA-Z]+$/.test(name) ? name : "#1b4332";
  }
  function seriesColor(control, side, idx) {
    return seriesColors[control + "|" + (side || "")] || okabe[idx % okabe.length];
  }
  function add(parent, tag, attrs, text) {
    const node = document.createElementNS(NS, tag);
    Object.keys(attrs).forEach(function (key) { node.setAttribute(key, attrs[key]); });
    if (text !== undefined) node.textContent = text;
    parent.appendChild(node);
    return node;
  }
  function td(row, text, cls) {
    const cell = document.createElement("td");
    if (cls) cell.className = cls;
    cell.textContent = text;
    row.appendChild(cell);
    return cell;
  }
  if (!data.studies.length) {
    summary.textContent = "No WGCNA module was written for this count matrix.";
    eigWrap.hidden = true;
    goTable.hidden = true;
    cyEl.hidden = true;
    cyBar.hidden = true;
    cyInfo.hidden = true;
    svg.hidden = true;
    document.getElementById("wgcna-links").hidden = true;
    return;
  }
  data.studies.forEach(function (item, index) {
    const option = document.createElement("option");
    option.value = String(index);
    option.textContent = item.label.replace(/<[^>]+>/g, "");
    studyBox.appendChild(option);
  });
  function fillModules() {
    moduleBox.replaceChildren();
    const current = study();
    (current ? current.modules : []).forEach(function (item, index) {
      const option = document.createElement("option");
      option.value = String(index);
      const count = item.total || item.genes.length;
      const tbit = item.n_targets ? ", " + item.n_targets + " target" + (item.n_targets === 1 ? "" : "s") : "";
      option.textContent = item.unassigned
        ? item.name + " (unassigned, " + count + ")"
        : item.name + " (" + count + " genes" + tbit + ")";
      moduleBox.appendChild(option);
    });
  }
  function drawEigengene(item) {
    eigSvg.replaceChildren();
    eigLegend.replaceChildren();
    const eig = item.eig || { mode: "none", series: [] };
    if (eig.mode === "none" || !eig.series.length) {
      eigWrap.hidden = true;
      return;
    }
    eigWrap.hidden = false;
    const W = 720, H = 210, L = 52, R = 18, T = 16, B = 38;
    const allVals = eig.mode === "time"
      ? eig.series.flatMap(function (s) { return s.pts.map(function (p) { return p.v; }); })
      : eig.series.flatMap(function (s) { return s.vals.map(function (p) { return p.v; }); });
    let lo = Math.min.apply(null, allVals.concat([0]));
    let hi = Math.max.apply(null, allVals.concat([0]));
    const pad = Math.max((hi - lo) * 0.1, 0.05);
    lo -= pad; hi += pad;
    function yOf(v) { return T + (hi - v) / (hi - lo) * (H - T - B); }
    [lo, 0, hi].forEach(function (tick) {
      const y = yOf(tick);
      add(eigSvg, "line", { x1: L, y1: y.toFixed(1), x2: W - R, y2: y.toFixed(1), stroke: tick === 0 ? "#b8afa0" : "#e6dfd3", "stroke-width": tick === 0 ? "1.2" : "1", "stroke-dasharray": tick === 0 ? "3,3" : "" });
      add(eigSvg, "text", { x: L - 6, y: (y + 3.5).toFixed(1), "text-anchor": "end", "font-size": "10.5", fill: "#5e584e" }, tick.toFixed(2));
    });
    if (eig.mode === "time") {
      const hours = Array.from(new Set(eig.series.flatMap(function (s) { return s.pts.map(function (p) { return p.h; }); }))).sort(function (a, b) { return a - b; });
      const hLo = hours[0], hHi = hours[hours.length - 1] === hLo ? hLo + 1 : hours[hours.length - 1];
      function xOf(h) { return L + (h - hLo) / (hHi - hLo) * (W - L - R); }
      eig.series.forEach(function (s, idx) {
        const col = seriesColor(s.control, s.side, idx);
        const dash = s.side === "rootstock" ? "5,3" : "";
        for (let i = 0; i + 1 < s.pts.length; i++) {
          const a = s.pts[i], b = s.pts[i + 1];
          const attrs = { x1: xOf(a.h).toFixed(1), y1: yOf(a.v).toFixed(1), x2: xOf(b.h).toFixed(1), y2: yOf(b.v).toFixed(1), stroke: col, "stroke-width": "2" };
          if (dash) attrs["stroke-dasharray"] = dash;
          add(eigSvg, "line", attrs);
        }
        s.pts.forEach(function (p) {
          const c = add(eigSvg, "circle", { cx: xOf(p.h).toFixed(1), cy: yOf(p.v).toFixed(1), r: "4", fill: col });
          add(c, "title", {}, s.label + " · " + p.hl + " h · eigengene " + p.v.toFixed(3) + " (n=" + p.n + ")");
        });
        const sp = document.createElement("span");
        const dot = document.createElement("i");
        dot.style.background = col;
        sp.appendChild(dot);
        sp.appendChild(document.createTextNode(s.label));
        eigLegend.appendChild(sp);
      });
      hours.forEach(function (h) {
        const lbl = eig.series.flatMap(function (s) { return s.pts; }).find(function (p) { return p.h === h; });
        add(eigSvg, "text", { x: xOf(h).toFixed(1), y: H - 10, "text-anchor": "middle", "font-size": "10.5", fill: "#5e584e" }, lbl ? lbl.hl : String(h));
      });
    } else {
      const n = eig.series.length;
      const step = (W - L - R) / Math.max(n, 1);
      eig.series.forEach(function (s, idx) {
        const cx = L + step * (idx + 0.5);
        const col = seriesColor(s.control, "", idx);
        const my = yOf(s.mean);
        add(eigSvg, "line", { x1: (cx - Math.min(28, step * 0.3)).toFixed(1), y1: my.toFixed(1), x2: (cx + Math.min(28, step * 0.3)).toFixed(1), y2: my.toFixed(1), stroke: col, "stroke-width": "3" });
        s.vals.forEach(function (p, j) {
          const jitter = ((j % 5) - 2) * Math.min(8, step * 0.08);
          const c = add(eigSvg, "circle", { cx: (cx + jitter).toFixed(1), cy: yOf(p.v).toFixed(1), r: "3.5", fill: col, "fill-opacity": "0.7" });
          add(c, "title", {}, s.label + " · " + p.s + " · eigengene " + p.v.toFixed(3));
        });
        add(eigSvg, "text", { x: cx.toFixed(1), y: H - 10, "text-anchor": "middle", "font-size": "10.5", fill: "#5e584e" }, s.label);
      });
    }
  }
  function draw() {
    const current = study();
    const item = moduleOf();
    svg.replaceChildren();
    tableBody.replaceChildren();
    goBody.replaceChildren();
    hubsBody.replaceChildren();
    if (!current || !item) {
      summary.textContent = "This study has no module to draw.";
      eigWrap.hidden = true;
      return;
    }
    const power = current.power ? " Power " + current.power + "." : "";
    const experiment = current.label ? current.label + " · " : "";
    const total = item.total || item.genes.length;
    summary.textContent = item.unassigned
      ? experiment + item.name + " is the unassigned set (" + total + " genes). WGCNA does not treat it as a module, so it is drawn without edges."
      : experiment + "Module ID " + item.name + " (arbitrary color label) · " + total + " genes total (" + item.genes.length + " drawn) · " + item.links.length + " adjacency edges." + power;
    drawEigengene(item);
    const goRows = item.go || [];
    if (item.unassigned) {
      goNote.textContent = "GO enrichment is not run on the unassigned grey set.";
      goTable.hidden = true;
    } else if (!goRows.length) {
      goNote.textContent = current.has_gff
        ? "No GO term had at least 2 annotated genes in this module."
        : "No GFF3 with GO terms was supplied for this species.";
      goTable.hidden = true;
    } else {
      goNote.textContent = "One-sided hypergeometric test against all GO-annotated genes kept in this WGCNA run (Benjamini–Hochberg FDR). Full table: wgcna_enrichment.tsv.";
      goTable.hidden = false;
      goRows.forEach(function (g) {
        const row = document.createElement("tr");
        td(row, g.term);
        td(row, g.id);
        td(row, g.x + " / " + g.k, "num");
        td(row, g.K + " / " + g.N, "num");
        td(row, g.fold + "×", "num");
        td(row, g.p, "num");
        td(row, g.fdr, "num");
        goBody.appendChild(row);
      });
    }
    (item.hubs || item.genes).forEach(function (g) {
      const row = document.createElement("tr");
      td(row, g.name || g.id);
      td(row, g.id);
      td(row, g.kME || "", "num");
      td(row, g.target ? "characterized" : "hub");
      td(row, g.desc || "—");
      td(row, g.n_go ? String(g.n_go) : "0", "num");
      hubsBody.appendChild(row);
    });
    const byId = {};
    item.genes.forEach(function (gene) { byId[gene.id] = gene; });
    const hasCy = typeof window.cytoscape === "function";
    if (hasCy) {
      cyEl.hidden = false;
      cyBar.hidden = false;
      svg.hidden = true;
      const fill = colorOf(item.name);
      const elements = [];
      item.genes.forEach(function (gene) {
        elements.push({
          data: {
            id: gene.id,
            label: labelOf(gene),
            kme: Math.abs(parseFloat(gene.kME) || 0),
            kmeText: gene.kME || "—",
            target: gene.target ? 1 : 0,
            desc: gene.desc || ""
          }
        });
      });
      item.links.forEach(function (link, idx) {
        elements.push({
          data: { id: "e" + idx, source: link.a, target: link.b, weight: link.w }
        });
      });
      if (cy) { cy.destroy(); cy = null; }
      cy = window.cytoscape({
        container: cyEl,
        elements: elements,
        style: [
          {
            selector: "node",
            style: {
              "background-color": fill,
              "label": "data(label)",
              "font-size": 11,
              "font-family": "Avenir Next, Segoe UI, sans-serif",
              "color": "#1c1915",
              "text-valign": "top",
              "text-margin-y": -4,
              "text-background-color": "#fffdf8",
              "text-background-opacity": 0.78,
              "text-background-padding": 2,
              "width": "mapData(kme, 0, 1, 18, 34)",
              "height": "mapData(kme, 0, 1, 18, 34)",
              "border-width": 1.5,
              "border-color": "#fffdf8"
            }
          },
          {
            selector: "node[target = 1]",
            style: {
              "border-width": 3,
              "border-color": "#1c1915",
              "font-weight": "bold",
              "font-size": 12
            }
          },
          {
            selector: "edge",
            style: {
              "line-color": "#7b7468",
              "width": "mapData(weight, 0, 1, 1, 4.5)",
              "opacity": "mapData(weight, 0, 1, 0.25, 0.85)",
              "curve-style": "bezier"
            }
          },
          { selector: ".faded", style: { "opacity": 0.12 } },
          { selector: ".hi", style: { "opacity": 1 } }
        ]
      });
      cy.on("tap", "node", function (evt) {
        const node = evt.target;
        const d = node.data();
        const hood = node.closedNeighborhood();
        cy.elements().addClass("faded").removeClass("hi");
        hood.removeClass("faded").addClass("hi");
        cyInfo.textContent = d.label + " (" + d.id + ") · kME=" + d.kmeText + (d.target ? " · characterized" : "") + (d.desc ? " · " + d.desc : "");
      });
      cy.on("tap", function (evt) {
        if (evt.target === cy) {
          cy.elements().removeClass("faded hi");
          cyInfo.textContent = "Click a gene to highlight its neighbors; drag nodes, scroll to zoom. Click background to reset.";
        }
      });
      runLayout();
    } else {
      cyEl.hidden = true;
      cyBar.hidden = true;
      cyInfo.textContent = "Cytoscape.js could not load (offline); showing static circular fallback. Full tables: wgcna_edges.tsv and wgcna_modules.tsv.";
      svg.hidden = false;
      const cx = 500, cyc = 320, radius = 230;
      const at = {};
      item.genes.forEach(function (gene, index) {
        const angle = (Math.PI * 2 * index) / Math.max(item.genes.length, 1) - Math.PI / 2;
        at[gene.id] = { x: cx + radius * Math.cos(angle), y: cyc + radius * Math.sin(angle), gene: gene };
      });
      item.links.forEach(function (link) {
        const from = at[link.a], to = at[link.b];
        if (!from || !to) return;
        add(svg, "line", { x1: from.x, y1: from.y, x2: to.x, y2: to.y, stroke: "#5e584e", "stroke-width": String(1 + 3 * link.w), "stroke-opacity": String(0.25 + 0.65 * link.w) });
      });
      item.genes.forEach(function (gene) {
        const spot = at[gene.id];
        const fill = colorOf(item.name);
        const circle = add(svg, "circle", { cx: spot.x, cy: spot.y, r: gene.target ? 16 : 11, fill: fill, stroke: gene.target ? "#1c1915" : "#fffdf8", "stroke-width": gene.target ? 2.5 : 1 });
        const tip = labelOf(gene) + " (" + gene.id + ") · kME=" + (gene.kME || "—") + (gene.desc ? "\n" + gene.desc : "");
        add(circle, "title", {}, tip);
        add(svg, "text", { x: spot.x, y: spot.y - (gene.target ? 22 : 16), "text-anchor": "middle", "font-size": "12", fill: "#1c1915" }, labelOf(gene));
      });
    }
    item.links.forEach(function (link) {
      const row = document.createElement("tr");
      const left = byId[link.a], right = byId[link.b];
      [labelOf(left || {id: link.a}), labelOf(right || {id: link.b}), link.w.toFixed(2), (left && left.kME) || ""].forEach(function (value, index) {
        td(row, value, index >= 2 ? "num" : "");
      });
      tableBody.appendChild(row);
    });
  }
  function runLayout() {
    if (!cy) return;
    const name = layoutBox.value || "cose";
    const opts = { name: name, animate: false, padding: 30 };
    if (name === "cose") {
      opts.idealEdgeLength = 90;
      opts.nodeRepulsion = 6000;
      opts.nodeOverlap = 18;
      opts.randomize = true;
    } else if (name === "concentric") {
      opts.concentric = function (n) { return (n.data("target") ? 2 : 0) + (n.data("kme") || 0); };
      opts.levelWidth = function () { return 0.35; };
      opts.minNodeSpacing = 36;
    }
    cy.layout(opts).run();
    cy.fit(undefined, 30);
  }
  function xmlEsc(s) {
    return String(s || "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  function downloadBlob(name, mime, text) {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([text], { type: mime }));
    a.download = name;
    a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  }
  document.getElementById("wgcna-fit").addEventListener("click", function () { if (cy) cy.fit(undefined, 30); });
  layoutBox.addEventListener("change", runLayout);
  document.getElementById("wgcna-png").addEventListener("click", function () {
    const cur = study(), item = moduleOf();
    if (!cy || !cur || !item) return;
    const a = document.createElement("a");
    a.href = cy.png({ bg: "#fffdf8", scale: 2, full: true });
    a.download = "wgcna_" + cur.id + "_" + item.name + ".png";
    a.click();
  });
  document.getElementById("wgcna-graphml").addEventListener("click", function () {
    const cur = study(), item = moduleOf();
    if (!cur || !item) return;
    const lines = [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">',
      '  <key id="label" for="node" attr.name="label" attr.type="string"/>',
      '  <key id="module" for="node" attr.name="module" attr.type="string"/>',
      '  <key id="kME" for="node" attr.name="kME" attr.type="double"/>',
      '  <key id="is_target" for="node" attr.name="is_target" attr.type="boolean"/>',
      '  <key id="description" for="node" attr.name="description" attr.type="string"/>',
      '  <key id="adjacency" for="edge" attr.name="adjacency" attr.type="double"/>',
      '  <graph id="' + xmlEsc(item.name) + '" edgedefault="undirected">'
    ];
    item.genes.forEach(function (g) {
      lines.push('    <node id="' + xmlEsc(g.id) + '">'
        + '<data key="label">' + xmlEsc(labelOf(g)) + '</data>'
        + '<data key="module">' + xmlEsc(item.name) + '</data>'
        + '<data key="kME">' + (parseFloat(g.kME) || 0) + '</data>'
        + '<data key="is_target">' + (g.target ? "true" : "false") + '</data>'
        + '<data key="description">' + xmlEsc(g.desc) + '</data></node>');
    });
    item.links.forEach(function (l, i) {
      lines.push('    <edge id="e' + i + '" source="' + xmlEsc(l.a) + '" target="' + xmlEsc(l.b) + '">'
        + '<data key="adjacency">' + l.w + '</data></edge>');
    });
    lines.push("  </graph>", "</graphml>");
    downloadBlob("wgcna_" + cur.id + "_" + item.name + ".graphml", "application/graphml+xml", lines.join("\n"));
  });
  fillModules();
  studyBox.addEventListener("change", function () { fillModules(); draw(); });
  moduleBox.addEventListener("change", draw);
  draw();
})();
</script>
"""


def _module_drawing(
    modules: list[dict],
    links: list[dict],
    power_rows: list[dict],
    targets: list[dict],
    plan: list[dict],
    eigengenes: list[dict] | None = None,
    samples: list[dict] | None = None,
    annotations: dict[str, dict[str, dict]] | None = None,
    enrichment: list[dict] | None = None,
) -> str:
    payload = _module_payload(
        modules, links, power_rows, targets, plan, eigengenes, samples, annotations, enrichment
    )
    blob = json.dumps(payload, separators=(",", ":")).replace("<", r"\u003c")
    return _MODULE_SCRIPT.replace("__PAYLOAD__", blob)


def render(
    groups: list[dict],
    modules: list[dict],
    power_rows: list[dict],
    traits: list[dict],
    targets: list[dict],
    plan: list[dict],
    links: list[dict] | None = None,
    eigengenes: list[dict] | None = None,
    samples: list[dict] | None = None,
    annotations: dict[str, dict[str, dict]] | None = None,
    enrichment: list[dict] | None = None,
    dendrograms: dict[tuple[str, str], list[dict]] | None = None,
) -> str:
    cutoff = groups[0]["min_samples"] if groups else str(DEFAULT_MIN_SAMPLES)
    plan_by = {row.get("study_id") or "": row for row in plan}
    power_by = {(row.get("study_id") or "", row.get("species_id") or ""): row for row in power_rows}
    ran = sum(1 for row in groups if row.get("status") == "run")
    skipped = sum(1 for row in groups if row.get("status") == "skipped")
    names_by_species: dict[str, dict[str, str]] = {}
    stats = (
        '<section class="stats">'
        f'<div class="stat"><b>{ran}</b><span>Studies run</span></div>'
        f'<div class="stat"><b>{skipped}</b><span>Skipped</span></div>'
        f'<div class="stat"><b>{cutoff}</b><span>Sample cutoff</span></div>'
        f'<div class="stat"><b>{sum(1 for row in modules if row.get("is_target") == "yes")}</b>'
        "<span>Characterized genes in a module table</span></div>"
        "</section>"
    )
    style = "<style>td small { display: block; color: var(--muted); font-weight: 400; }</style>"
    if not groups:
        body = style + stats + '<section class="panel"><p class="note">No sample groups were found in the count matrix.</p></section>'
    else:
        study_rows = []
        for group in groups:
            key = (group.get("study_id") or "", group.get("species_id") or "")
            power = power_by.get(key, {})
            status = group.get("status") or ""
            badge = "fail" if status == "skipped" else ""
            note = group.get("reason") or power.get("power_note") or ""
            study_rows.append(
                "<tr>"
                f"<td>{_study_label(key[0], plan_by)}</td>"
                f"<td>{esc(key[1])}</td>"
                f"<td>{esc(group.get('n_samples') or '')}</td>"
                f"<td>{esc(group.get('n_genes') or '')}</td>"
                f'<td><span class="badge {badge}">{esc(status)}</span></td>'
                f"<td>{esc(power.get('power') or '')}</td>"
                f"<td>{esc(note)}</td>"
                "</tr>"
            )
        studies = (
            '<section class="panel"><h2>Studies</h2>'
            '<p class="note">Each row is one study and one species. A skipped row stays in the table and the rest of the workflow continues.</p>'
            '<div class="scroller"><table><thead><tr>'
            "<th>Study</th><th>Species</th><th>Samples</th><th>Genes kept</th><th>Status</th><th>Power</th><th>Note</th>"
            f"</tr></thead><tbody>{''.join(study_rows)}</tbody></table></div></section>"
        )
        summary_rows = module_summary_rows(modules, traits, enrichment or [], targets, annotations)
        overview_html = ""
        if summary_rows:
            ov_rows = []
            for r in summary_rows:
                mod = r["module"]
                swatch = f'<span class="mod-dot" style="background:{esc(mod) if mod.isalpha() else "#666"}"></span>'
                ov_rows.append(
                    "<tr>"
                    f"<td>{_study_label(r['study_id'], plan_by)}<small>{esc(r['species_id'])}</small></td>"
                    f"<td>{swatch}{esc(mod)}</td>"
                    f"<td>{esc(r['n_genes'])}</td>"
                    f"<td>{esc(r['n_targets'])}</td>"
                    f"<td>{esc(r['top_hub_genes'] or '—')}</td>"
                    f"<td>{esc(r['top_go_terms'] or '—')}</td>"
                    f"<td>{esc(r['top_correlation'] or '—')}</td>"
                    "</tr>"
                )
            overview_html = (
                '<section class="panel"><h2>Module overview</h2>'
                f'<p class="note">{esc(COLOR_ID_NOTE)}</p>'
                '<div class="scroller"><table><thead><tr>'
                "<th>Study</th><th>Module ID</th><th>Genes</th><th>Targets</th>"
                "<th>Top hub genes (kME &amp; annotation)</th><th>Top GO terms</th><th>Strongest class correlation</th>"
                f"</tr></thead><tbody>{''.join(ov_rows)}</tbody></table></div></section>"
            )
        gene_rows = []
        for row in modules:
            if row.get("is_target") != "yes":
                continue
            species_id = row.get("species_id") or ""
            if species_id not in names_by_species:
                names_by_species[species_id] = _target_keys(targets, species_id)
            key = locus_key(row.get("gene_id") or "")
            label = names_by_species[species_id].get(key) or row.get("gene_id") or ""
            gene_rows.append(
                "<tr>"
                f"<td>{esc(label)}</td>"
                f"<td>{esc(row.get('gene_id') or '')}</td>"
                f"<td>{_study_label(row.get('study_id') or '', plan_by)}</td>"
                f"<td>{esc(species_id)}</td>"
                f"<td>{esc(row.get('module') or '')}</td>"
                f"<td>{esc(_number(row.get('kME') or ''))}</td>"
                "</tr>"
            )
        if gene_rows:
            genes_html = (
                '<div class="scroller"><table><thead><tr>'
                "<th>Gene</th><th>Locus</th><th>Study</th><th>Species</th><th>Module ID</th><th>kME</th>"
                f"</tr></thead><tbody>{''.join(gene_rows)}</tbody></table></div>"
            )
        else:
            genes_html = '<p class="note">No characterized gene was in a WGCNA module table.</p>'
        genes = (
            '<section class="panel"><h2>Characterized genes</h2>'
            f'<p class="note">{esc(COLOR_ID_NOTE)} '
            "A characterized gene missing from this table was not among the expressed genes kept for that study.</p>"
            f"{genes_html}</section>"
        )
        trait_bits = []
        numeric = [row for row in traits if (row.get("correlation") or "").strip()]
        notes = [row for row in traits if not (row.get("correlation") or "").strip() and (row.get("note") or "").strip()]
        for row in notes:
            label = f"{row.get('study_id') or ''} {row.get('species_id') or ''}".strip()
            trait_bits.append(f"<p class=\"note\">{esc(label)}: {esc(row.get('note') or '')}</p>")
        if numeric:
            trait_bits.append(_trait_heatmap_html(numeric, plan_by))
            trait_rows = []
            for row in numeric:
                trait_rows.append(
                    "<tr>"
                    f"<td>{_study_label(row.get('study_id') or '', plan_by)}</td>"
                    f"<td>{esc(row.get('species_id') or '')}</td>"
                    f"<td>{esc(row.get('module') or '')}</td>"
                    f"<td>{esc(row.get('control_class') or '')}</td>"
                    f"<td>{esc(_number(row.get('correlation') or ''))}</td>"
                    f"<td>{esc(_number(row.get('pvalue') or ''))}</td>"
                    "</tr>"
                )
            trait_bits.append(
                '<div class="scroller"><table><thead><tr>'
                "<th>Study</th><th>Species</th><th>Module ID</th><th>Class</th><th>Correlation</th><th>p</th>"
                f"</tr></thead><tbody>{''.join(trait_rows)}</tbody></table></div>"
            )
        if not trait_bits:
            trait_bits.append('<p class="note">Eigengene correlations appear here after a study is run.</p>')
        classes = (
            '<section class="panel"><h2>Eigengenes and graft class</h2>'
            '<p class="note">Each number is the Pearson correlation of that module eigengene with a graft class in the same study.</p>'
            f"{''.join(trait_bits)}</section>"
        )
        drawing = _module_drawing(
            modules, links or [], power_rows, targets, plan, eigengenes, samples, annotations, enrichment
        )
        body = style + stats + studies + overview_html + _dendrogram_html(groups, dendrograms, plan_by) + drawing + genes + classes
    return page(
        "WGCNA",
        "WGCNA",
        f"One study and one species at a time. A group runs when it has at least {cutoff} samples. "
        "Smaller groups are listed and skipped. WGCNA color names are arbitrary module IDs; inspect the "
        "gene annotations, GO enrichment, and eigengene behavior below to interpret each module. "
        "The Spearman neighborhood stays on the Spearman page.",
        "wgcna",
        body,
        "Soft-threshold power is chosen inside each study. kME is the correlation of a gene with its module eigengene. "
        "The Spearman page is a correlation neighborhood, not these modules.",
    )


def write_report(out_dir: Path, html: str, report_dir: str) -> None:
    dest = out_dir / "wgcna.html"
    dest.write_text(html)
    if report_dir:
        report = Path(report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / "wgcna.html").write_text(html)
        refresh_report_nav(report)
    print(f"[wgcna] {dest}")


def main() -> None:
    args = parse_args()
    if args.command == "prepare":
        prepare(args.counts, args.samples, args.out_dir, args.min_samples)
        return
    groups = read_tsv(args.groups)
    samples = read_tsv(args.samples) if args.samples else []
    annotations = annotation_maps(args.gff) if args.gff else {}
    targets = read_tsv(args.targets) if args.targets else []
    plan = read_tsv(args.plan) if args.plan else []
    modules, eigengenes, power_rows, traits, links = assemble(groups, args.results, targets)
    enrichment = enrichment_from(modules, annotations)
    summary = module_summary_rows(modules, traits, enrichment, targets, annotations)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(out_dir / "wgcna_groups.tsv", groups, GROUP_FIELDS)
    write_tsv(out_dir / "wgcna_modules.tsv", modules, MODULE_FIELDS)
    write_tsv(out_dir / "wgcna_eigengenes.tsv", eigengenes, EIGEN_FIELDS)
    write_tsv(out_dir / "wgcna_power.tsv", power_rows, POWER_FIELDS)
    write_tsv(out_dir / "wgcna_traits.tsv", traits, TRAIT_FIELDS)
    write_tsv(out_dir / "wgcna_edges.tsv", links, LINK_FIELDS)
    write_tsv(out_dir / "wgcna_enrichment.tsv", enrichment, ENRICHMENT_FIELDS)
    write_tsv(out_dir / "wgcna_module_summary.tsv", summary, SUMMARY_FIELDS)
    write_report(
        out_dir,
        render(
            groups, modules, power_rows, traits, targets, plan, links,
            eigengenes=eigengenes, samples=samples, annotations=annotations, enrichment=enrichment,
            dendrograms=load_dendrograms(args.results),
        ),
        args.report_dir,
    )


if __name__ == "__main__":
    main()
