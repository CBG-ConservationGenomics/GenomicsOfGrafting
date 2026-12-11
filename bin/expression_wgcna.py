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
import math
from pathlib import Path

from expression_common import locus_key, read_tsv, variance, write_tsv
from expression_de import load_counts, size_factors
from expression_manifest import CURATED_CLASSES
from expression_network import sample_groups
from write_summary_pages import esc, page, refresh_report_nav


DEFAULT_MIN_SAMPLES = 15
MIN_VARIANCE = 1e-4
MIN_GENES = 4
WAIT_NOTE = "class correlation waited for the sample sheet"
ONE_CLASS_NOTE = "only one graft class is filled, so the eigengene correlation was not estimated"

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


def assemble(
    groups: list[dict],
    results_dir: str,
    targets: list[dict],
) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    found = {}
    for directory in _result_dirs(Path(results_dir)):
        meta = _one(directory / "meta.tsv")
        key = (meta.get("study_id") or "", meta.get("species_id") or "")
        found[key] = directory
    modules: list[dict] = []
    eigengenes: list[dict] = []
    power_rows: list[dict] = []
    traits: list[dict] = []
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
    return modules, eigengenes, power_rows, traits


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


def _study_label(study_id: str, plan_by: dict[str, dict]) -> str:
    citation = (plan_by.get(study_id, {}).get("citation") or "").strip()
    if citation and citation != study_id:
        return f"{esc(citation)}<small>{esc(study_id)}</small>"
    return esc(study_id or "This study")


def render(
    groups: list[dict],
    modules: list[dict],
    power_rows: list[dict],
    traits: list[dict],
    targets: list[dict],
    plan: list[dict],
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
                "<th>Gene</th><th>Locus</th><th>Study</th><th>Species</th><th>Module</th><th>kME</th>"
                f"</tr></thead><tbody>{''.join(gene_rows)}</tbody></table></div>"
            )
        else:
            genes_html = '<p class="note">No characterized gene was in a WGCNA module table.</p>'
        genes = (
            '<section class="panel"><h2>Characterized genes</h2>'
            '<p class="note">Module colors are from WGCNA. Grey is the unassigned set. '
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
                "<th>Study</th><th>Species</th><th>Module</th><th>Class</th><th>Correlation</th><th>p</th>"
                f"</tr></thead><tbody>{''.join(trait_rows)}</tbody></table></div>"
            )
        if not trait_bits:
            trait_bits.append('<p class="note">Eigengene correlations appear here after a study is run.</p>')
        classes = (
            '<section class="panel"><h2>Eigengenes and graft class</h2>'
            '<p class="note">Each number is the Pearson correlation of that module eigengene with a graft class in the same study.</p>'
            f"{''.join(trait_bits)}</section>"
        )
        body = style + stats + studies + genes + classes
    return page(
        "WGCNA",
        "WGCNA",
        f"One study and one species at a time. A group runs when it has at least {cutoff} samples. "
        "Smaller groups are listed and skipped. The Spearman neighborhood stays on the Network page.",
        "wgcna",
        body,
        "Soft-threshold power is chosen inside each study. kME is the correlation of a gene with its module eigengene. "
        "network.html remains the Spearman view.",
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
    targets = read_tsv(args.targets) if args.targets else []
    plan = read_tsv(args.plan) if args.plan else []
    modules, eigengenes, power_rows, traits = assemble(groups, args.results, targets)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(out_dir / "wgcna_groups.tsv", groups, GROUP_FIELDS)
    write_tsv(out_dir / "wgcna_modules.tsv", modules, MODULE_FIELDS)
    write_tsv(out_dir / "wgcna_eigengenes.tsv", eigengenes, EIGEN_FIELDS)
    write_tsv(out_dir / "wgcna_power.tsv", power_rows, POWER_FIELDS)
    write_tsv(out_dir / "wgcna_traits.tsv", traits, TRAIT_FIELDS)
    write_report(out_dir, render(groups, modules, power_rows, traits, targets, plan), args.report_dir)


if __name__ == "__main__":
    main()
