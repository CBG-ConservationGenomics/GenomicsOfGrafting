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
from write_summary_pages import esc, page, refresh_report_nav


DEFAULT_MIN_SAMPLES = 15
MIN_VARIANCE = 1e-4
MIN_GENES = 4
MAX_MODULE_GENES = 40
MAX_LINKS_PER_GENE = 8
MIN_ADJACENCY = 0.02
UNASSIGNED_MODULES = {"grey", "gray"}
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
LINK_FIELDS = ("study_id", "species_id", "module", "gene_a", "gene_b", "adjacency")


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


def _module_payload(
    modules: list[dict],
    links: list[dict],
    power_rows: list[dict],
    targets: list[dict],
    plan: list[dict],
) -> dict:
    plan_by = {row.get("study_id") or "": row for row in plan}
    power_by = {(row.get("study_id") or "", row.get("species_id") or ""): row for row in power_rows}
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
                "modules": [],
            },
        )
        if species_id not in names_by_species:
            names_by_species[species_id] = _target_keys(targets, species_id)
        names = names_by_species[species_id]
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
        study["modules"].append(
            {
                "name": module,
                "unassigned": module.lower() in UNASSIGNED_MODULES,
                "genes": [
                    {
                        "id": row.get("gene_id") or "",
                        "name": names.get(locus_key(row.get("gene_id") or ""), ""),
                        "kME": _number(row.get("kME") or ""),
                        "target": row.get("is_target") == "yes",
                    }
                    for row in drawn
                ],
                "links": edges,
            }
        )
    ordered = []
    for study in studies.values():
        study["modules"].sort(key=lambda item: (item["unassigned"], item["name"]))
        ordered.append(study)
    ordered.sort(key=lambda item: (item["id"], item["species"]))
    return {"studies": ordered}


_MODULE_SCRIPT = r"""
<style>
  .mod-controls { display: flex; flex-wrap: wrap; gap: 0.85rem 1.2rem; align-items: end; margin: 0.2rem 0 0.9rem; }
  .mod-controls label { display: flex; flex-direction: column; gap: 0.25rem; font-size: 0.75rem; letter-spacing: 0.04em; text-transform: uppercase; color: var(--muted); font-weight: 600; }
  .mod-controls select { font: inherit; text-transform: none; letter-spacing: 0; color: var(--ink); font-weight: 500; background: var(--paper); border: 1px solid var(--line); border-radius: 8px; padding: 0.35rem 0.5rem; }
  #wgcna-net { width: 100%; height: auto; display: block; min-width: 640px; }
  #wgcna-net text { font-family: "Avenir Next", "Segoe UI", sans-serif; }
  #wgcna-links td.num, #wgcna-links th.num { text-align: right; font-variant-numeric: tabular-nums; }
</style>
<section class="panel" id="module-network">
  <h2>Module network</h2>
  <p class="note">Each color is a WGCNA module from the topological overlap. Edges are the signed adjacency at that study's soft-threshold power, among the characterized genes and the highest-kME genes. The study menu names the species in that experiment. Grey is unassigned and is not linked. The Spearman page is a different graph.</p>
  <div class="mod-controls">
    <label>Study <select id="wgcna-study"></select></label>
    <label>Module <select id="wgcna-module"></select></label>
  </div>
  <p class="note" id="wgcna-module-summary"></p>
  <div class="net-stage"><svg id="wgcna-net" viewBox="0 0 1000 640" role="img" aria-label="WGCNA module"></svg></div>
  <div class="scroller"><table id="wgcna-links"><thead><tr><th>Gene</th><th>Gene</th><th class="num">Adjacency</th><th class="num">kME</th></tr></thead><tbody></tbody></table></div>
</section>
<script type="application/json" id="wgcna-module-data">__PAYLOAD__</script>
<script>
(function () {
  const data = JSON.parse(document.getElementById("wgcna-module-data").textContent);
  const studyBox = document.getElementById("wgcna-study");
  const moduleBox = document.getElementById("wgcna-module");
  const summary = document.getElementById("wgcna-module-summary");
  const svg = document.getElementById("wgcna-net");
  const tableBody = document.querySelector("#wgcna-links tbody");
  const NS = "http://www.w3.org/2000/svg";
  const fallback = { grey60: "#8d8d8d", gray60: "#8d8d8d" };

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
  function add(parent, tag, attrs) {
    const node = document.createElementNS(NS, tag);
    Object.keys(attrs).forEach(function (key) { node.setAttribute(key, attrs[key]); });
    parent.appendChild(node);
    return node;
  }
  if (!data.studies.length) {
    summary.textContent = "No WGCNA module was written for this count matrix.";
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
      option.textContent = item.unassigned ? item.name + " (unassigned)" : item.name;
      moduleBox.appendChild(option);
    });
  }
  function draw() {
    const current = study();
    const item = moduleOf();
    svg.replaceChildren();
    tableBody.replaceChildren();
    if (!current || !item) {
      summary.textContent = "This study has no module to draw.";
      return;
    }
    const power = current.power ? " Power " + current.power + "." : "";
    const experiment = current.label ? current.label + " · " : "";
    summary.textContent = item.unassigned
      ? experiment + item.name + " is the unassigned set. WGCNA does not treat it as a module, so it is drawn without edges."
      : experiment + item.name + " · " + item.genes.length + " genes · " + item.links.length + " adjacency edges." + power;
    const cx = 500, cy = 320, radius = 230;
    const at = {};
    item.genes.forEach(function (gene, index) {
      const angle = (Math.PI * 2 * index) / Math.max(item.genes.length, 1) - Math.PI / 2;
      at[gene.id] = { x: cx + radius * Math.cos(angle), y: cy + radius * Math.sin(angle), gene: gene };
    });
    const byId = {};
    item.genes.forEach(function (gene) { byId[gene.id] = gene; });
    item.links.forEach(function (link) {
      const from = at[link.a], to = at[link.b];
      if (!from || !to) return;
      add(svg, "line", { x1: from.x, y1: from.y, x2: to.x, y2: to.y, stroke: "#5e584e", "stroke-width": String(1 + 3 * link.w), "stroke-opacity": String(0.25 + 0.65 * link.w) });
    });
    item.genes.forEach(function (gene) {
      const spot = at[gene.id];
      const fill = colorOf(item.name);
      add(svg, "circle", { cx: spot.x, cy: spot.y, r: gene.target ? 16 : 11, fill: fill, stroke: gene.target ? "#1c1915" : "#fffdf8", "stroke-width": gene.target ? 2.5 : 1 });
      const text = add(svg, "text", { x: spot.x, y: spot.y - (gene.target ? 22 : 16), "text-anchor": "middle", "font-size": "12", fill: "#1c1915" });
      text.textContent = labelOf(gene);
    });
    item.links.forEach(function (link) {
      const row = document.createElement("tr");
      const left = byId[link.a], right = byId[link.b];
      [labelOf(left || {id: link.a}), labelOf(right || {id: link.b}), link.w.toFixed(2), (left && left.kME) || ""].forEach(function (value, index) {
        const cell = document.createElement("td");
        if (index >= 2) cell.className = "num";
        cell.textContent = value;
        row.appendChild(cell);
      });
      tableBody.appendChild(row);
    });
  }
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
) -> str:
    payload = _module_payload(modules, links, power_rows, targets, plan)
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
        drawing = _module_drawing(modules, links or [], power_rows, targets, plan)
        body = style + stats + studies + drawing + genes + classes
    return page(
        "WGCNA",
        "WGCNA",
        f"One study and one species at a time. A group runs when it has at least {cutoff} samples. "
        "Smaller groups are listed and skipped. The module drawing uses the WGCNA colors and the signed adjacency at the chosen power. "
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
    targets = read_tsv(args.targets) if args.targets else []
    plan = read_tsv(args.plan) if args.plan else []
    modules, eigengenes, power_rows, traits, links = assemble(groups, args.results, targets)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(out_dir / "wgcna_groups.tsv", groups, GROUP_FIELDS)
    write_tsv(out_dir / "wgcna_modules.tsv", modules, MODULE_FIELDS)
    write_tsv(out_dir / "wgcna_eigengenes.tsv", eigengenes, EIGEN_FIELDS)
    write_tsv(out_dir / "wgcna_power.tsv", power_rows, POWER_FIELDS)
    write_tsv(out_dir / "wgcna_traits.tsv", traits, TRAIT_FIELDS)
    write_tsv(out_dir / "wgcna_edges.tsv", links, LINK_FIELDS)
    write_report(out_dir, render(groups, modules, power_rows, traits, targets, plan, links), args.report_dir)


if __name__ == "__main__":
    main()
