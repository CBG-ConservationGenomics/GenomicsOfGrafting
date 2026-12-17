#!/usr/bin/env python3
"""Cross-species WGCNA comparison through orthogroups.

Every (study_id, species_id) WGCNA network stays a separate dataset. Genes are
mapped to OrthoFinder orthogroups so modules from different species can be
compared on a shared orthogroup universe:

1. Comparison tables: gene -> orthogroup, module, kME, candidate status, and
   identifier QC (unmatched, duplicate, transcript-like, multi-orthogroup).
2. Comparable orthogroups: per-dataset status (in network, excluded from the
   expression analysis, or no gene of that species in the orthogroup), the
   pairwise shared universe, shared single-copy and multicopy orthogroups, and
   paralogs that occupy different modules.
3. Module composition: each module becomes a set of unique orthogroups inside
   the pairwise universe; shared counts, Jaccard, a one-sided hypergeometric
   test with Benjamini-Hochberg FDR, and correspondence / split / merge calls.
4. Candidate families: orthogroup x dataset table of copies, modules, and kME.
5. Aligned network panels on shared orthogroup coordinates.
6. Preservation plan for WGCNA::modulePreservation (single-copy and summed
   orthogroup features), run by expression_wgcna_preservation.R.
7. wgcna_compare.html assembles the overview, panels, and preservation.

Expression code here avoids numpy, pandas, scipy, and Biopython.
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv
from expression_heatmap import heat_color, heat_style
from expression_wgcna import (
    MIN_VARIANCE,
    UNASSIGNED_MODULES,
    _bh_fdr,
    _hypergeom_sf,
    _log_matrix,
    _pearson,
    _signed_adjacency,
)
from gff_genes import gene_maps
from species_ids import canonical_species
from write_summary_pages import esc, page, refresh_report_nav


MIN_SHARED = 3
FDR_CUTOFF = 0.05
MIN_PRES_FEATURES = 30
MAX_PANEL_NODES = 40
PANEL_TOP_K = 3
DEFAULT_MAX_PANELS = 6
DEFAULT_FOCAL = "DOF5.6"
TRANSCRIPT_RE = re.compile(r"^(XM_|NM_|XR_|NR_|rna-|transcript:)|\.\d+\.\d+$|-R[A-Z]$|\.t\d+$", re.I)

EDGE_RULE = (
    f"Each orthogroup node keeps its {PANEL_TOP_K} strongest signed-adjacency partners among the panel nodes "
    "in that dataset (an edge is drawn when it is in either endpoint's list). Adjacency is (0.5 + 0.5·r)^β at "
    "that dataset's soft-threshold power β. The same rule is applied to both datasets."
)
MULTICOPY_RULE = (
    "A multicopy orthogroup is drawn as one node, represented by its highest-|kME| copy in that module "
    "(or, when no copy is in that module, its highest-|kME| copy in the network)."
)
PRES_RULE = (
    "single_copy: orthogroups with exactly one gene in each species' genome and in each network; "
    "og_sum: every orthogroup in both networks, expressed as log2(sum of normalized counts of its expressed copies + 1), "
    "with the reference module taken from its highest-|kME| copy."
)

GENE_FIELDS = (
    "study_id", "species_id", "gene_id", "orthogroup", "og_status", "copies_in_genome",
    "module", "kME", "is_candidate", "candidate_gene", "qc_flags",
)
DATASET_FIELDS = (
    "dataset", "study_id", "species_id", "n_samples", "conditions", "timepoints", "n_genes",
    "power", "scale_free_r2", "power_note", "min_samples", "filtering",
    "genes_in_orthogroups", "genes_unassigned_singleton", "genes_not_in_orthogroups",
    "duplicate_records", "transcript_like_ids", "genes_multi_og", "ogs_in_network",
)
OG_FIELDS = (
    "orthogroup", "study_id", "species_id", "status", "copies_in_genome",
    "genes_in_network", "modules", "paralogs_split", "is_candidate",
)
PAIR_FIELDS = (
    "dataset_a", "dataset_b", "relation", "ogs_in_a", "ogs_in_b", "shared_universe",
    "shared_single_copy", "shared_multicopy", "paralog_split_a", "paralog_split_b",
    "excluded_in_a", "absent_in_a", "excluded_in_b", "absent_in_b",
)
OVERLAP_FIELDS = (
    "dataset_a", "dataset_b", "module_a", "module_b", "size_a", "size_b", "shared",
    "jaccard", "universe", "pvalue", "fdr", "significant", "shared_candidates",
)
CORR_FIELDS = ("dataset_a", "module_a", "dataset_b", "call", "partners", "best_partner", "best_jaccard")
CAND_FIELDS = (
    "orthogroup", "candidate_genes", "focal", "study_id", "species_id", "status",
    "copies_in_genome", "genes", "paralog_divergence", "corresponding_modules",
)
PANEL_FIELDS = (
    "panel", "dataset_a", "module_a", "dataset_b", "module_b", "shared", "jaccard", "fdr",
    "n_nodes", "edge_rule", "multicopy_rule",
)
PANEL_NODE_FIELDS = (
    "panel", "dataset", "orthogroup", "label", "x", "y", "status", "gene_id", "module",
    "kME", "connectivity", "is_candidate", "is_focal", "labelled",
)
PANEL_EDGE_FIELDS = ("panel", "dataset", "orthogroup_a", "orthogroup_b", "gene_a", "gene_b", "adjacency")
PRES_PLAN_FIELDS = (
    "ref_dataset", "ref_species", "test_dataset", "test_species", "og_mode", "ref_matrix",
    "test_matrix", "ref_colors", "n_shared_features", "n_ref_samples", "n_test_samples", "skip_reason",
)

OUTPUTS = {
    "genes": "wgcna_compare_genes.tsv",
    "datasets": "wgcna_compare_datasets.tsv",
    "orthogroups": "wgcna_compare_orthogroups.tsv",
    "pairs": "wgcna_compare_pairs.tsv",
    "overlap": "wgcna_compare_overlap.tsv",
    "correspondence": "wgcna_compare_correspondence.tsv",
    "candidates": "wgcna_compare_candidates.tsv",
    "panels": "wgcna_compare_panels.tsv",
    "panel_nodes": "wgcna_compare_panel_nodes.tsv",
    "panel_edges": "wgcna_compare_panel_edges.tsv",
    "preservation": "wgcna_compare_preservation.tsv",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    prep = commands.add_parser("prepare")
    prep.add_argument("--modules", required=True, help="wgcna_modules.tsv")
    prep.add_argument("--groups", required=True, help="wgcna_groups.tsv")
    prep.add_argument("--power", required=True, help="wgcna_power.tsv")
    prep.add_argument("--matrices", required=True, help="prepared/groups directory from WGCNA")
    prep.add_argument("--samples", default="")
    prep.add_argument("--targets", default="")
    prep.add_argument("--families", default="", help="selected_orthogroups.tsv (fallback orthogroup source)")
    prep.add_argument("--orthogroups", nargs="*", default=[], help="Orthogroups.tsv and Orthogroups_UnassignedGenes.tsv")
    prep.add_argument("--gff", nargs="*", default=[])
    prep.add_argument("--focal", default=DEFAULT_FOCAL, help="Comma-separated focal gene names")
    prep.add_argument("--max-panels", type=int, default=DEFAULT_MAX_PANELS)
    prep.add_argument("--out-dir", required=True)

    rend = commands.add_parser("render")
    rend.add_argument("--dir", required=True, help="Directory with the wgcna_compare_*.tsv tables")
    rend.add_argument("--traits", default="")
    rend.add_argument("--plan", default="")
    rend.add_argument("--report-dir", default="")
    return parser.parse_args()


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------


def dataset_id(study_id: str, species_id: str) -> str:
    return f"{study_id}:{species_id}"


def split_dataset(value: str) -> tuple[str, str]:
    study, _sep, species = (value or "").partition(":")
    return study, species


def _norm_name(value: str) -> str:
    return re.sub(r"[^a-z0-9]", "", (value or "").lower())


def is_focal(names: set[str] | list[str], focal: list[str]) -> bool:
    wanted = [_norm_name(item) for item in focal if _norm_name(item)]
    for name in names:
        norm = _norm_name(name)
        if norm and any(norm == want or norm.endswith(want) for want in wanted):
            return True
    return False


def load_orthogroups(paths: list[str], families: list[dict]) -> tuple[dict, dict, str]:
    """(og -> species -> proteins, species -> unassigned proteins, source label)."""
    members: dict[str, dict[str, set[str]]] = {}
    singletons: dict[str, set[str]] = {}
    for item in paths:
        path = Path(item)
        if not path.is_file() or path.stat().st_size == 0:
            continue
        unassigned = "unassigned" in path.name.lower()
        with path.open(errors="replace") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            if not header or header[0].strip() != "Orthogroup":
                continue
            species_cols = [canonical_species(col) for col in header[1:]]
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                og = parts[0].strip()
                if not og:
                    continue
                for species, cell in zip(species_cols, parts[1:]):
                    for token in cell.split(","):
                        token = token.strip()
                        if not token:
                            continue
                        if unassigned:
                            singletons.setdefault(species, set()).add(token)
                        else:
                            members.setdefault(og, {}).setdefault(species, set()).add(token)
    if members:
        return members, singletons, "OrthoFinder Orthogroups.tsv (all orthogroups)"
    for row in families:
        og = (row.get("Orthogroup") or "").strip()
        raw = (row.get("members") or "").strip()
        if not og or not raw:
            continue
        for token in raw.split(","):
            token = token.strip()
            if not token or "|" not in token:
                continue
            members.setdefault(og, {}).setdefault(canonical_species(token), set()).add(token)
    if members:
        return members, singletons, "selected_orthogroups.tsv (selected families only; pass --orthogroups for all orthogroups)"
    return members, singletons, ""


def gene_key_for(species_id: str, token: str, maps: dict[str, dict[str, str]]) -> str:
    protein = token.split("|")[-1].strip()
    mapping = maps.get(species_id) or {}
    gene = mapping.get(protein) or mapping.get(protein.split(".")[0]) or protein
    return locus_key(gene)


def orthogroup_index(members: dict, singletons: dict, maps: dict) -> tuple[dict, dict, dict]:
    """gene_ogs[species][gene_key] -> {og}; copies[og][species] -> {gene_key}; singleton keys per species."""
    gene_ogs: dict[str, dict[str, set[str]]] = {}
    copies: dict[str, dict[str, set[str]]] = {}
    for og, by_species in members.items():
        for species, tokens in by_species.items():
            for token in tokens:
                key = gene_key_for(species, token, maps)
                if not key:
                    continue
                gene_ogs.setdefault(species, {}).setdefault(key, set()).add(og)
                copies.setdefault(og, {}).setdefault(species, set()).add(key)
    single_keys: dict[str, set[str]] = {}
    for species, tokens in singletons.items():
        for token in tokens:
            key = gene_key_for(species, token, maps)
            if key:
                single_keys.setdefault(species, set()).add(key)
    return gene_ogs, copies, single_keys


def _float(value: object, default: float = 0.0) -> float:
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return default
    return number if math.isfinite(number) else default


def candidate_index(targets: list[dict]) -> tuple[dict[str, dict[str, str]], dict[str, set[str]]]:
    """Per-species locus key -> gene label, and orthogroup -> candidate labels."""
    by_species: dict[str, dict[str, str]] = {}
    og_labels: dict[str, set[str]] = {}
    for row in targets:
        species = (row.get("species_id") or "").strip()
        label = (row.get("gene") or row.get("locus_id") or "").strip()
        og = (row.get("Orthogroup") or "").strip()
        if og and label:
            og_labels.setdefault(og, set()).add(label)
        for value in (row.get("locus_id") or "", row.get("protein_id") or ""):
            key = locus_key(value)
            if key and species:
                by_species.setdefault(species, {}).setdefault(key, label or key)
    return by_species, og_labels


def matrix_dirs(root: str) -> dict[str, Path]:
    found: dict[str, Path] = {}
    base = Path(root)
    if not base.is_dir():
        return found
    for item in sorted(base.iterdir()):
        meta = item / "meta.tsv"
        if not item.is_dir() or not meta.is_file():
            continue
        rows = read_tsv(meta)
        if rows:
            found[dataset_id(rows[0].get("study_id") or "", rows[0].get("species_id") or "")] = item
    return found


# ----------------------------------------------------------------------------
# Step 1-2: datasets, gene table, orthogroup status
# ----------------------------------------------------------------------------


def build_datasets(
    modules: list[dict],
    groups: list[dict],
    power_rows: list[dict],
    samples: list[dict],
    dirs: dict[str, Path],
    gene_ogs: dict,
    copies: dict,
    single_keys: dict,
    cand_species: dict,
    cand_og_labels: dict,
) -> tuple[list[dict], list[dict], list[dict]]:
    run_keys = [
        dataset_id(row.get("study_id") or "", row.get("species_id") or "")
        for row in groups
        if (row.get("status") or "") == "run"
    ]
    group_by = {dataset_id(r.get("study_id") or "", r.get("species_id") or ""): r for r in groups}
    power_by = {dataset_id(r.get("study_id") or "", r.get("species_id") or ""): r for r in power_rows}
    sheet_by = {(row.get("sample") or ""): row for row in samples}
    rows_by: dict[str, list[dict]] = {}
    for row in modules:
        key = dataset_id(row.get("study_id") or "", row.get("species_id") or "")
        rows_by.setdefault(key, []).append(row)

    datasets: list[dict] = []
    gene_rows: list[dict] = []
    for key in sorted(set(run_keys) | set(rows_by)):
        rows = rows_by.get(key, [])
        if not rows:
            continue
        study, species = split_dataset(key)
        seen: set[str] = set()
        og_genes: dict[str, list[tuple[str, str, float]]] = {}
        counts = {"mapped": 0, "unassigned_singleton": 0, "not_in_orthogroups": 0}
        dup = transcript_like = multi = 0
        cand_keys = cand_species.get(species, {})
        for row in rows:
            gene = (row.get("gene_id") or "").strip()
            if not gene:
                continue
            flags: list[str] = []
            if gene in seen:
                dup += 1
                continue
            seen.add(gene)
            key_gene = locus_key(gene)
            ogs = gene_ogs.get(species, {}).get(key_gene) or gene_ogs.get(species, {}).get(gene) or set()
            og = ""
            if len(ogs) > 1:
                multi += 1
                flags.append("multiple_orthogroups:" + ";".join(sorted(ogs)))
            if ogs:
                og = sorted(ogs)[0]
                status = "mapped"
            elif key_gene in single_keys.get(species, set()):
                status = "unassigned_singleton"
            else:
                status = "not_in_orthogroups"
                if TRANSCRIPT_RE.search(gene):
                    transcript_like += 1
                    flags.append("transcript_like_id")
            counts[status] += 1
            module = (row.get("module") or "").strip()
            kme = _float(row.get("kME"))
            label = cand_keys.get(key_gene, "")
            if not label and og in cand_og_labels and (row.get("is_target") or "") == "yes":
                label = "; ".join(sorted(cand_og_labels[og]))
            candidate = bool(label) or (row.get("is_target") or "") == "yes"
            if og:
                og_genes.setdefault(og, []).append((gene, module, kme))
            gene_rows.append(
                {
                    "study_id": study,
                    "species_id": species,
                    "gene_id": gene,
                    "orthogroup": og,
                    "og_status": status,
                    "copies_in_genome": str(len(copies.get(og, {}).get(species, set()))) if og else "",
                    "module": module,
                    "kME": row.get("kME") or "",
                    "is_candidate": "yes" if candidate else "no",
                    "candidate_gene": label,
                    "qc_flags": ",".join(flags),
                }
            )
        directory = dirs.get(key)
        sample_names: list[str] = []
        classes: dict[str, int] = {}
        if directory:
            for srow in read_tsv(directory / "samples.tsv"):
                name = srow.get("sample") or ""
                sample_names.append(name)
                cls = (srow.get("control_class") or "").strip() or "unfilled"
                classes[cls] = classes.get(cls, 0) + 1
        times = sorted(
            {
                f"{(sheet_by.get(name) or {}).get('time_value', '')} {(sheet_by.get(name) or {}).get('time_unit', '')}".strip()
                for name in sample_names
                if (sheet_by.get(name) or {}).get("time_value")
            }
        )
        prow = power_by.get(key, {})
        grow = group_by.get(key, {})
        datasets.append(
            {
                "dataset": key,
                "study_id": study,
                "species_id": species,
                "n_samples": prow.get("n_samples") or grow.get("n_samples") or str(len(sample_names)),
                "conditions": "; ".join(f"{cls} ({n})" for cls, n in sorted(classes.items())),
                "timepoints": "; ".join(times),
                "n_genes": prow.get("n_genes") or grow.get("n_genes") or str(len(seen)),
                "power": prow.get("power") or "",
                "scale_free_r2": prow.get("scale_free_r2") or "",
                "power_note": prow.get("power_note") or "",
                "min_samples": grow.get("min_samples") or "",
                "filtering": (
                    f"genes with counts and variance ≥ {MIN_VARIANCE:g} in this group; log2(median-of-ratios + 1); "
                    "signed network; minModuleSize min(30, max(4, genes/5)); mergeCutHeight 0.25"
                ),
                "genes_in_orthogroups": str(counts["mapped"]),
                "genes_unassigned_singleton": str(counts["unassigned_singleton"]),
                "genes_not_in_orthogroups": str(counts["not_in_orthogroups"]),
                "duplicate_records": str(dup),
                "transcript_like_ids": str(transcript_like),
                "genes_multi_og": str(multi),
                "ogs_in_network": str(len(og_genes)),
                "_og_genes": og_genes,
                "_dir": directory,
            }
        )
    og_rows: list[dict] = []
    all_ogs = sorted({og for ds in datasets for og in ds["_og_genes"]})
    for og in all_ogs:
        for ds in datasets:
            species = ds["species_id"]
            genes = ds["_og_genes"].get(og, [])
            og_rows.append(
                {
                    "orthogroup": og,
                    "study_id": ds["study_id"],
                    "species_id": species,
                    "status": og_status(ds, og, copies),
                    "copies_in_genome": str(len(copies.get(og, {}).get(species, set()))),
                    "genes_in_network": str(len(genes)),
                    "modules": ";".join(sorted({g[1] for g in genes})),
                    "paralogs_split": "yes" if paralogs_split(genes) else "no",
                    "is_candidate": "yes" if og in cand_og_labels else "no",
                }
            )
    return datasets, gene_rows, og_rows


def og_status(ds: dict, og: str, copies: dict) -> str:
    if og in ds["_og_genes"]:
        return "in_network"
    if copies.get(og, {}).get(ds["species_id"]):
        return "excluded_from_expression"
    return "absent_from_genome"


def paralogs_split(genes: list[tuple[str, str, float]]) -> bool:
    modules = {module for _gene, module, _kme in genes if module and module not in UNASSIGNED_MODULES}
    return len(genes) >= 2 and len(modules) >= 2


# ----------------------------------------------------------------------------
# Step 2-3: pairwise universe, module overlap, correspondence
# ----------------------------------------------------------------------------


def module_sets(ds: dict, universe: set[str]) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for og in universe:
        for _gene, module, _kme in ds["_og_genes"].get(og, []):
            if module:
                sets.setdefault(module, set()).add(og)
    return sets


def compare_pairs(datasets: list[dict], copies: dict, cand_og_labels: dict) -> tuple[list[dict], list[dict], list[dict]]:
    pair_rows: list[dict] = []
    overlap_rows: list[dict] = []
    corr_rows: list[dict] = []
    for i, ds_a in enumerate(datasets):
        for ds_b in datasets[i + 1 :]:
            a_ogs = set(ds_a["_og_genes"])
            b_ogs = set(ds_b["_og_genes"])
            universe = a_ogs & b_ogs
            sp_a, sp_b = ds_a["species_id"], ds_b["species_id"]
            single = {
                og for og in universe
                if len(copies.get(og, {}).get(sp_a, ())) == 1 and len(copies.get(og, {}).get(sp_b, ())) == 1
            }
            pair_rows.append(
                {
                    "dataset_a": ds_a["dataset"],
                    "dataset_b": ds_b["dataset"],
                    "relation": "cross-species" if sp_a != sp_b else "same species, different study",
                    "ogs_in_a": str(len(a_ogs)),
                    "ogs_in_b": str(len(b_ogs)),
                    "shared_universe": str(len(universe)),
                    "shared_single_copy": str(len(single)),
                    "shared_multicopy": str(len(universe) - len(single)),
                    "paralog_split_a": str(sum(1 for og in universe if paralogs_split(ds_a["_og_genes"][og]))),
                    "paralog_split_b": str(sum(1 for og in universe if paralogs_split(ds_b["_og_genes"][og]))),
                    "excluded_in_a": str(sum(1 for og in b_ogs - a_ogs if og_status(ds_a, og, copies) == "excluded_from_expression")),
                    "absent_in_a": str(sum(1 for og in b_ogs - a_ogs if og_status(ds_a, og, copies) == "absent_from_genome")),
                    "excluded_in_b": str(sum(1 for og in a_ogs - b_ogs if og_status(ds_b, og, copies) == "excluded_from_expression")),
                    "absent_in_b": str(sum(1 for og in a_ogs - b_ogs if og_status(ds_b, og, copies) == "absent_from_genome")),
                }
            )
            sets_a = {m: s for m, s in module_sets(ds_a, universe).items() if m not in UNASSIGNED_MODULES}
            sets_b = {m: s for m, s in module_sets(ds_b, universe).items() if m not in UNASSIGNED_MODULES}
            n = len(universe)
            local: list[dict] = []
            pvalues: list[float] = []
            for mod_a, set_a in sorted(sets_a.items()):
                for mod_b, set_b in sorted(sets_b.items()):
                    shared = set_a & set_b
                    union = set_a | set_b
                    pvalue = _hypergeom_sf(len(shared), n, len(set_a), len(set_b)) if shared else 1.0
                    cands = sorted({label for og in shared for label in cand_og_labels.get(og, set())})
                    local.append(
                        {
                            "dataset_a": ds_a["dataset"],
                            "dataset_b": ds_b["dataset"],
                            "module_a": mod_a,
                            "module_b": mod_b,
                            "size_a": str(len(set_a)),
                            "size_b": str(len(set_b)),
                            "shared": str(len(shared)),
                            "jaccard": f"{(len(shared) / len(union)) if union else 0.0:.4g}",
                            "universe": str(n),
                            "pvalue": f"{pvalue:.4g}",
                            "shared_candidates": "; ".join(cands),
                            "_shared": shared,
                        }
                    )
                    pvalues.append(pvalue)
            for row, fdr in zip(local, _bh_fdr(pvalues)):
                row["fdr"] = f"{fdr:.4g}"
                row["significant"] = "yes" if fdr < FDR_CUTOFF and int(row["shared"]) >= MIN_SHARED else "no"
            overlap_rows.extend(local)
            corr_rows.extend(correspondence(local, ds_a["dataset"], ds_b["dataset"], "a", "b"))
            corr_rows.extend(correspondence(local, ds_b["dataset"], ds_a["dataset"], "b", "a"))
    return pair_rows, overlap_rows, corr_rows


def correspondence(rows: list[dict], name_x: str, name_y: str, x: str, y: str) -> list[dict]:
    sig = [row for row in rows if row["significant"] == "yes"]
    partners: dict[str, list[dict]] = {}
    reverse: dict[str, set[str]] = {}
    for row in sig:
        partners.setdefault(row[f"module_{x}"], []).append(row)
        reverse.setdefault(row[f"module_{y}"], set()).add(row[f"module_{x}"])
    modules = sorted({row[f"module_{x}"] for row in rows})
    out = []
    for module in modules:
        found = sorted(partners.get(module, []), key=lambda r: -_float(r["jaccard"]))
        if not found:
            call = "no_correspondence"
        elif len(found) >= 2:
            call = "split"
        elif len(reverse.get(found[0][f"module_{y}"], set())) >= 2:
            call = "merge"
        else:
            call = "one_to_one"
        out.append(
            {
                "dataset_a": name_x,
                "module_a": module,
                "dataset_b": name_y,
                "call": call,
                "partners": "; ".join(
                    f"{r[f'module_{y}']} (J={r['jaccard']}, n={r['shared']}, FDR={r['fdr']})" for r in found
                ),
                "best_partner": found[0][f"module_{y}"] if found else "",
                "best_jaccard": found[0]["jaccard"] if found else "",
            }
        )
    return out


# ----------------------------------------------------------------------------
# Step 4: candidate families
# ----------------------------------------------------------------------------


def candidate_rows(
    datasets: list[dict],
    overlap_rows: list[dict],
    copies: dict,
    cand_og_labels: dict,
    focal: list[str],
) -> list[dict]:
    sig_pairs: dict[tuple[str, str], set[tuple[str, str]]] = {}
    for row in overlap_rows:
        if row["significant"] == "yes":
            sig_pairs.setdefault((row["dataset_a"], row["dataset_b"]), set()).add((row["module_a"], row["module_b"]))
    by_name = {ds["dataset"]: ds for ds in datasets}
    rows: list[dict] = []
    ordered = sorted(cand_og_labels, key=lambda og: (not is_focal(cand_og_labels[og], focal), og))
    for og in ordered:
        labels = cand_og_labels[og]
        corresponding: list[str] = []
        for (name_a, name_b), pairs in sig_pairs.items():
            mods_a = {m for _g, m, _k in by_name[name_a]["_og_genes"].get(og, [])}
            mods_b = {m for _g, m, _k in by_name[name_b]["_og_genes"].get(og, [])}
            for mod_a, mod_b in sorted(pairs):
                if mod_a in mods_a and mod_b in mods_b:
                    corresponding.append(f"{name_a}:{mod_a} ↔ {name_b}:{mod_b}")
        for ds in datasets:
            genes = ds["_og_genes"].get(og, [])
            rows.append(
                {
                    "orthogroup": og,
                    "candidate_genes": "; ".join(sorted(labels)),
                    "focal": "yes" if is_focal(labels, focal) else "no",
                    "study_id": ds["study_id"],
                    "species_id": ds["species_id"],
                    "status": og_status(ds, og, copies),
                    "copies_in_genome": str(len(copies.get(og, {}).get(ds["species_id"], set()))),
                    "genes": "; ".join(
                        f"{gene} {module} ({kme:.2f})" for gene, module, kme in sorted(genes, key=lambda g: -abs(g[2]))
                    ),
                    "paralog_divergence": "yes" if paralogs_split(genes) else "no",
                    "corresponding_modules": "; ".join(corresponding),
                }
            )
    return rows


# ----------------------------------------------------------------------------
# Step 5: aligned network panels
# ----------------------------------------------------------------------------


def _rep(genes: list[tuple[str, str, float]], module: str) -> tuple[str, tuple[str, str, float] | None]:
    in_module = [g for g in genes if g[1] == module]
    if in_module:
        return "in_module", max(in_module, key=lambda g: abs(g[2]))
    if genes:
        return "other_module", max(genes, key=lambda g: abs(g[2]))
    return "", None


def spring_layout(nodes: list[str], weights: dict[tuple[str, str], float], iterations: int = 300) -> dict[str, tuple[float, float]]:
    """Deterministic Fruchterman-Reingold layout scaled to [0.06, 0.94]."""
    n = len(nodes)
    if n == 0:
        return {}
    if n == 1:
        return {nodes[0]: (0.5, 0.5)}
    pos = {
        node: [0.5 * math.cos(2 * math.pi * i / n), 0.5 * math.sin(2 * math.pi * i / n)]
        for i, node in enumerate(nodes)
    }
    k = math.sqrt(1.0 / n)
    temp = 0.12
    for _ in range(iterations):
        disp = {node: [0.0, 0.0] for node in nodes}
        for i in range(n):
            u = nodes[i]
            for j in range(i + 1, n):
                v = nodes[j]
                dx = pos[u][0] - pos[v][0]
                dy = pos[u][1] - pos[v][1]
                dist = max(1e-4, math.hypot(dx, dy))
                force = k * k / dist
                disp[u][0] += dx / dist * force
                disp[u][1] += dy / dist * force
                disp[v][0] -= dx / dist * force
                disp[v][1] -= dy / dist * force
        for (u, v), weight in weights.items():
            dx = pos[u][0] - pos[v][0]
            dy = pos[u][1] - pos[v][1]
            dist = max(1e-4, math.hypot(dx, dy))
            force = dist * dist / k * max(0.05, weight)
            disp[u][0] -= dx / dist * force
            disp[u][1] -= dy / dist * force
            disp[v][0] += dx / dist * force
            disp[v][1] += dy / dist * force
        for node in nodes:
            disp[node][0] -= 0.08 * pos[node][0]
            disp[node][1] -= 0.08 * pos[node][1]
            length = max(1e-9, math.hypot(*disp[node]))
            step = min(length, temp)
            pos[node][0] += disp[node][0] / length * step
            pos[node][1] += disp[node][1] / length * step
        temp = max(0.002, temp * 0.985)
    xs = [p[0] for p in pos.values()]
    ys = [p[1] for p in pos.values()]
    span_x = (max(xs) - min(xs)) or 1.0
    span_y = (max(ys) - min(ys)) or 1.0
    return {
        node: (0.06 + 0.88 * (p[0] - min(xs)) / span_x, 0.06 + 0.88 * (p[1] - min(ys)) / span_y)
        for node, p in pos.items()
    }


def build_panels(
    datasets: list[dict],
    overlap_rows: list[dict],
    copies: dict,
    cand_og_labels: dict,
    focal: list[str],
    max_panels: int,
) -> tuple[list[dict], list[dict], list[dict]]:
    by_name = {ds["dataset"]: ds for ds in datasets}
    cand_ogs = set(cand_og_labels)

    def module_ogs(ds: dict, module: str) -> set[str]:
        return {og for og, genes in ds["_og_genes"].items() if any(g[1] == module for g in genes)}

    scored = []
    for row in overlap_rows:
        if row["significant"] != "yes":
            continue
        ds_a, ds_b = by_name[row["dataset_a"]], by_name[row["dataset_b"]]
        either = module_ogs(ds_a, row["module_a"]) | module_ogs(ds_b, row["module_b"])
        n_cand = len(either & cand_ogs)
        n_focal = sum(1 for og in either & cand_ogs if is_focal(cand_og_labels[og], focal))
        scored.append((-n_focal, -n_cand, -int(row["shared"]), row["dataset_a"], row["module_a"], row))
    scored.sort(key=lambda item: item[:5])
    matrices: dict[str, dict[str, list[float]]] = {}
    panels: list[dict] = []
    node_rows: list[dict] = []
    edge_rows: list[dict] = []
    for index, item in enumerate(scored[: max(0, max_panels)], start=1):
        row = item[-1]
        panel = f"P{index}"
        ds_a, ds_b = by_name[row["dataset_a"]], by_name[row["dataset_b"]]
        mods = ((ds_a, row["module_a"]), (ds_b, row["module_b"]))
        in_a = module_ogs(ds_a, row["module_a"])
        in_b = module_ogs(ds_b, row["module_b"])
        shared_ogs = in_a & in_b
        # Module members with no expressed copy in the other network are drawn as missing nodes.
        missing_ogs = (in_a - set(ds_b["_og_genes"])) | (in_b - set(ds_a["_og_genes"]))
        pool = shared_ogs | ((in_a | in_b) & cand_ogs) | missing_ogs

        def rank(og: str) -> tuple:
            best = max((abs(g[2]) for ds, m in mods for g in ds["_og_genes"].get(og, []) if g[1] == m), default=0.0)
            return (og not in cand_ogs, og not in shared_ogs, -best, og)

        nodes = sorted(pool, key=rank)[:MAX_PANEL_NODES]
        per_ds: list[tuple[dict, str, dict, list[tuple[str, str, float]]]] = []
        union_weights: dict[tuple[str, str], float] = {}
        for ds, module in mods:
            name = ds["dataset"]
            if name not in matrices:
                directory = ds.get("_dir")
                matrices[name] = _log_matrix(directory / "matrix.tsv") if directory else {}
            matrix = matrices[name]
            power = int(_float(ds.get("power"), 6.0)) or 6
            info: dict[str, dict] = {}
            for og in nodes:
                status, rep = _rep(ds["_og_genes"].get(og, []), module)
                if rep is None:
                    status = og_status(ds, og, copies)
                info[og] = {"status": status, "rep": rep}
            present = [og for og in nodes if info[og]["rep"] and info[og]["rep"][0] in matrix]
            adjacency: dict[tuple[str, str], float] = {}
            for i, og_x in enumerate(present):
                for og_y in present[i + 1 :]:
                    corr = _pearson(matrix[info[og_x]["rep"][0]], matrix[info[og_y]["rep"][0]])
                    adjacency[(og_x, og_y)] = _signed_adjacency(corr, power)
            conn = {og: 0.0 for og in present}
            for (og_x, og_y), value in adjacency.items():
                conn[og_x] += value
                conn[og_y] += value
            max_conn = max(conn.values(), default=0.0) or 1.0
            kept: set[tuple[str, str]] = set()
            for og in present:
                mine = sorted(
                    ((value, pair) for pair, value in adjacency.items() if og in pair),
                    key=lambda item2: -item2[0],
                )[:PANEL_TOP_K]
                kept.update(pair for _value, pair in mine)
            max_adj = max((adjacency[p] for p in kept), default=0.0) or 1.0
            edges = []
            for pair in sorted(kept):
                value = adjacency[pair]
                union_weights[pair] = max(union_weights.get(pair, 0.0), value / max_adj)
                edges.append((pair[0], pair[1], value))
            for og in nodes:
                rep = info[og]["rep"]
                info[og]["conn"] = conn.get(og, 0.0) / max_conn if og in conn else 0.0
            per_ds.append((ds, module, info, edges))
        coords = spring_layout(nodes, union_weights)
        for ds, module, info, edges in per_ds:
            in_mod = sorted(
                (og for og in nodes if info[og]["status"] == "in_module"),
                key=lambda og: -abs(info[og]["rep"][2]),
            )
            top = set(in_mod[:3])
            for og in nodes:
                rep = info[og]["rep"]
                labels = cand_og_labels.get(og, set())
                x, y = coords.get(og, (0.5, 0.5))
                node_rows.append(
                    {
                        "panel": panel,
                        "dataset": ds["dataset"],
                        "orthogroup": og,
                        "label": "; ".join(sorted(labels)) if labels else og,
                        "x": f"{x:.4f}",
                        "y": f"{y:.4f}",
                        "status": info[og]["status"],
                        "gene_id": rep[0] if rep else "",
                        "module": rep[1] if rep else "",
                        "kME": f"{rep[2]:.3f}" if rep else "",
                        "connectivity": f"{info[og]['conn']:.3f}",
                        "is_candidate": "yes" if og in cand_ogs else "no",
                        "is_focal": "yes" if labels and is_focal(labels, focal) else "no",
                        "labelled": "yes" if (og in cand_ogs or og in top) else "no",
                    }
                )
            for og_x, og_y, value in edges:
                edge_rows.append(
                    {
                        "panel": panel,
                        "dataset": ds["dataset"],
                        "orthogroup_a": og_x,
                        "orthogroup_b": og_y,
                        "gene_a": info[og_x]["rep"][0],
                        "gene_b": info[og_y]["rep"][0],
                        "adjacency": f"{value:.4g}",
                    }
                )
        panels.append(
            {
                "panel": panel,
                "dataset_a": row["dataset_a"],
                "module_a": row["module_a"],
                "dataset_b": row["dataset_b"],
                "module_b": row["module_b"],
                "shared": row["shared"],
                "jaccard": row["jaccard"],
                "fdr": row["fdr"],
                "n_nodes": str(len(nodes)),
                "edge_rule": EDGE_RULE,
                "multicopy_rule": MULTICOPY_RULE,
            }
        )
    return panels, node_rows, edge_rows


# ----------------------------------------------------------------------------
# Step 6: preservation plan
# ----------------------------------------------------------------------------


def _og_sum(values: list[list[float]]) -> list[float]:
    if not values:
        return []
    out = []
    for column in zip(*values):
        total = sum(max(0.0, 2.0 ** value - 1.0) for value in column)
        out.append(math.log2(total + 1.0))
    return out


def _write_matrix(path: Path, rows: list[tuple[str, list[float]]]) -> None:
    width = len(rows[0][1]) if rows else 0
    fields = ["orthogroup_id", *[f"s{i + 1}" for i in range(width)]]
    out = []
    for og, values in rows:
        record = {"orthogroup_id": og}
        for i, value in enumerate(values):
            record[f"s{i + 1}"] = f"{value:.6g}"
        out.append(record)
    write_tsv(path, out, fields)


def preservation_plan(datasets: list[dict], copies: dict, out_dir: Path) -> list[dict]:
    pres_dir = out_dir / "preservation"
    pres_dir.mkdir(parents=True, exist_ok=True)
    matrices: dict[str, dict[str, list[float]]] = {}
    for ds in datasets:
        directory = ds.get("_dir")
        matrices[ds["dataset"]] = _log_matrix(directory / "matrix.tsv") if directory else {}
    plan: list[dict] = []
    index = 0
    for ds_ref in datasets:
        for ds_test in datasets:
            if ds_ref is ds_test:
                continue
            m_ref, m_test = matrices[ds_ref["dataset"]], matrices[ds_test["dataset"]]
            universe = sorted(set(ds_ref["_og_genes"]) & set(ds_test["_og_genes"]))
            n_ref = len(next(iter(m_ref.values()), []))
            n_test = len(next(iter(m_test.values()), []))
            for mode in ("single_copy", "og_sum"):
                index += 1
                ref_rows: list[tuple[str, list[float]]] = []
                test_rows: list[tuple[str, list[float]]] = []
                colors: list[dict] = []
                for og in universe:
                    g_ref = [g for g in ds_ref["_og_genes"][og] if g[0] in m_ref]
                    g_test = [g for g in ds_test["_og_genes"][og] if g[0] in m_test]
                    if not g_ref or not g_test:
                        continue
                    if mode == "single_copy":
                        if (
                            len(copies.get(og, {}).get(ds_ref["species_id"], ())) != 1
                            or len(copies.get(og, {}).get(ds_test["species_id"], ())) != 1
                            or len(g_ref) != 1
                            or len(g_test) != 1
                        ):
                            continue
                        ref_values = m_ref[g_ref[0][0]]
                        test_values = m_test[g_test[0][0]]
                    else:
                        ref_values = _og_sum([m_ref[g[0]] for g in g_ref])
                        test_values = _og_sum([m_test[g[0]] for g in g_test])
                    best = max(g_ref, key=lambda g: abs(g[2]))
                    ref_rows.append((og, ref_values))
                    test_rows.append((og, test_values))
                    colors.append({"orthogroup_id": og, "module": best[1] or "grey"})
                stem = f"{index:03d}_{mode}"
                skip = ""
                if len(ref_rows) < MIN_PRES_FEATURES:
                    skip = f"only {len(ref_rows)} shared {mode} features (needs {MIN_PRES_FEATURES})"
                if not skip:
                    _write_matrix(pres_dir / f"{stem}_ref.tsv", ref_rows)
                    _write_matrix(pres_dir / f"{stem}_test.tsv", test_rows)
                    write_tsv(pres_dir / f"{stem}_colors.tsv", colors, ("orthogroup_id", "module"))
                plan.append(
                    {
                        "ref_dataset": ds_ref["study_id"],
                        "ref_species": ds_ref["species_id"],
                        "test_dataset": ds_test["study_id"],
                        "test_species": ds_test["species_id"],
                        "og_mode": mode,
                        "ref_matrix": f"{stem}_ref.tsv",
                        "test_matrix": f"{stem}_test.tsv",
                        "ref_colors": f"{stem}_colors.tsv",
                        "n_shared_features": str(len(ref_rows)),
                        "n_ref_samples": str(n_ref),
                        "n_test_samples": str(n_test),
                        "skip_reason": skip,
                    }
                )
    write_tsv(pres_dir / "preservation_plan.tsv", plan, PRES_PLAN_FIELDS)
    return plan


# ----------------------------------------------------------------------------
# prepare command
# ----------------------------------------------------------------------------


def prepare(args: argparse.Namespace) -> dict:
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    modules = read_tsv(args.modules)
    groups = read_tsv(args.groups)
    power_rows = read_tsv(args.power)
    samples = read_tsv(args.samples) if args.samples else []
    targets = read_tsv(args.targets) if args.targets else []
    families = read_tsv(args.families) if args.families else []
    focal = [item.strip() for item in (args.focal or "").split(",") if item.strip()]
    maps = gene_maps([p for p in args.gff if p])
    members, singletons, source = load_orthogroups(args.orthogroups, families)
    gene_ogs, copies, single_keys = orthogroup_index(members, singletons, maps)
    cand_species, cand_og_labels = candidate_index(targets)
    for row in families:
        og = (row.get("Orthogroup") or "").strip()
        gene = (row.get("reference_gene") or "").strip()
        if og and gene and og in cand_og_labels:
            cand_og_labels[og].add(gene)
    dirs = matrix_dirs(args.matrices)
    datasets, gene_rows, og_rows = build_datasets(
        modules, groups, power_rows, samples, dirs, gene_ogs, copies, single_keys, cand_species, cand_og_labels
    )
    # Candidate orthogroups also come from the mapped candidate genes.
    for row in gene_rows:
        if row["is_candidate"] == "yes" and row["orthogroup"]:
            cand_og_labels.setdefault(row["orthogroup"], set()).add(row["candidate_gene"] or row["gene_id"])
    pair_rows, overlap_rows, corr_rows = compare_pairs(datasets, copies, cand_og_labels)
    cand_rows = candidate_rows(datasets, overlap_rows, copies, cand_og_labels, focal)
    panels, node_rows, edge_rows = build_panels(
        datasets, overlap_rows, copies, cand_og_labels, focal, args.max_panels
    )
    plan = preservation_plan(datasets, copies, out_dir)
    write_tsv(out_dir / OUTPUTS["genes"], gene_rows, GENE_FIELDS)
    write_tsv(out_dir / OUTPUTS["datasets"], datasets, DATASET_FIELDS)
    write_tsv(out_dir / OUTPUTS["orthogroups"], og_rows, OG_FIELDS)
    write_tsv(out_dir / OUTPUTS["pairs"], pair_rows, PAIR_FIELDS)
    write_tsv(out_dir / OUTPUTS["overlap"], overlap_rows, OVERLAP_FIELDS)
    write_tsv(out_dir / OUTPUTS["correspondence"], corr_rows, CORR_FIELDS)
    write_tsv(out_dir / OUTPUTS["candidates"], cand_rows, CAND_FIELDS)
    write_tsv(out_dir / OUTPUTS["panels"], panels, PANEL_FIELDS)
    write_tsv(out_dir / OUTPUTS["panel_nodes"], node_rows, PANEL_NODE_FIELDS)
    write_tsv(out_dir / OUTPUTS["panel_edges"], edge_rows, PANEL_EDGE_FIELDS)
    (out_dir / "wgcna_compare_source.txt").write_text((source or "none") + "\n")
    print(
        f"[wgcna-compare] {len(datasets)} datasets, {len(pair_rows)} pairs, "
        f"{sum(1 for r in overlap_rows if r['significant'] == 'yes')} significant module overlaps, "
        f"{len(panels)} panels, {sum(1 for r in plan if not r['skip_reason'])} preservation runs; "
        f"orthogroups from {source or 'none'}",
        flush=True,
    )
    return {"datasets": datasets, "plan": plan}


# ----------------------------------------------------------------------------
# render command
# ----------------------------------------------------------------------------

_STYLE = """
<style>
  .cmp-heat { border-collapse: collapse; font-size: 0.78rem; }
  .cmp-heat th, .cmp-heat td { padding: 0.25rem 0.4rem; text-align: center; border: 1px solid #fffdf8; font-variant-numeric: tabular-nums; }
  .cmp-heat th.rowh { text-align: left; white-space: nowrap; }
  .cmp-heat td.empty { background: #f4ecdc; color: #7e776c; }
  .cmp-heat td.sig { font-weight: 700; outline: 2px solid #1c1915; outline-offset: -2px; }
  .cmp-note { color: var(--muted); font-size: 0.84rem; }
  .cmp-panels { display: grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 0.75rem; }
  .cmp-panels figure { margin: 0; background: #fffdf8; border: 1px solid var(--line); border-radius: 10px; padding: 0.5rem; }
  .cmp-panels figcaption { font-size: 0.85rem; font-weight: 600; margin-bottom: 0.3rem; }
  .cmp-panels svg { width: 100%; height: auto; display: block; }
  .cmp-panels svg text { font-family: "Avenir Next", "Segoe UI", sans-serif; font-size: 10px; }
  .cmp-legend { display: flex; flex-wrap: wrap; gap: 0.4rem 1rem; font-size: 0.8rem; color: var(--muted); margin: 0.4rem 0; }
  .cmp-legend svg { vertical-align: middle; }
  .cmp-tag { display: inline-block; padding: 0.05rem 0.45rem; border-radius: 999px; font-size: 0.75rem; background: #f4ecdc; }
  .cmp-tag.focal { background: #fbe3d3; color: #8a3e2b; font-weight: 600; }
  .cmp-tag.yes { background: #dcece4; color: #1b4332; }
  td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; }
</style>
"""

IN_MODULE_FILL = "#0072B2"
OTHER_MODULE_FILL = "#c9c4bb"
FOCAL_RING = "#D55E00"
CANDIDATE_RING = "#E69F00"


def _ds_label(name: str, cite: dict[str, str]) -> str:
    study, species = split_dataset(name)
    label = cite.get(study) or study
    return f"{label} · {species}" if species else label


def _table(headers: list[str], rows: list[list[str]], num_cols: set[int] | None = None) -> str:
    num_cols = num_cols or set()
    head = "".join(f'<th class="num">{esc(h)}</th>' if i in num_cols else f"<th>{esc(h)}</th>" for i, h in enumerate(headers))
    body = []
    for row in rows:
        cells = "".join(
            f'<td class="num">{cell}</td>' if i in num_cols else f"<td>{cell}</td>" for i, cell in enumerate(row)
        )
        body.append(f"<tr>{cells}</tr>")
    if not body:
        body.append(f'<tr><td colspan="{len(headers)}">None.</td></tr>')
    return f'<div class="scroller"><table><thead><tr>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'


def overlap_heatmap(rows: list[dict], cite: dict[str, str]) -> str:
    if not rows:
        return ""
    name_a, name_b = rows[0]["dataset_a"], rows[0]["dataset_b"]
    size_a: dict[str, int] = {}
    size_b: dict[str, int] = {}
    cells: dict[tuple[str, str], dict] = {}
    for row in rows:
        size_a[row["module_a"]] = int(row["size_a"])
        size_b[row["module_b"]] = int(row["size_b"])
        cells[(row["module_a"], row["module_b"])] = row
    mods_a = sorted(size_a, key=lambda m: (-size_a[m], m))
    mods_b = sorted(size_b, key=lambda m: (-size_b[m], m))
    max_j = max((_float(r["jaccard"]) for r in rows), default=0.0) or 1.0
    head = "".join(f"<th>{esc(m)}<br><small>{size_b[m]}</small></th>" for m in mods_b)
    body = []
    for mod_a in mods_a:
        tds = []
        for mod_b in mods_b:
            row = cells.get((mod_a, mod_b))
            shared = int(row["shared"]) if row else 0
            if not row or shared == 0:
                tds.append('<td class="empty">·</td>')
                continue
            jac = _float(row["jaccard"])
            style = heat_style(heat_color(jac / max_j))
            sig = row["significant"] == "yes"
            title = f"{mod_a} vs {mod_b}: shared {shared}, Jaccard {row['jaccard']}, FDR {row['fdr']}"
            if row.get("shared_candidates"):
                title += f"; candidates: {row['shared_candidates']}"
            tds.append(
                f'<td class="{"sig" if sig else ""}" style="{style}" title="{esc(title)}">{shared}{"*" if sig else ""}</td>'
            )
        body.append(f'<tr><th class="rowh">{esc(mod_a)} <small>{size_a[mod_a]}</small></th>{"".join(tds)}</tr>')
    return (
        f"<h3>{esc(_ds_label(name_a, cite))} (rows) vs {esc(_ds_label(name_b, cite))} (columns)</h3>"
        f'<p class="cmp-note">Cell number = shared orthogroups; color = Jaccard similarity scaled to the largest value in this pair '
        f"(max {max_j:.3g}); bold outline and * = FDR &lt; {FDR_CUTOFF} with at least {MIN_SHARED} shared orthogroups. "
        f"Universe = {esc(rows[0]['universe'])} orthogroups expressed in both networks. Module sizes count unique orthogroups "
        "inside that universe.</p>"
        f'<div class="scroller"><table class="cmp-heat"><thead><tr><th></th>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'
    )


def panel_svg(nodes: list[dict], edges: list[dict], width: int = 460, height: int = 400) -> str:
    pos = {n["orthogroup"]: (float(n["x"]) * width, float(n["y"]) * height) for n in nodes}
    max_adj = max((_float(e["adjacency"]) for e in edges), default=0.0) or 1.0
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="Aligned orthogroup network">']
    for edge in edges:
        a, b = edge["orthogroup_a"], edge["orthogroup_b"]
        if a not in pos or b not in pos:
            continue
        t = _float(edge["adjacency"]) / max_adj
        parts.append(
            f'<line x1="{pos[a][0]:.1f}" y1="{pos[a][1]:.1f}" x2="{pos[b][0]:.1f}" y2="{pos[b][1]:.1f}" '
            f'stroke="#3d3a35" stroke-opacity="{0.15 + 0.7 * t:.2f}" stroke-width="{0.6 + 2.4 * t:.2f}">'
            f'<title>{esc(a)} – {esc(b)}: adjacency {esc(edge["adjacency"])}</title></line>'
        )
    for node in nodes:
        x, y = pos[node["orthogroup"]]
        status = node["status"]
        ring = FOCAL_RING if node["is_focal"] == "yes" else (CANDIDATE_RING if node["is_candidate"] == "yes" else "")
        title = (
            f"{node['label']} ({node['orthogroup']}): {status.replace('_', ' ')}"
            + (f"; {node['gene_id']} module {node['module']} kME {node['kME']}" if node["gene_id"] else "")
        )
        if status in ("in_module", "other_module"):
            radius = 4.5 + 7.0 * _float(node["connectivity"])
            fill = IN_MODULE_FILL if status == "in_module" else OTHER_MODULE_FILL
            stroke = ring or "#ffffff"
            sw = 3 if ring else 1
            parts.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}">'
                f"<title>{esc(title)}</title></circle>"
            )
        else:
            parts.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="#ffffff" stroke="{ring or "#7e776c"}" '
                f'stroke-width="{2.5 if ring else 1.2}" stroke-dasharray="2 2"><title>{esc(title)}</title></circle>'
            )
        if node["labelled"] == "yes":
            weight = "700" if node["is_focal"] == "yes" else "500"
            parts.append(
                f'<text x="{x + 8:.1f}" y="{y + 3:.1f}" font-weight="{weight}" fill="#1c1915" '
                f'paint-order="stroke" stroke="#fffdf8" stroke-width="3">{esc(node["label"][:28])}</text>'
            )
    parts.append("</svg>")
    return "".join(parts)


def _legend() -> str:
    def dot(fill: str, stroke: str = "#ffffff", dash: str = "", sw: float = 1) -> str:
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        return (
            f'<svg width="16" height="16"><circle cx="8" cy="8" r="5.5" fill="{fill}" stroke="{stroke}" '
            f'stroke-width="{sw}"{extra}/></svg>'
        )

    return (
        '<div class="cmp-legend">'
        f"<span>{dot(IN_MODULE_FILL)} in this module</span>"
        f"<span>{dot(OTHER_MODULE_FILL)} expressed, assigned to another module</span>"
        f'<span>{dot("#ffffff", "#7e776c", "2 2", 1.2)} missing: excluded from the expression analysis or no gene in this genome</span>'
        f'<span>{dot("#cccccc", FOCAL_RING, "", 3)} focal gene</span>'
        f'<span>{dot("#cccccc", CANDIDATE_RING, "", 3)} candidate gene</span>'
        "<span>Node size = connectivity among the panel nodes in that dataset; edge width = adjacency.</span>"
        "</div>"
    )


def _z_style(value: str) -> str:
    z = _float(value, float("nan"))
    if math.isnan(z):
        return ""
    return heat_style(heat_color(max(0.0, min(z, 20.0)) / 20.0))


def render(directory: Path, traits: list[dict], plan: list[dict]) -> str:
    def load(key: str) -> list[dict]:
        return read_tsv(directory / OUTPUTS[key])

    cite = {(r.get("study_id") or ""): (r.get("citation") or "") for r in plan if r.get("citation")}
    datasets = load("datasets")
    pairs = load("pairs")
    overlap = load("overlap")
    corr = load("correspondence")
    cands = load("candidates")
    panels = load("panels")
    nodes = load("panel_nodes")
    edges = load("panel_edges")
    pres = load("preservation")
    source_path = directory / "wgcna_compare_source.txt"
    source = source_path.read_text().strip() if source_path.is_file() else ""

    cards = (
        '<section class="stats">'
        f'<article class="stat"><b>{len(datasets)}</b><span>Study–species networks</span></article>'
        f'<article class="stat"><b>{sum(1 for p in pairs if p["relation"] == "cross-species")}</b><span>Cross-species pairs</span></article>'
        f'<article class="stat"><b>{sum(1 for r in overlap if r["significant"] == "yes")}</b><span>Significant module overlaps</span></article>'
        f'<article class="stat"><b>{len(panels)}</b><span>Aligned network panels</span></article>'
        "</section>"
    )
    intro = (
        '<section class="panel"><h2>How to read this page</h2>'
        '<p class="note">Each study–species WGCNA network is a separate dataset; a difference between datasets can come '
        "from species, tissue, design, or sequencing, so it is not automatically a species difference. Genes are compared "
        f"through orthogroups ({esc(source or 'no orthogroup table was found')}). Three kinds of evidence are kept apart: "
        "<b>shared membership</b> (module overlap), <b>preserved connectivity</b> (modulePreservation Z-scores), and "
        "<b>similar experimental response</b> (eigengene–class correlations from each study). WGCNA color names are "
        "arbitrary IDs; correspondences are called from orthogroup overlap, never from matching colors.</p></section>"
    )
    if not datasets:
        body = _STYLE + cards + intro + (
            '<section class="panel"><p class="note">No WGCNA network was run, so there is nothing to compare yet. '
            "A study–species group needs at least the WGCNA sample minimum.</p></section>"
        )
        return _page(body)

    # 1. Datasets and QC
    ds_rows = []
    for d in datasets:
        ds_rows.append(
            [
                esc(_ds_label(d["dataset"], cite)),
                esc(d["n_samples"]),
                esc(d["conditions"] or "—"),
                esc(d["timepoints"] or "—"),
                esc(d["n_genes"]),
                esc(d["power"]),
                esc(d["scale_free_r2"]),
                esc(d["ogs_in_network"]),
            ]
        )
    qc_rows = []
    for d in datasets:
        qc_rows.append(
            [
                esc(_ds_label(d["dataset"], cite)),
                esc(d["genes_in_orthogroups"]),
                esc(d["genes_unassigned_singleton"]),
                esc(d["genes_not_in_orthogroups"]),
                esc(d["transcript_like_ids"]),
                esc(d["duplicate_records"]),
                esc(d["genes_multi_og"]),
            ]
        )
    filtering = esc(datasets[0]["filtering"]) if datasets else ""
    step1 = (
        '<section class="panel"><h2>Supplementary: networks compared and identifier checks</h2>'
        f'<p class="note">Filtering for every network: {filtering}. Minimum samples per network: {esc(datasets[0]["min_samples"])}.</p>'
        + _table(
            ["Network", "Samples", "Conditions (control_class)", "Time points", "Genes kept", "Power β", "Scale-free R²", "Orthogroups"],
            ds_rows,
            {1, 4, 5, 6, 7},
        )
        + "<h3>Identifier checks</h3>"
        '<p class="note">A gene "not in orthogroup tables" has an ID that did not match any OrthoFinder member after '
        "mapping proteins to genes with the GFF3; transcript-like IDs among them point to transcript-versus-gene mismatches. "
        "Unassigned singletons are species-specific genes OrthoFinder left out of every orthogroup. "
        "Full table: wgcna_compare/wgcna_compare_genes.tsv.</p>"
        + _table(
            ["Network", "In orthogroups", "Unassigned singletons", "Not in orthogroup tables", "Transcript-like IDs", "Duplicate records", "In >1 orthogroup"],
            qc_rows,
            {1, 2, 3, 4, 5, 6},
        )
        + "</section>"
    )

    # 2. Comparable orthogroups
    pair_rows = []
    for p in pairs:
        pair_rows.append(
            [
                esc(_ds_label(p["dataset_a"], cite)),
                esc(_ds_label(p["dataset_b"], cite)),
                f'<span class="cmp-tag">{esc(p["relation"])}</span>',
                esc(p["shared_universe"]),
                esc(p["shared_single_copy"]),
                esc(p["shared_multicopy"]),
                f'{esc(p["paralog_split_a"])} / {esc(p["paralog_split_b"])}',
                f'{esc(p["excluded_in_a"])} / {esc(p["absent_in_a"])}',
                f'{esc(p["excluded_in_b"])} / {esc(p["absent_in_b"])}',
            ]
        )
    step2 = (
        '<section class="panel"><h2>Supplementary: comparable orthogroups</h2>'
        '<p class="note">The shared universe is every orthogroup with at least one expressed gene in both networks. '
        "Single-copy = exactly one gene in each species' genome. Paralogs split = multicopy orthogroups whose copies sit in "
        "different non-grey modules. Missing from a network is split into <i>excluded</i> (the species has a gene in the "
        "orthogroup but it was filtered out of the expression analysis) and <i>absent</i> (no gene of that species in the "
        "orthogroup — genomic absence or an annotation gap). Per-orthogroup status: wgcna_compare/wgcna_compare_orthogroups.tsv.</p>"
        + _table(
            ["Network A", "Network B", "Relation", "Shared universe", "Single-copy", "Multicopy",
             "Paralogs split (A / B)", "Missing in A: excluded / absent", "Missing in B: excluded / absent"],
            pair_rows,
            {3, 4, 5},
        )
        + "</section>"
    )

    # 3. Module overlap heatmaps + correspondence
    by_pair: dict[tuple[str, str], list[dict]] = {}
    for row in overlap:
        by_pair.setdefault((row["dataset_a"], row["dataset_b"]), []).append(row)
    heatmaps = "".join(overlap_heatmap(rows, cite) for rows in by_pair.values())
    corr_rows = []
    for row in corr:
        if row["call"] == "no_correspondence":
            continue
        corr_rows.append(
            [
                esc(_ds_label(row["dataset_a"], cite)),
                esc(row["module_a"]),
                esc(_ds_label(row["dataset_b"], cite)),
                f'<span class="cmp-tag yes">{esc(row["call"].replace("_", "-"))}</span>',
                esc(row["partners"]),
            ]
        )
    step3 = (
        '<section class="panel"><h2>Module overlap (main overview)</h2>'
        + (heatmaps or '<p class="note">At least two networks are needed for a module overlap.</p>')
        + "<h3>Correspondences, splits, and merges</h3>"
        '<p class="note">one-to-one: the module has one significant partner, which has no other partner; split: the module '
        "overlaps two or more modules in the other network; merge: its one partner also overlaps other modules of this network. "
        "Full tables: wgcna_compare_overlap.tsv and wgcna_compare_correspondence.tsv.</p>"
        + _table(["Network", "Module ID", "Other network", "Call", "Significant partners"], corr_rows)
        + "</section>"
    )

    # 4. Candidate families
    cand_by_og: dict[str, list[dict]] = {}
    for row in cands:
        cand_by_og.setdefault(row["orthogroup"], []).append(row)
    ds_names = [d["dataset"] for d in datasets]
    cand_rows = []
    for og, rows in cand_by_og.items():
        first = rows[0]
        by_ds = {dataset_id(r["study_id"], r["species_id"]): r for r in rows}
        cells = []
        for name in ds_names:
            r = by_ds.get(name)
            if not r:
                cells.append("—")
                continue
            if r["status"] == "in_network":
                text = f"{esc(r['copies_in_genome'])} cop{'y' if r['copies_in_genome'] == '1' else 'ies'}: {esc(r['genes'])}"
            else:
                text = f"<i>{esc(r['status'].replace('_', ' '))}</i> ({esc(r['copies_in_genome'])} in genome)"
            cells.append(text)
        flags = []
        if first["focal"] == "yes":
            flags.append('<span class="cmp-tag focal">focal</span>')
        if any(r["paralog_divergence"] == "yes" for r in rows):
            flags.append('<span class="cmp-tag">paralog divergence</span>')
        if first["corresponding_modules"]:
            flags.append('<span class="cmp-tag yes">in corresponding modules</span>')
        cand_rows.append(
            [f"{esc(first['candidate_genes'])}<br><small>{esc(og)}</small>", *cells, " ".join(flags) or "—",
             esc(first["corresponding_modules"] or "—")]
        )
    step4 = (
        '<section class="panel"><h2>Candidate gene families</h2>'
        '<p class="note">Each cell lists every expressed copy as gene, module ID, and (kME). Paralog divergence = copies of one '
        "orthogroup in different non-grey modules of the same network; the orthogroup is not forced into one module. "
        "“In corresponding modules” = the candidate's copies sit in modules with a significant orthogroup overlap. "
        "Focal genes are listed first. Full table: wgcna_compare_candidates.tsv.</p>"
        + _table(["Candidate (orthogroup)", *[_ds_label(n, cite) for n in ds_names], "Flags", "Corresponding module pairs"], cand_rows)
        + "</section>"
    )

    # 5. Aligned panels
    panel_html = []
    for p in panels:
        figs = []
        for name, module in ((p["dataset_a"], p["module_a"]), (p["dataset_b"], p["module_b"])):
            p_nodes = [n for n in nodes if n["panel"] == p["panel"] and n["dataset"] == name]
            p_edges = [e for e in edges if e["panel"] == p["panel"] and e["dataset"] == name]
            n_missing = sum(1 for n in p_nodes if n["status"] not in ("in_module", "other_module"))
            figs.append(
                f"<figure><figcaption>{esc(_ds_label(name, cite))} · module {esc(module)} "
                f'<small class="cmp-note">({len(p_nodes) - n_missing} present, {n_missing} missing)</small></figcaption>'
                f"{panel_svg(p_nodes, p_edges)}</figure>"
            )
        panel_html.append(
            f'<h3>{esc(p["panel"])}: {esc(_ds_label(p["dataset_a"], cite))} {esc(p["module_a"])} ↔ '
            f'{esc(_ds_label(p["dataset_b"], cite))} {esc(p["module_b"])}</h3>'
            f'<p class="cmp-note">{esc(p["shared"])} shared orthogroups, Jaccard {esc(p["jaccard"])}, FDR {esc(p["fdr"])}; '
            f'{esc(p["n_nodes"])} nodes (shared orthogroups, candidates in either module, and module members missing '
            f'from the other network; at most {MAX_PANEL_NODES}).</p>'
            f'<div class="cmp-panels">{"".join(figs)}</div>'
        )
    step5 = (
        '<section class="panel"><h2>Aligned network panels (candidate detail)</h2>'
        f'<p class="note">Both panels use the same orthogroup coordinates. Edge rule: {esc(EDGE_RULE)} '
        f"{esc(MULTICOPY_RULE)} Labels: focal and candidate genes plus the three highest-kME orthogroups in each module. "
        "Node/edge tables for Cytoscape: wgcna_compare_panel_nodes.tsv and wgcna_compare_panel_edges.tsv.</p>"
        + _legend()
        + ("".join(panel_html) or '<p class="note">No significant module overlap, so no panel was drawn.</p>')
        + "</section>"
    )

    # 6. Preservation
    step6 = _preservation_html(pres, cite)

    # 7. Evidence summary kept separate
    step7 = _evidence_html(corr, overlap, pres, traits, cite)

    body = _STYLE + cards + intro + step3 + step4 + step5 + step6 + step7 + step1 + step2
    return _page(body)


def _preservation_html(pres: list[dict], cite: dict[str, str]) -> str:
    if not pres:
        return (
            '<section class="panel"><h2>Module preservation</h2>'
            '<p class="note">modulePreservation has not been run (no shared feature set yet).</p></section>'
        )
    ran = [r for r in pres if r.get("module")]
    skipped = [r for r in pres if not r.get("module")]
    by_ref: dict[str, list[dict]] = {}
    for row in ran:
        by_ref.setdefault(dataset_id(row["ref_dataset"], row["ref_species"]), []).append(row)
    blocks = []
    for ref, rows in by_ref.items():
        columns: list[tuple[str, str]] = []
        meta: dict[tuple[str, str], dict] = {}
        for row in rows:
            col = (dataset_id(row["test_dataset"], row["test_species"]), row["og_mode"])
            if col not in meta:
                columns.append(col)
                meta[col] = row
        modules = sorted(
            {r["module"] for r in rows if r["module"] not in ("gold",)},
            key=lambda m: (m in UNASSIGNED_MODULES, m),
        )
        cell = {(dataset_id(r["test_dataset"], r["test_species"]), r["og_mode"], r["module"]): r for r in rows}
        head = "".join(
            f"<th>{esc(_ds_label(c[0], cite))}<br><small>{esc(c[1])}; {esc(meta[c]['n_shared_features'])} features; "
            f"{esc(meta[c]['n_ref_samples'])}/{esc(meta[c]['n_test_samples'])} samples</small></th>"
            for c in columns
        )
        body = []
        for module in modules:
            tds = []
            size = ""
            for col in columns:
                r = cell.get((col[0], col[1], module))
                if not r or not r["z_summary"]:
                    tds.append('<td class="empty">·</td>')
                    continue
                size = size or r["module_size"]
                tds.append(
                    f'<td style="{_z_style(r["z_summary"])}" title="Zdensity {esc(r["z_density"])}, Zconnectivity '
                    f'{esc(r["z_connectivity"])}, medianRank {esc(r["median_rank"])}">{_float(r["z_summary"]):.1f}</td>'
                )
            body.append(f'<tr><th class="rowh">{esc(module)} <small>{esc(size)}</small></th>{"".join(tds)}</tr>')
        blocks.append(
            f"<h3>Reference: {esc(_ds_label(ref, cite))}</h3>"
            f'<div class="scroller"><table class="cmp-heat"><thead><tr><th>Module ID (size)</th>{head}</tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>'
        )
    # Sensitivity: single_copy vs og_sum
    pairs: dict[tuple[str, str, str], dict[str, dict]] = {}
    for row in ran:
        if row["module"] in ("gold",) or row["module"] in UNASSIGNED_MODULES or not row["z_summary"]:
            continue
        key = (dataset_id(row["ref_dataset"], row["ref_species"]), dataset_id(row["test_dataset"], row["test_species"]), row["module"])
        pairs.setdefault(key, {})[row["og_mode"]] = row
    sens_rows = []
    for (ref, test, module), modes in sorted(pairs.items()):
        if "single_copy" not in modes or "og_sum" not in modes:
            continue
        z1 = _float(modes["single_copy"]["z_summary"])
        z2 = _float(modes["og_sum"]["z_summary"])
        agree = (z1 > 2) == (z2 > 2) and (z1 > 10) == (z2 > 10)
        sens_rows.append(
            [esc(_ds_label(ref, cite)), esc(module), esc(_ds_label(test, cite)), f"{z1:.1f}", f"{z2:.1f}",
             '<span class="cmp-tag yes">same tier</span>' if agree else '<span class="cmp-tag focal">differs</span>']
        )
    skip_rows = [
        [esc(_ds_label(dataset_id(r["ref_dataset"], r["ref_species"]), cite)),
         esc(_ds_label(dataset_id(r["test_dataset"], r["test_species"]), cite)), esc(r["og_mode"]), esc(r["note"])]
        for r in skipped
    ]
    return (
        '<section class="panel"><h2>Module preservation (quantitative support)</h2>'
        f'<p class="note">WGCNA modulePreservation with the reference network\'s modules tested in the other network. '
        f"Feature sets: {esc(PRES_RULE)} Zsummary &gt; 10 = strong preservation, 2–10 = weak to moderate, &lt; 2 = no "
        "evidence. Color scales Zsummary 0–20 (viridis). Each column header gives the mapped-feature count and the "
        "reference/test sample counts, because Zsummary grows with module size and sample size. "
        "Full table: wgcna_compare_preservation.tsv.</p>"
        + "".join(blocks)
        + "<h3>Sensitivity to orthogroup handling</h3>"
        '<p class="note">The same module tested with single-copy features and with summed orthogroup features. “Differs” '
        "means the preservation tier changes, so that conclusion depends on how paralogs are handled.</p>"
        + _table(["Reference", "Module ID", "Test", "Zsummary single-copy", "Zsummary og_sum", "Agreement"], sens_rows, {3, 4})
        + (
            "<h3>Comparisons not run</h3>" + _table(["Reference", "Test", "Feature set", "Reason"], skip_rows)
            if skip_rows
            else ""
        )
        + "</section>"
    )


def _evidence_html(corr: list[dict], overlap: list[dict], pres: list[dict], traits: list[dict], cite: dict[str, str]) -> str:
    ov = {(r["dataset_a"], r["module_a"], r["dataset_b"], r["module_b"]): r for r in overlap}
    z = {}
    for r in pres:
        if r.get("module") and r.get("z_summary"):
            z[(dataset_id(r["ref_dataset"], r["ref_species"]), r["module"], dataset_id(r["test_dataset"], r["test_species"]), r["og_mode"])] = r["z_summary"]
    trait_by: dict[tuple[str, str], dict[str, tuple[str, str]]] = {}
    for t in traits:
        if not (t.get("correlation") or "").strip():
            continue
        key = (dataset_id(t.get("study_id") or "", t.get("species_id") or ""), t.get("module") or "")
        trait_by.setdefault(key, {})[t.get("control_class") or ""] = (t.get("correlation") or "", t.get("pvalue") or "")
    rows = []
    for c in corr:
        if c["call"] == "no_correspondence" or not c["best_partner"]:
            continue
        a, ma, b, mb = c["dataset_a"], c["module_a"], c["dataset_b"], c["best_partner"]
        o = ov.get((a, ma, b, mb)) or ov.get((b, mb, a, ma))
        membership = f"n={o['shared']}, J={o['jaccard']}, FDR={o['fdr']}" if o else "—"
        conn = []
        for mode in ("single_copy", "og_sum"):
            value = z.get((a, ma, b, mode))
            if value:
                conn.append(f"{mode}: Z={_float(value):.1f}")
        resp = []
        ta, tb = trait_by.get((a, ma), {}), trait_by.get((b, mb), {})
        for cls in sorted(set(ta) & set(tb)):
            ra, rb = _float(ta[cls][0]), _float(tb[cls][0])
            direction = "same sign" if ra * rb > 0 else "opposite sign"
            resp.append(f"{cls}: r={ra:.2f} / {rb:.2f} ({direction})")
        rows.append(
            [
                f"{esc(_ds_label(a, cite))} {esc(ma)}",
                f"{esc(_ds_label(b, cite))} {esc(mb)}",
                esc(c["call"].replace("_", "-")),
                esc(membership),
                esc("; ".join(conn) or "not tested"),
                esc("; ".join(resp) or "no shared filled control_class"),
            ]
        )
    return (
        '<section class="panel"><h2>Evidence by correspondence</h2>'
        '<p class="note">Each column is a different claim and is reported on its own: shared membership does not imply '
        "preserved connectivity, and neither implies the same experimental response. Response compares eigengene–class "
        "correlations computed inside each study for classes filled in both.</p>"
        + _table(
            ["Module", "Best partner", "Call", "Shared membership", "Preserved connectivity (module in partner network)", "Experimental response"],
            rows,
        )
        + "</section>"
    )


def _page(body: str) -> str:
    return page(
        "WGCNA compare",
        "Cross-species WGCNA comparison",
        "Modules from separate study–species networks compared through OrthoFinder orthogroups: overlap, aligned "
        "networks, and module preservation.",
        "wgcna_compare",
        body,
        "Supplementary tables are in 14_expression/wgcna_compare/. Module color names are arbitrary IDs in each network.",
    )


def write_report(out_dir: Path, html: str, report_dir: str) -> None:
    dest = out_dir / "wgcna_compare.html"
    dest.write_text(html)
    if report_dir:
        report = Path(report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / "wgcna_compare.html").write_text(html)
        refresh_report_nav(report)
    print(f"[wgcna-compare] {dest}")


def main() -> None:
    args = parse_args()
    if args.command == "prepare":
        prepare(args)
        return
    directory = Path(args.dir)
    traits = read_tsv(args.traits) if args.traits else []
    plan = read_tsv(args.plan) if args.plan else []
    write_report(directory, render(directory, traits, plan), args.report_dir)


if __name__ == "__main__":
    main()
