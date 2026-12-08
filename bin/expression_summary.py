#!/usr/bin/env python3
"""One row per characterized gene, joining the study plan with the analyses that ran."""

from __future__ import annotations

import argparse
from collections import defaultdict

from expression_common import locus_key, read_tsv, write_tsv


SUMMARY_FIELDS = (
    "Orthogroup",
    "gene",
    "species_id",
    "locus_id",
    "protein_id",
    "n_ready_studies",
    "de_contrast",
    "de_log2_fold_change",
    "de_padj",
    "de_method",
    "network_module",
    "network_degree",
    "promoter_motifs",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--de", default=None)
    parser.add_argument("--modules", default=None)
    parser.add_argument("--promoters", default=None)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def ready_counts(plan: list[dict]) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    for row in plan:
        if (row.get("status") or "") != "ready":
            continue
        for species_id in (row.get("species_ids") or "").split(";"):
            if species_id.strip():
                counts[species_id.strip()] += 1
    return counts


def best_de(rows: list[dict]) -> dict:
    def padj(row: dict) -> float:
        try:
            return float(row.get("padj") or 1)
        except ValueError:
            return 1.0

    return min(rows, key=padj) if rows else {}


def summarize(
    targets: list[dict],
    plan: list[dict],
    de_rows: list[dict],
    modules: list[dict],
    promoters: list[dict],
) -> list[dict]:
    studies = ready_counts(plan)
    de_by_locus: dict[str, list[dict]] = defaultdict(list)
    for row in de_rows:
        key = locus_key(row.get("locus_id") or row.get("gene_id") or "")
        if key:
            de_by_locus[key].append(row)
    module_by_locus = {}
    for row in modules:
        if (row.get("is_target") or "") != "yes":
            continue
        key = locus_key(row.get("locus_id") or row.get("gene_id") or "")
        if key and key not in module_by_locus:
            module_by_locus[key] = row
    motifs: dict[str, list[str]] = defaultdict(list)
    for row in promoters:
        key = locus_key(row.get("locus_id") or "")
        motif = row.get("motif") or ""
        count = row.get("count") or ""
        if key and motif:
            label = f"{motif}:{count}"
            if label not in motifs[key]:
                motifs[key].append(label)
    summary = []
    for target in targets:
        key = locus_key(target.get("locus_id") or "")
        de = best_de(de_by_locus.get(key, []))
        module = module_by_locus.get(key, {})
        summary.append(
            {
                "Orthogroup": target.get("Orthogroup") or "",
                "gene": target.get("gene") or "",
                "species_id": target.get("species_id") or "",
                "locus_id": target.get("locus_id") or "",
                "protein_id": target.get("protein_id") or "",
                "n_ready_studies": studies.get(target.get("species_id") or "", 0),
                "de_contrast": de.get("contrast") or "",
                "de_log2_fold_change": de.get("log2_fold_change") or "",
                "de_padj": de.get("padj") or "",
                "de_method": de.get("method") or "",
                "network_module": module.get("module") or "",
                "network_degree": module.get("degree") or "",
                "promoter_motifs": ";".join(motifs.get(key, [])),
            }
        )
    return summary


def main() -> None:
    args = parse_args()
    rows = summarize(
        read_tsv(args.targets),
        read_tsv(args.plan),
        read_tsv(args.de),
        read_tsv(args.modules),
        read_tsv(args.promoters),
    )
    write_tsv(args.out, rows, SUMMARY_FIELDS)
    print(f"[expression_summary] {len(rows)} genes -> {args.out}")


if __name__ == "__main__":
    main()
