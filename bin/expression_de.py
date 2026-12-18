#!/usr/bin/env python3
"""Contrast plan and result tables for DESeq2 differential expression.

`plan` picks the contrasts inside each study and species. The reference is a
sample marked reference=yes, otherwise a condition named intact, ungrafted,
control, or self, otherwise the largest group. Named graft contrasts are used
when those classes were curated. expression_deseq2.R fits one DESeq2 model
(~ condition) per study and species on every gene, and `collect` maps those
Wald-test results to the characterized loci. padj is DESeq2's
Benjamini-Hochberg value over all genes that passed independent filtering.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict

from expression_common import locus_key, read_tsv, write_tsv


DE_FIELDS = (
    "gene_id",
    "locus_id",
    "study_id",
    "species_id",
    "contrast",
    "reference",
    "condition",
    "log2_fold_change",
    "pvalue",
    "padj",
    "base_mean",
    "n_reference",
    "n_condition",
    "method",
    "lfc_se",
    "stat",
)
PLAN_FIELDS = (
    "study_id",
    "species_id",
    "contrast",
    "reference",
    "condition",
    "reference_samples",
    "condition_samples",
    "model_samples",
    "model_conditions",
)
RAW_FIELDS = (
    "gene_id",
    "study_id",
    "species_id",
    "contrast",
    "reference",
    "condition",
    "base_mean",
    "log2_fold_change",
    "lfc_se",
    "stat",
    "pvalue",
    "padj",
    "n_reference",
    "n_condition",
)
METHOD = "DESeq2 Wald test (~ condition)"
REFERENCE_NAMES = {"intact", "ungrafted", "control", "self", "unwounded"}
# These pairs are not pooled. A contrast is estimated only when both groups are present.
STANDARD_CONTRASTS = (
    ("graft_vs_intact", "intact", "homograft"),
    ("graft_vs_wound", "wound", "homograft"),
    ("heterograft_vs_homograft", "homograft", "compatible_heterograft"),
    ("incompatible_vs_compatible", "compatible_heterograft", "incompatible_heterograft"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    plan = sub.add_parser("plan", help="Write the DESeq2 contrast plan")
    plan.add_argument("--counts", required=True, help="Genes in rows, samples in columns")
    plan.add_argument("--samples", required=True)
    plan.add_argument("--out", required=True)
    collect = sub.add_parser("collect", help="Map DESeq2 results to characterized loci")
    collect.add_argument("--raw", required=True, help="Table written by expression_deseq2.R")
    collect.add_argument("--targets", default=None)
    collect.add_argument("--out", required=True, help="Rows for characterized loci")
    collect.add_argument("--out-all", required=True, help="Rows for every tested gene")
    return parser.parse_args()


def load_counts(path: str) -> tuple[list[str], list[str], list[list[float]]]:
    rows = read_tsv(path)
    if not rows:
        return [], [], []
    samples = [key for key in rows[0] if key and key not in {"gene_id", "gene", "locus_id"}]
    genes = []
    matrix = []
    for row in rows:
        gene = (row.get("gene_id") or row.get("gene") or row.get("locus_id") or "").strip()
        if not gene:
            continue
        genes.append(gene)
        matrix.append([_number(row.get(sample)) for sample in samples])
    return genes, samples, matrix


def _number(value: str | None) -> float:
    try:
        number = float(value or "")
    except ValueError:
        return 0.0
    if number < 0 or math.isnan(number):
        return 0.0
    return number


def geometric_mean(values: list[float]) -> float:
    if not values or any(value <= 0 for value in values):
        return 0.0
    return math.exp(sum(math.log(value) for value in values) / len(values))


def size_factors(matrix: list[list[float]]) -> list[float]:
    if not matrix or not matrix[0]:
        return []
    n_samples = len(matrix[0])
    ratios: list[list[float]] = [[] for _ in range(n_samples)]
    for row in matrix:
        center = geometric_mean(row)
        if center <= 0:
            continue
        for index, value in enumerate(row):
            ratios[index].append(value / center)
    factors = []
    for values in ratios:
        if not values:
            factors.append(1.0)
            continue
        ordered = sorted(values)
        mid = len(ordered) // 2
        if len(ordered) % 2:
            factors.append(ordered[mid] or 1.0)
        else:
            factors.append(((ordered[mid - 1] + ordered[mid]) / 2) or 1.0)
    return factors


def reference_condition(samples: list[dict]) -> str:
    marked = [row.get("condition") or "" for row in samples if (row.get("reference") or "").strip().lower() in {"yes", "1", "true"}]
    marked = [name for name in marked if name]
    if marked:
        return marked[0]
    names = [row.get("condition") or "" for row in samples]
    for preferred in REFERENCE_NAMES:
        if preferred in {name.lower() for name in names}:
            return next(name for name in names if name.lower() == preferred)
    counts: dict[str, int] = defaultdict(int)
    for name in names:
        if name:
            counts[name] += 1
    if not counts:
        return ""
    return sorted(counts, key=lambda name: (-counts[name], name))[0]


def target_loci(targets: list[dict]) -> dict[str, str]:
    """Count-matrix gene id forms that belong to a characterized locus."""
    found = {}
    for target in targets:
        locus = (target.get("locus_id") or "").strip()
        for value in (locus, target.get("protein_id") or "", target.get("sequence_id") or ""):
            key = locus_key(value)
            if key:
                found[key] = locus or value
    return found


def contrast_pairs(members: list[dict]) -> list[tuple[str, str, str]]:
    """Named graft contrasts when those classes were curated, otherwise one reference."""
    names = {row.get("condition") or "" for row in members}
    chosen = [
        (label, reference, condition)
        for label, reference, condition in STANDARD_CONTRASTS
        if reference in names and condition in names
    ]
    if chosen:
        return chosen
    reference = reference_condition(members)
    pairs = []
    for name in names:
        if name and name != reference:
            pairs.append((f"{name}_vs_{reference}", reference, name))
    return pairs


def contrast_plan(samples: list[str], sheet: list[dict]) -> list[dict]:
    """One row per contrast with at least two samples on each side."""
    present = set(samples)
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in sheet:
        name = row.get("sample") or ""
        if name in present and (row.get("condition") or "").strip():
            groups[(row.get("study_id") or "", row.get("species_id") or "")].append(row)
    plan = []
    for (study_id, species_id), members in sorted(groups.items()):
        rows = []
        for contrast, reference, condition in sorted(contrast_pairs(members)):
            ref = [m["sample"] for m in members if (m.get("condition") or "") == reference]
            cond = [m["sample"] for m in members if (m.get("condition") or "") == condition]
            if len(ref) < 2 or len(cond) < 2:
                continue
            rows.append((contrast, reference, condition, ref, cond))
        if not rows:
            continue
        model = [m["sample"] for m in members]
        conditions = [m.get("condition") or "" for m in members]
        for contrast, reference, condition, ref, cond in rows:
            plan.append(
                {
                    "study_id": study_id,
                    "species_id": species_id,
                    "contrast": contrast,
                    "reference": reference,
                    "condition": condition,
                    "reference_samples": ";".join(ref),
                    "condition_samples": ";".join(cond),
                    "model_samples": ";".join(model),
                    "model_conditions": ";".join(conditions),
                }
            )
    return plan


def collect(raw: list[dict], targets: list[dict] | None = None) -> tuple[list[dict], list[dict]]:
    """All tested genes, and the subset that belongs to a characterized locus."""
    loci = target_loci(targets or [])
    every = []
    chosen = []
    for row in raw:
        gene = row.get("gene_id") or ""
        out = {field: _value(row.get(field)) for field in RAW_FIELDS}
        out["locus_id"] = loci.get(locus_key(gene), gene)
        out["method"] = METHOD
        every.append(out)
        if not loci or locus_key(gene) in loci:
            chosen.append(out)
    return chosen, every


def _value(value: str | None) -> str:
    text = (value or "").strip()
    return "" if text.upper() in {"NA", "NAN"} else text


def main() -> None:
    args = parse_args()
    if args.command == "plan":
        _genes, samples, _matrix = load_counts(args.counts)
        plan = contrast_plan(samples, read_tsv(args.samples))
        write_tsv(args.out, plan, PLAN_FIELDS)
        print(f"[expression_de] {len(plan)} contrasts -> {args.out}")
        return
    chosen, every = collect(read_tsv(args.raw), read_tsv(args.targets) if args.targets else [])
    write_tsv(args.out, chosen, DE_FIELDS)
    write_tsv(args.out_all, every, DE_FIELDS)
    print(f"[expression_de] {len(every)} gene-contrast rows; {len(chosen)} for characterized loci -> {args.out}")


if __name__ == "__main__":
    main()
