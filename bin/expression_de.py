#!/usr/bin/env python3
"""Differential expression for one count matrix and a sample sheet.

Counts are normalized by the median-of-ratios size factor. Each condition is
compared with the reference condition inside a study. The reference is a
sample marked reference=yes, otherwise a condition named intact, ungrafted,
control, or self, otherwise the largest group. The test is a two-sided Welch
t-test on log2(normalized count + 1), with Benjamini-Hochberg adjustment
across genes in that contrast.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict

from expression_common import benjamini_hochberg, locus_key, mean, read_tsv, welch, write_tsv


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
)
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
    parser.add_argument("--counts", required=True, help="Genes in rows, samples in columns")
    parser.add_argument("--samples", required=True)
    parser.add_argument("--targets", default=None)
    parser.add_argument("--out", required=True)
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


def differential_expression(
    genes: list[str],
    samples: list[str],
    matrix: list[list[float]],
    sheet: list[dict],
    targets: list[dict] | None = None,
) -> list[dict]:
    by_sample = {row.get("sample") or "": row for row in sheet}
    factors = size_factors(matrix)
    normalized = []
    for row in matrix:
        normalized.append(
            [
                (value / factor if factor else value)
                for value, factor in zip(row, factors)
            ]
        )
    groups: dict[tuple[str, str], list[int]] = defaultdict(list)
    for index, sample in enumerate(samples):
        meta = by_sample.get(sample)
        if meta is None or not (meta.get("condition") or "").strip():
            continue
        groups[(meta.get("study_id") or "", meta.get("species_id") or "")].append(index)
    loci = target_loci(targets or [])
    results = []
    for (study_id, species_id), indexes in groups.items():
        members = [by_sample[samples[index]] for index in indexes]
        for contrast, reference, condition in contrast_pairs(members):
            ref_index = [index for index in indexes if (by_sample[samples[index]].get("condition") or "") == reference]
            cond_index = [index for index in indexes if (by_sample[samples[index]].get("condition") or "") == condition]
            if len(ref_index) < 2 or len(cond_index) < 2:
                continue
            pvalues = []
            pending = []
            for gene, row in zip(genes, normalized):
                if loci and locus_key(gene) not in loci:
                    continue
                ref_values = [math.log2(row[index] + 1.0) for index in ref_index]
                cond_values = [math.log2(row[index] + 1.0) for index in cond_index]
                _difference, pvalue = welch(ref_values, cond_values)
                ref_mean = mean([row[index] for index in ref_index])
                cond_mean = mean([row[index] for index in cond_index])
                log_fold = math.log2(cond_mean + 1.0) - math.log2(ref_mean + 1.0)
                base = mean([row[index] for index in ref_index + cond_index])
                pending.append((gene, log_fold, pvalue, base))
                pvalues.append(pvalue)
            adjusted = benjamini_hochberg(pvalues)
            for (gene, log_fold, pvalue, base), padj in zip(pending, adjusted):
                results.append(
                    {
                        "gene_id": gene,
                        "locus_id": loci.get(locus_key(gene), gene),
                        "study_id": study_id,
                        "species_id": species_id,
                        "contrast": contrast,
                        "reference": reference,
                        "condition": condition,
                        "log2_fold_change": f"{log_fold:.4f}",
                        "pvalue": f"{pvalue:.6g}",
                        "padj": f"{padj:.6g}",
                        "base_mean": f"{base:.4f}",
                        "n_reference": len(ref_index),
                        "n_condition": len(cond_index),
                        "method": "median-of-ratios + Welch t-test",
                    }
                )
    return results


def main() -> None:
    args = parse_args()
    genes, samples, matrix = load_counts(args.counts)
    results = differential_expression(genes, samples, matrix, read_tsv(args.samples), read_tsv(args.targets))
    write_tsv(args.out, results, DE_FIELDS)
    print(f"[expression_de] {len(results)} gene-contrast rows -> {args.out}")


if __name__ == "__main__":
    main()
