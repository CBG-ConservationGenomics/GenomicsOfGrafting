#!/usr/bin/env python3
"""Coexpression neighborhood of the characterized genes.

Spearman correlation is computed between each target and every other gene in
the count matrix, after median-of-ratios normalization. An edge is kept when
the absolute correlation reaches the threshold and enough samples were
measured. Modules are the connected components of that graph. A network built
from the candidate list alone is not used: neighbors come from the rest of
the transcriptome in the matrix.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict

from expression_common import locus_key, read_tsv, write_tsv
from expression_de import load_counts, size_factors


EDGE_FIELDS = ("study_id", "species_id", "gene_a", "gene_b", "correlation", "n_samples")
MODULE_FIELDS = ("study_id", "species_id", "gene_id", "locus_id", "module", "degree", "is_target")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--min-correlation", type=float, default=0.7)
    parser.add_argument("--min-samples", type=int, default=6)
    parser.add_argument("--edges", required=True)
    parser.add_argument("--modules", required=True)
    return parser.parse_args()


def ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda index: values[index])
    ranked = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start
        while end + 1 < len(order) and values[order[end + 1]] == values[order[start]]:
            end += 1
        average = (start + end) / 2.0 + 1.0
        for index in order[start : end + 1]:
            ranked[index] = average
        start = end + 1
    return ranked


def spearman(left: list[float], right: list[float]) -> float:
    rank_left = ranks(left)
    rank_right = ranks(right)
    mean_left = sum(rank_left) / len(rank_left)
    mean_right = sum(rank_right) / len(rank_right)
    num = sum((a - mean_left) * (b - mean_right) for a, b in zip(rank_left, rank_right))
    den_left = math.sqrt(sum((a - mean_left) ** 2 for a in rank_left))
    den_right = math.sqrt(sum((b - mean_right) ** 2 for b in rank_right))
    if den_left == 0.0 or den_right == 0.0:
        return 0.0
    return num / (den_left * den_right)


def sample_groups(samples: list[str], sheet: list[dict]) -> dict[tuple[str, str], list[int]]:
    by_sample = {row.get("sample") or "": row for row in sheet}
    groups: dict[tuple[str, str], list[int]] = defaultdict(list)
    if not sheet:
        groups[("", "")] = list(range(len(samples)))
        return groups
    for index, sample in enumerate(samples):
        meta = by_sample.get(sample)
        if meta is None:
            continue
        groups[(meta.get("study_id") or "", meta.get("species_id") or "")].append(index)
    return groups


def coexpression(
    genes: list[str],
    samples: list[str],
    matrix: list[list[float]],
    sheet: list[dict],
    targets: list[dict],
    min_correlation: float,
    min_samples: int,
) -> tuple[list[dict], list[dict]]:
    target_keys = {locus_key(row.get("locus_id") or "") for row in targets}
    target_keys.update(locus_key(row.get("protein_id") or "") for row in targets)
    target_keys.discard("")
    locus_by_key = {}
    for row in targets:
        locus = (row.get("locus_id") or "").strip()
        for value in (locus, row.get("protein_id") or "", row.get("sequence_id") or ""):
            key = locus_key(value)
            if key:
                locus_by_key[key] = locus or value
    factors = size_factors(matrix)
    logged = []
    for row in matrix:
        logged.append([math.log2((value / factor if factor else value) + 1.0) for value, factor in zip(row, factors)])
    edges = []
    modules = []
    for (study_id, species_id), indexes in sample_groups(samples, sheet).items():
        if len(indexes) < min_samples:
            continue
        target_indexes = [index for index, gene in enumerate(genes) if locus_key(gene) in target_keys]
        graph: dict[str, set[str]] = defaultdict(set)
        degree: dict[str, int] = defaultdict(int)
        for target_index in target_indexes:
            series = [logged[target_index][index] for index in indexes]
            for other_index, other in enumerate(genes):
                if other_index == target_index:
                    continue
                correlation = spearman(series, [logged[other_index][index] for index in indexes])
                if abs(correlation) < min_correlation:
                    continue
                left = genes[target_index]
                graph[left].add(other)
                graph[other].add(left)
                degree[left] += 1
                degree[other] += 1
                edges.append(
                    {
                        "study_id": study_id,
                        "species_id": species_id,
                        "gene_a": left,
                        "gene_b": other,
                        "correlation": f"{correlation:.4f}",
                        "n_samples": len(indexes),
                    }
                )
        seen = set()
        module_number = 0
        for start in target_indexes:
            gene = genes[start]
            if gene in seen or gene not in graph:
                continue
            module_number += 1
            stack = [gene]
            component = []
            while stack:
                node = stack.pop()
                if node in seen:
                    continue
                seen.add(node)
                component.append(node)
                stack.extend(graph[node] - seen)
            for node in sorted(component):
                modules.append(
                    {
                        "study_id": study_id,
                        "species_id": species_id,
                        "gene_id": node,
                        "locus_id": locus_by_key.get(locus_key(node), ""),
                        "module": f"M{module_number}",
                        "degree": degree[node],
                        "is_target": "yes" if locus_key(node) in target_keys else "no",
                    }
                )
        for target_index in target_indexes:
            gene = genes[target_index]
            if gene in seen:
                continue
            modules.append(
                {
                    "study_id": study_id,
                    "species_id": species_id,
                    "gene_id": gene,
                    "locus_id": locus_by_key.get(locus_key(gene), ""),
                    "module": "",
                    "degree": 0,
                    "is_target": "yes",
                }
            )
    return edges, modules


def main() -> None:
    args = parse_args()
    genes, samples, matrix = load_counts(args.counts)
    edges, modules = coexpression(
        genes,
        samples,
        matrix,
        read_tsv(args.samples),
        read_tsv(args.targets),
        args.min_correlation,
        args.min_samples,
    )
    write_tsv(args.edges, edges, EDGE_FIELDS)
    write_tsv(args.modules, modules, MODULE_FIELDS)
    print(f"[expression_network] {len(edges)} edges, {len(modules)} module members")


if __name__ == "__main__":
    main()
