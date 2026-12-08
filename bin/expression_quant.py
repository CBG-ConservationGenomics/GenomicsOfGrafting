#!/usr/bin/env python3
"""Gene-level counts from Salmon quantifications.

NumReads are summed for transcripts that share a locus id. TPM is not written
into the count matrix. A run enters the sample sheet only as its accession;
the control class still comes from the curated manifest.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv
from expression_manifest import SAMPLE_FIELDS, samples_from_manifest


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quant", nargs="+", required=True, help="Salmon quant directories")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--species-id", default="")
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--qc", required=True)
    return parser.parse_args()


def read_quant(path: Path) -> dict[str, float]:
    counts: dict[str, float] = {}
    table = path / "quant.sf"
    if not table.is_file():
        return counts
    for row in read_tsv(table):
        name = row.get("Name") or ""
        key = locus_key(name) or name
        try:
            reads = float(row.get("NumReads") or 0)
        except ValueError:
            reads = 0.0
        counts[key] = counts.get(key, 0.0) + reads
    return counts


def read_meta(path: Path) -> dict:
    meta = path / "aux_info" / "meta_info.json"
    if not meta.is_file():
        return {}
    try:
        return json.loads(meta.read_text())
    except json.JSONDecodeError:
        return {}


def aggregate(directories: list[Path]) -> tuple[list[str], list[str], list[list[float]], list[dict]]:
    runs = []
    by_run: list[dict[str, float]] = []
    qc = []
    for directory in directories:
        run = directory.name
        if run.endswith("_quant"):
            run = run[: -len("_quant")]
        counts = read_quant(directory)
        if not counts:
            continue
        runs.append(run)
        by_run.append(counts)
        meta = read_meta(directory)
        qc.append(
            {
                "run_accession": run,
                "n_targets": len(counts),
                "num_processed": meta.get("num_processed", ""),
                "num_mapped": meta.get("num_mapped", ""),
                "percent_mapped": meta.get("percent_mapped", ""),
            }
        )
    genes = sorted({gene for counts in by_run for gene in counts})
    matrix = [[counts.get(gene, 0.0) for counts in by_run] for gene in genes]
    return genes, runs, matrix, qc


def write_counts(path: Path, genes: list[str], runs: list[str], matrix: list[list[float]]) -> None:
    rows = []
    for gene, values in zip(genes, matrix):
        row = {"gene_id": gene}
        for run, value in zip(runs, values):
            row[run] = f"{value:.4f}"
        rows.append(row)
    fields = ["gene_id", *runs]
    write_tsv(path, rows, fields)


def main() -> None:
    args = parse_args()
    genes, runs, matrix, qc = aggregate([Path(item) for item in args.quant])
    write_counts(Path(args.counts), genes, runs, matrix)
    manifest = read_tsv(args.manifest)
    by_run = {row.get("run_accession") or "": row for row in manifest}
    ordered = [by_run[run] for run in runs if run in by_run]
    samples = samples_from_manifest(ordered, args.species_id)
    write_tsv(args.samples, samples, SAMPLE_FIELDS)
    write_tsv(
        args.qc,
        qc,
        ("run_accession", "n_targets", "num_processed", "num_mapped", "percent_mapped"),
    )
    labeled = sum(1 for row in samples if row["condition"])
    print(
        f"[expression_quant] {len(genes)} genes, {len(runs)} runs, "
        f"{labeled} runs with a curated control class"
    )


if __name__ == "__main__":
    main()
