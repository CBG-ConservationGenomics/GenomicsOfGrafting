#!/usr/bin/env python3
"""Gene-level counts from Salmon quantifications.

NumReads are summed for transcripts that share a locus id. TPM is not written
into the count matrix. A run enters the sample sheet only as its accession;
the control class still comes from the curated manifest.

Transcript names written by expression_salmon.py are species|transcript|gene.
A run quantified against two species becomes one column per species
(RUN_Ath, RUN_Sly), and each column holds only that species' genes, so its
library size is the reads assigned to that partner.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv
from expression_manifest import SAMPLE_FIELDS, samples_from_manifest


QC_FIELDS = (
    "run_accession",
    "species_ids",
    "n_targets",
    "num_processed",
    "num_mapped",
    "percent_mapped",
    "reads_by_species",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quant", nargs="+", required=True, help="Salmon quant directories")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--plan", default="", help="quant_plan.tsv from expression_salmon.py plan")
    parser.add_argument("--species-id", default="")
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--qc", required=True)
    return parser.parse_args()


def split_name(name: str) -> tuple[str, str]:
    """Species and locus for one Salmon target name."""
    pieces = name.split("|")
    if len(pieces) == 3 and pieces[0]:
        return pieces[0], locus_key(pieces[2]) or pieces[2]
    return "", locus_key(name) or name


def read_quant(path: Path) -> dict[tuple[str, str], float]:
    counts: dict[tuple[str, str], float] = {}
    table = path / "quant.sf"
    if not table.is_file():
        return counts
    for row in read_tsv(table):
        key = split_name(row.get("Name") or "")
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


def aggregate(
    directories: list[Path],
    planned: dict[str, list[str]] | None = None,
) -> tuple[list[str], list[tuple[str, str, str]], list[list[float]], list[dict]]:
    """Genes, columns (column, run, species), matrix, and per-run QC."""
    planned = planned or {}
    columns: list[tuple[str, str, str]] = []
    by_column: list[dict[str, float]] = []
    qc = []
    for directory in directories:
        run = directory.name
        if run.endswith("_quant"):
            run = run[: -len("_quant")]
        counts = read_quant(directory)
        if not counts:
            continue
        found = sorted({species for species, _gene in counts if species})
        species_ids = planned.get(run) or found
        per_species: dict[str, dict[str, float]] = {}
        for (species, gene), reads in counts.items():
            per_species.setdefault(species, {})
            per_species[species][gene] = per_species[species].get(gene, 0.0) + reads
        if len(species_ids) > 1:
            for species in species_ids:
                columns.append((f"{run}_{species}", run, species))
                by_column.append(per_species.get(species, {}))
        else:
            merged: dict[str, float] = {}
            for genes in per_species.values():
                for gene, reads in genes.items():
                    merged[gene] = merged.get(gene, 0.0) + reads
            columns.append((run, run, species_ids[0] if species_ids else ""))
            by_column.append(merged)
        meta = read_meta(directory)
        reads_by_species = ";".join(
            f"{species}={sum(per_species.get(species, {}).values()):.1f}" for species in species_ids
        )
        qc.append(
            {
                "run_accession": run,
                "species_ids": ";".join(species_ids),
                "n_targets": len(counts),
                "num_processed": meta.get("num_processed", ""),
                "num_mapped": meta.get("num_mapped", ""),
                "percent_mapped": meta.get("percent_mapped", ""),
                "reads_by_species": reads_by_species,
            }
        )
    genes = sorted({gene for counts in by_column for gene in counts})
    matrix = [[counts.get(gene, 0.0) for counts in by_column] for gene in genes]
    return genes, columns, matrix, qc


def write_counts(path: Path, genes: list[str], columns: list[str], matrix: list[list[float]]) -> None:
    rows = []
    for gene, values in zip(genes, matrix):
        row = {"gene_id": gene}
        for column, value in zip(columns, values):
            row[column] = f"{value:.4f}"
        rows.append(row)
    write_tsv(path, rows, ["gene_id", *columns])


def read_plan(path: str) -> dict[str, list[str]]:
    if not path or not Path(path).is_file():
        return {}
    planned = {}
    for row in read_tsv(path):
        run = (row.get("run_accession") or "").strip()
        species = [part.strip() for part in (row.get("species_ids") or "").split(";") if part.strip()]
        if run and species:
            planned[run] = species
    return planned


def sample_rows(manifest: list[dict], columns: list[tuple[str, str, str]], default_species: str) -> list[dict]:
    by_run = {row.get("run_accession") or "": row for row in manifest}
    samples = []
    for column, run, species in columns:
        if run not in by_run:
            continue
        rows = samples_from_manifest([by_run[run]], species or default_species)
        for row in rows:
            row["sample"] = column
            samples.append(row)
    return samples


def main() -> None:
    args = parse_args()
    planned = read_plan(args.plan)
    genes, columns, matrix, qc = aggregate([Path(item) for item in args.quant], planned)
    write_counts(Path(args.counts), genes, [column for column, _run, _species in columns], matrix)
    samples = sample_rows(read_tsv(args.manifest), columns, args.species_id)
    write_tsv(args.samples, samples, SAMPLE_FIELDS)
    write_tsv(args.qc, qc, QC_FIELDS)
    labeled = sum(1 for row in samples if row["condition"])
    split = sum(1 for row in qc if ";" in row["species_ids"])
    print(
        f"[expression_quant] {len(genes)} genes, {len(qc)} runs, {len(columns)} columns "
        f"({split} heterograft runs split by species), {labeled} columns with a curated control class"
    )


if __name__ == "__main__":
    main()
