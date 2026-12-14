#!/usr/bin/env python3
"""Gene-level counts from STAR alignments counted with featureCounts.

Every run is aligned to its species' genome and counted against that
species' GFF3, so a homograft and each partner of a heterograft are counted
the same way. A heterograft run is aligned to both partners' genomes; EAGLE-RC
assigns each read to one partner, and each partner's reads are counted
against its own annotation. That run becomes one column per species
(RUN_Ath, RUN_Sly), and each column's library size is the reads assigned to
that partner. Reads EAGLE-RC could not assign are counted in neither column.

Files are named RUN__SPECIES.counts.txt (featureCounts), with .summary beside
it, and RUN__SPECIES.Log.final.out (STAR). RUN.partners.tsv comes from
expression_align.py partners.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv
from expression_manifest import SAMPLE_FIELDS, samples_from_manifest


QC_FIELDS = (
    "run_accession",
    "species_ids",
    "input_reads",
    "uniquely_mapped_by_species",
    "assigned_by_species",
    "reads_by_species",
    "ambiguous_reads",
    "ambiguous_fraction",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--featurecounts", nargs="+", required=True, help="RUN__SPECIES.counts.txt files")
    parser.add_argument("--star-logs", nargs="*", default=[], help="RUN__SPECIES.Log.final.out files")
    parser.add_argument("--partners", nargs="*", default=[], help="RUN.partners.tsv files")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--plan", default="", help="quant_plan.tsv from expression_align.py plan")
    parser.add_argument("--species-id", default="")
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--qc", required=True)
    return parser.parse_args()


def run_and_species(path: Path, suffix: str) -> tuple[str, str]:
    stem = path.name[: -len(suffix)] if path.name.endswith(suffix) else path.name
    run, _, species = stem.partition("__")
    return run, species


def read_featurecounts(path: Path) -> dict[str, float]:
    """Gene to read count, with genes that share a locus id summed."""
    counts: dict[str, float] = {}
    with path.open() as handle:
        header = None
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            if len(parts) < 7:
                continue
            gene = locus_key(parts[0]) or parts[0]
            try:
                value = float(parts[-1])
            except ValueError:
                continue
            counts[gene] = counts.get(gene, 0.0) + value
    return counts


def read_assigned(summary: Path) -> int | None:
    if not summary.is_file():
        return None
    with summary.open() as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts and parts[0] == "Assigned" and len(parts) > 1:
                try:
                    return int(parts[1])
                except ValueError:
                    return None
    return None


def read_star_log(path: Path) -> dict[str, str]:
    values = {}
    with path.open() as handle:
        for line in handle:
            if "|" not in line:
                continue
            key, _, value = line.partition("|")
            values[key.strip()] = value.strip()
    return values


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


def aggregate(
    count_files: list[Path],
    planned: dict[str, list[str]] | None = None,
) -> tuple[list[str], list[tuple[str, str, str]], list[list[float]], dict[str, dict[str, Path]]]:
    """Genes, columns (column, run, species), matrix, and the count file of each run and species."""
    planned = planned or {}
    by_run: dict[str, dict[str, Path]] = {}
    for path in count_files:
        run, species = run_and_species(path, ".counts.txt")
        if run:
            by_run.setdefault(run, {})[species] = path
    columns: list[tuple[str, str, str]] = []
    by_column: list[dict[str, float]] = []
    for run in sorted(by_run):
        files = by_run[run]
        species_ids = [sp for sp in planned.get(run, sorted(files)) if sp in files] or sorted(files)
        for species in species_ids:
            column = f"{run}_{species}" if len(species_ids) > 1 else run
            columns.append((column, run, species))
            by_column.append(read_featurecounts(files[species]))
    genes = sorted({gene for counts in by_column for gene in counts})
    matrix = [[counts.get(gene, 0.0) for counts in by_column] for gene in genes]
    return genes, columns, matrix, by_run


def qc_rows(
    by_run: dict[str, dict[str, Path]],
    planned: dict[str, list[str]],
    star_logs: list[Path],
    partners: list[Path],
) -> list[dict]:
    logs: dict[tuple[str, str], dict[str, str]] = {}
    for path in star_logs:
        run, species = run_and_species(path, ".Log.final.out")
        logs[(run, species)] = read_star_log(path)
    partner_rows = {}
    for path in partners:
        for row in read_tsv(path):
            partner_rows[row.get("run_accession") or ""] = row
    rows = []
    for run in sorted(by_run):
        files = by_run[run]
        species_ids = [sp for sp in planned.get(run, sorted(files)) if sp in files] or sorted(files)
        star = [logs.get((run, sp), {}) for sp in species_ids]
        input_reads = next((log.get("Number of input reads", "") for log in star if log), "")
        unique = ";".join(
            f"{sp}={log.get('Uniquely mapped reads %', '')}" for sp, log in zip(species_ids, star)
        )
        assigned = ";".join(
            f"{sp}={read_assigned(Path(str(files[sp]) + '.summary'))}" for sp in species_ids
        )
        partner = partner_rows.get(run, {})
        rows.append(
            {
                "run_accession": run,
                "species_ids": ";".join(species_ids),
                "input_reads": input_reads,
                "uniquely_mapped_by_species": unique,
                "assigned_by_species": assigned,
                "reads_by_species": partner.get("reads_by_species", ""),
                "ambiguous_reads": partner.get("ambiguous_reads", ""),
                "ambiguous_fraction": partner.get("ambiguous_fraction", ""),
            }
        )
    return rows


def write_counts(path: Path, genes: list[str], columns: list[str], matrix: list[list[float]]) -> None:
    rows = []
    for gene, values in zip(genes, matrix):
        row = {"gene_id": gene}
        for column, value in zip(columns, values):
            row[column] = f"{value:.4f}"
        rows.append(row)
    write_tsv(path, rows, ["gene_id", *columns])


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
    genes, columns, matrix, by_run = aggregate([Path(item) for item in args.featurecounts], planned)
    write_counts(Path(args.counts), genes, [column for column, _run, _species in columns], matrix)
    samples = sample_rows(read_tsv(args.manifest), columns, args.species_id)
    write_tsv(args.samples, samples, SAMPLE_FIELDS)
    qc = qc_rows(by_run, planned, [Path(p) for p in args.star_logs], [Path(p) for p in args.partners])
    write_tsv(args.qc, qc, QC_FIELDS)
    labeled = sum(1 for row in samples if row["condition"])
    split = sum(1 for row in qc if ";" in row["species_ids"])
    print(
        f"[expression_quant] {len(genes)} genes, {len(qc)} runs, {len(columns)} columns "
        f"({split} heterograft runs split by partner), {labeled} columns with a curated control class"
    )


if __name__ == "__main__":
    main()
