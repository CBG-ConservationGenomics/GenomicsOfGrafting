#!/usr/bin/env python3
"""Genome alignment helpers for the graft-junction runs.

plan         Decide which species each run is aligned to. A homograft is
             aligned to its own genome. A heterograft with two configured
             species is aligned to both genomes, and EAGLE-RC assigns each
             read to one partner.
saf          Write the exons of a GFF3 as a featureCounts SAF table. The gene
             of each exon is named as protein QC names the gene of a protein,
             so counts and candidate genes share one locus id.
star-params  Print --genomeSAindexNbases and --genomeChrBinNbits for a genome.
partners     Count the reads EAGLE-RC assigned to each partner of one run.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

from expression_common import load_species, read_tsv, species_index, write_tsv
from gff_genes import exon_features


PLAN_FIELDS = ("study_id", "run_accession", "species_ids", "index_key", "species_source", "note")
PARTNER_FIELDS = ("run_accession", "species_ids", "reads_by_species", "ambiguous_reads", "classified_reads", "ambiguous_fraction")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    plan = sub.add_parser("plan")
    plan.add_argument("--manifest", required=True)
    plan.add_argument("--species-yaml", required=True)
    plan.add_argument("--study-plan", default="")
    plan.add_argument("--available", default="", help="Comma-separated species ids with a genome and a GFF3")
    plan.add_argument("--default-species", default="")
    plan.add_argument("--out", required=True)

    saf = sub.add_parser("saf")
    saf.add_argument("--gff", required=True)
    saf.add_argument("--out", required=True)

    params = sub.add_parser("star-params")
    params.add_argument("--genome", required=True)

    partners = sub.add_parser("partners")
    partners.add_argument("--list", required=True, help="eagle-rc --ngi classified read list")
    partners.add_argument("--run", required=True)
    partners.add_argument("--ref1", required=True, help="species id of --ref1/--bam1")
    partners.add_argument("--ref2", required=True, help="species id of --ref2/--bam2")
    partners.add_argument("--out", required=True)
    return parser.parse_args()


def _species_of(value: str, ids: set[str], by_name: dict[str, str]) -> str:
    text = " ".join((value or "").replace("_", " ").split())
    if not text:
        return ""
    if text in ids:
        return text
    lowered = text.lower()
    if lowered in by_name:
        return by_name[lowered]
    words = lowered.split()
    if len(words) >= 2 and " ".join(words[:2]) in by_name:
        return by_name[" ".join(words[:2])]
    return ""


def plan_runs(
    manifest: list[dict],
    species: list[dict],
    study_plan: list[dict],
    available: set[str],
    default_species: str,
) -> list[dict]:
    ids = {entry["id"] for entry in species if entry.get("id")}
    by_name = species_index(species)
    study_species = {
        row.get("study_id") or "": [part.strip() for part in (row.get("species_ids") or "").split(";") if part.strip()]
        for row in study_plan
    }
    rows = []
    seen = set()
    for row in manifest:
        run = (row.get("run_accession") or "").strip()
        if not run or run in seen:
            continue
        seen.add(run)
        study = (row.get("study_id") or "").strip()
        partners = {_species_of(row.get(field) or "", ids, by_name) for field in ("scion", "rootstock")}
        partners.discard("")
        source = "scion and rootstock"
        chosen: set[str] = set(partners)
        if not chosen:
            found = _species_of(row.get("scientific_name") or "", ids, by_name)
            if found:
                chosen, source = {found}, "ENA organism"
        if not chosen and len(study_species.get(study, [])) == 1:
            chosen, source = {study_species[study][0]}, "study"
        if not chosen and default_species:
            chosen, source = {default_species}, "--quant_species"
        note = ""
        missing = sorted(chosen - available)
        kept = sorted(chosen & available)
        if missing and kept:
            note = f"no genome and GFF3 for {', '.join(missing)}; aligned to {', '.join(kept)} only"
        elif missing:
            note = f"no genome and GFF3 for {', '.join(missing)}"
        elif not chosen:
            note = "species unknown; fill scion and rootstock or pass --quant_species"
        rows.append(
            {
                "study_id": study,
                "run_accession": run,
                "species_ids": ";".join(kept),
                "index_key": "_".join(kept),
                "species_source": source if kept else "",
                "note": note,
            }
        )
    return rows


def write_saf(gff: Path, out: Path) -> tuple[int, int]:
    features = exon_features(gff)
    with out.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["GeneID", "Chr", "Start", "End", "Strand"])
        for seqid, start, end, strand, gene in features:
            writer.writerow([gene, seqid, start, end, strand])
    return len(features), len({feature[4] for feature in features})


def star_params(genome: Path) -> tuple[int, int]:
    """SA index and chromosome bin sizes from the STAR manual's formulas."""
    length = 0
    n_refs = 0
    with genome.open() as handle:
        for line in handle:
            if line.startswith(">"):
                n_refs += 1
            else:
                length += len(line.strip())
    length = max(length, 1)
    n_refs = max(n_refs, 1)
    sa_bases = min(14, int(math.log2(length) / 2 - 1))
    bin_bits = min(18, int(math.log2(max(length / n_refs, 150))))
    return max(sa_bases, 4), max(bin_bits, 4)


def count_partners(list_path: Path, run: str, ref1: str, ref2: str) -> dict:
    """REF is ref1 and ALT is ref2 in --ngi mode; UNK, RLA, and MUL are ambiguous."""
    counts = {"REF": 0, "ALT": 0, "OTHER": 0}
    with list_path.open() as handle:
        for line in handle:
            parts = line.split("\t", 2)
            if len(parts) < 2:
                continue
            label = parts[1]
            counts[label if label in ("REF", "ALT") else "OTHER"] += 1
    total = counts["REF"] + counts["ALT"] + counts["OTHER"]
    return {
        "run_accession": run,
        "species_ids": f"{ref1};{ref2}",
        "reads_by_species": f"{ref1}={counts['REF']};{ref2}={counts['ALT']}",
        "ambiguous_reads": counts["OTHER"],
        "classified_reads": total,
        "ambiguous_fraction": f"{counts['OTHER'] / total:.4f}" if total else "",
    }


def main() -> None:
    args = parse_args()
    if args.command == "plan":
        manifest = read_tsv(args.manifest)
        study_plan = read_tsv(args.study_plan) if args.study_plan else []
        available = {part.strip() for part in args.available.split(",") if part.strip()}
        rows = plan_runs(manifest, load_species(args.species_yaml), study_plan, available, args.default_species.strip())
        write_tsv(args.out, rows, PLAN_FIELDS)
        keys = sorted({row["index_key"] for row in rows if row["index_key"]})
        skipped = sum(1 for row in rows if not row["index_key"])
        print(f"[expression_align] {len(rows)} runs, species sets: {', '.join(keys) or 'none'}, not aligned: {skipped}")
        for row in rows:
            if row["note"]:
                print(f"[expression_align] {row['run_accession']}: {row['note']}", file=sys.stderr)
    elif args.command == "saf":
        n_exons, n_genes = write_saf(Path(args.gff), Path(args.out))
        if not n_exons:
            raise SystemExit(f"No exons with a gene in {args.gff}")
        print(f"[expression_align] {n_exons} exons in {n_genes} genes from {args.gff}", file=sys.stderr)
    elif args.command == "star-params":
        sa_bases, bin_bits = star_params(Path(args.genome))
        print(f"--genomeSAindexNbases {sa_bases} --genomeChrBinNbits {bin_bits}")
    else:
        row = count_partners(Path(args.list), args.run, args.ref1, args.ref2)
        write_tsv(args.out, [row], PARTNER_FIELDS)
        print(
            f"[expression_align] {args.run}: {row['reads_by_species']}, ambiguous {row['ambiguous_reads']} "
            f"of {row['classified_reads']}",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
