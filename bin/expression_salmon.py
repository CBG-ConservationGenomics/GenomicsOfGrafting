#!/usr/bin/env python3
"""Salmon indexes for the graft-junction runs.

plan      Decide which species each run is quantified against. A heterograft
          with two configured species gets one index holding both
          transcriptomes, so reads from the partner are not forced onto the
          closest ortholog.
gentrome  Write the transcript FASTA for one index. Each name is
          species|transcript|gene. The chromosome FASTA of each species is
          appended as decoy sequence, and its names go to decoys.txt.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

from expression_common import load_species, locus_key, read_tsv, species_index, write_tsv
from gff_genes import gene_maps


PLAN_FIELDS = ("study_id", "run_accession", "species_ids", "index_key", "species_source", "note")
MAP_FIELDS = ("name", "species_id", "transcript", "gene")
_ATTR = re.compile(r"\[(protein_id|locus_tag|gene)=([^\]\s]+)\]")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    plan = sub.add_parser("plan")
    plan.add_argument("--manifest", required=True)
    plan.add_argument("--species-yaml", required=True)
    plan.add_argument("--study-plan", default="")
    plan.add_argument("--available", default="", help="Comma-separated species ids that have transcripts")
    plan.add_argument("--default-species", default="")
    plan.add_argument("--out", required=True)

    gentrome = sub.add_parser("gentrome")
    gentrome.add_argument("--transcripts", action="append", default=[], help="SPECIES=FASTA")
    gentrome.add_argument("--genome", action="append", default=[], help="SPECIES=FASTA, used as decoys")
    gentrome.add_argument("--gff", action="append", default=[], help="<species>.gff3 that names the gene of each protein")
    gentrome.add_argument("--out-fasta", required=True)
    gentrome.add_argument("--out-decoys", required=True)
    gentrome.add_argument("--out-map", required=True)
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
            note = f"no transcripts for {', '.join(missing)}; quantified against {', '.join(kept)} only"
        elif missing:
            note = f"no transcripts for {', '.join(missing)}"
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


def _pairs(values: list[str]) -> list[tuple[str, Path]]:
    pairs = []
    for value in values:
        species_id, _, path = value.partition("=")
        if not species_id or not path:
            raise SystemExit(f"Expected SPECIES=FASTA, got {value!r}")
        pairs.append((species_id.strip(), Path(path.strip())))
    return pairs


_NCBI_CDS_PROTEIN = re.compile(r"_cds_((?:XP|NP|WP|YP)_\d+(?:\.\d+)?)(?=_|$)")


def transcript_name(header: str, gff_genes: dict[str, str] | None = None) -> tuple[str, str]:
    """Transcript id and gene for one transcript FASTA header.

    The GFF3 gene for the protein comes first, so the gene matches the one
    protein QC wrote into id_map.tsv. Header tags and the id follow.
    """
    gff_genes = gff_genes or {}
    first = header.split()[0] if header.split() else ""
    attrs = {key: value for key, value in _ATTR.findall(header)}
    embedded = _NCBI_CDS_PROTEIN.search(first)
    transcript = attrs.get("protein_id") or (embedded.group(1) if embedded else "") or (first.split("|")[-1] if first else "")
    from_gff = gff_genes.get(transcript) or gff_genes.get(transcript.split(".")[0]) or gff_genes.get(first)
    gene = from_gff or attrs.get("locus_tag") or attrs.get("gene") or locus_key(first) or transcript
    transcript = re.sub(r"[\s|]+", "_", transcript) or "transcript"
    gene = re.sub(r"[\s|]+", "_", gene)
    return transcript, gene


def write_gentrome(
    transcripts: list[tuple[str, Path]],
    genomes: list[tuple[str, Path]],
    out_fasta: Path,
    out_decoys: Path,
    out_map: Path,
    gff_genes: dict[str, dict[str, str]] | None = None,
) -> tuple[int, int]:
    gff_genes = gff_genes or {}
    names: set[str] = set()
    rows = []
    decoys = []
    with out_fasta.open("w") as out:
        for species_id, path in transcripts:
            with path.open() as handle:
                for line in handle:
                    if line.startswith(">"):
                        transcript, gene = transcript_name(line[1:].strip(), gff_genes.get(species_id))
                        name = f"{species_id}|{transcript}|{gene}"
                        n = 1
                        while name in names:
                            n += 1
                            name = f"{species_id}|{transcript}_{n}|{gene}"
                        names.add(name)
                        rows.append({"name": name, "species_id": species_id, "transcript": transcript, "gene": gene})
                        out.write(f">{name}\n")
                    else:
                        out.write(line)
        for species_id, path in genomes:
            with path.open() as handle:
                for line in handle:
                    if line.startswith(">"):
                        contig = (line[1:].split() or ["contig"])[0]
                        name = f"{species_id}__{contig}"
                        decoys.append(name)
                        out.write(f">{name}\n")
                    else:
                        out.write(line)
    out_decoys.write_text("".join(f"{name}\n" for name in decoys))
    write_tsv(out_map, rows, MAP_FIELDS)
    return len(rows), len(decoys)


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
        print(f"[expression_salmon] {len(rows)} runs, indexes: {', '.join(keys) or 'none'}, not quantified: {skipped}")
        for row in rows:
            if row["note"]:
                print(f"[expression_salmon] {row['run_accession']}: {row['note']}", file=sys.stderr)
        return
    transcripts = _pairs(args.transcripts)
    genomes = [pair for pair in _pairs(args.genome) if pair[1].is_file() and pair[1].stat().st_size > 0]
    if not transcripts:
        raise SystemExit("gentrome needs at least one --transcripts SPECIES=FASTA")
    maps = gene_maps(args.gff)
    n_transcripts, n_decoys = write_gentrome(
        transcripts, genomes, Path(args.out_fasta), Path(args.out_decoys), Path(args.out_map), maps
    )
    print(
        f"[expression_salmon] {n_transcripts} transcripts from {', '.join(sp for sp, _ in transcripts)}; "
        f"{n_decoys} decoy sequences from {', '.join(sp for sp, _ in genomes) or 'no genome'}; "
        f"gene names from the GFF for {', '.join(sorted(maps)) or 'no species'}"
    )


if __name__ == "__main__":
    main()
