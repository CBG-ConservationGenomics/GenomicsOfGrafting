#!/usr/bin/env python3
"""Characterized genes for the expression workflow.

The gene-id crosswalk is the link to public RNA-seq. Counts and promoter
scans use the locus id, not the OrthoFinder header. When the species' GFF3
names the gene of the crosswalk protein (NCBI XP_/NP_ ids), that gene is the
locus id, the same name the Salmon index gives the transcript.
"""

from __future__ import annotations

import argparse

from expression_common import TARGET_FIELDS, read_tsv, write_tsv
from gff_genes import gene_maps


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--crosswalk", required=True)
    parser.add_argument("--families", required=True, help="selected_orthogroups.tsv")
    parser.add_argument("--gff", nargs="*", default=[], help="<species>.gff3 files from 01_raw_proteomes")
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def orthogroup_for(gene: str, sequence_id: str, families: list[dict]) -> str:
    for row in families:
        names = [part.strip() for part in (row.get("genes_of_interest") or "").split(";") if part.strip()]
        if gene and gene in names:
            return row.get("Orthogroup") or ""
        reference = row.get("reference_member") or ""
        matched = [part.strip() for part in (row.get("matched_members") or "").split(";") if part.strip()]
        if sequence_id and sequence_id in {reference, *matched}:
            return row.get("Orthogroup") or ""
    return ""


def gff_locus(species_id: str, protein_id: str, locus: str, maps: dict[str, dict[str, str]]) -> str:
    genes = maps.get(species_id) or {}
    for value in (protein_id, locus):
        value = (value or "").strip()
        if not value:
            continue
        found = genes.get(value) or genes.get(value.split(".")[0])
        if found:
            return found
    return ""


def build_targets(
    crosswalk: list[dict],
    families: list[dict],
    maps: dict[str, dict[str, str]] | None = None,
) -> list[dict]:
    maps = maps or {}
    targets = []
    seen = set()
    for row in crosswalk:
        if (row.get("match_method") or "") == "unmatched":
            continue
        species_id = (row.get("species_id") or "").strip()
        sequence_id = (row.get("new_id") or "").strip()
        protein_id = (row.get("original_id") or "").strip()
        locus = (row.get("gene_key") or "").strip()
        locus = gff_locus(species_id, protein_id, locus, maps) or locus
        if not locus and not sequence_id:
            continue
        gene = (row.get("query_gene") or "").strip()
        key = (species_id, locus or sequence_id, gene)
        if key in seen:
            continue
        seen.add(key)
        targets.append(
            {
                "Orthogroup": orthogroup_for(gene, sequence_id, families),
                "gene": gene,
                "species_id": species_id,
                "binomial": (row.get("query_taxon") or "").strip(),
                "locus_id": locus,
                "protein_id": protein_id,
                "sequence_id": sequence_id,
            }
        )
    return targets


def main() -> None:
    args = parse_args()
    maps = gene_maps(args.gff)
    targets = build_targets(read_tsv(args.crosswalk), read_tsv(args.families), maps)
    write_tsv(args.out, targets, TARGET_FIELDS)
    named = ", ".join(sorted(maps)) or "no species"
    print(f"[expression_targets] {len(targets)} characterized genes -> {args.out}; GFF gene names for {named}")


if __name__ == "__main__":
    main()
