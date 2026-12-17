#!/usr/bin/env python3
"""Characterized genes for the expression workflow.

The gene-id crosswalk is the link to public RNA-seq. Counts and promoter
scans use the locus id, not the OrthoFinder header. When the species' GFF3
names the gene of the crosswalk protein (NCBI XP_/NP_ ids), that gene is the
locus id, the same name featureCounts gives the gene.
"""

from __future__ import annotations

import argparse

from expression_common import TARGET_FIELDS, locus_key, read_tsv, write_tsv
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


def _parse_member(member: str) -> tuple[str, str, str] | None:
    """Parse canonical `species_id|Genus_species|protein_id` from selected_orthogroups.tsv."""
    parts = member.split("|", 2)
    if len(parts) != 3:
        return None
    species_id = parts[0].strip()
    binomial = parts[1].replace("_", " ").strip()
    protein_id = parts[2].strip()
    if not species_id or not protein_id:
        return None
    return species_id, binomial, protein_id


def build_targets(
    crosswalk: list[dict],
    families: list[dict],
    maps: dict[str, dict[str, str]] | None = None,
) -> list[dict]:
    maps = maps or {}
    targets = []
    seen = set()
    seen_og_species: set[tuple[str, str]] = set()
    seen_sequences: set[str] = set()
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
        og = orthogroup_for(gene, sequence_id, families)
        if og and species_id:
            seen_og_species.add((og, species_id))
        if sequence_id:
            seen_sequences.add(sequence_id)
        targets.append(
            {
                "Orthogroup": og,
                "gene": gene,
                "species_id": species_id,
                "binomial": (row.get("query_taxon") or "").strip(),
                "locus_id": locus,
                "protein_id": protein_id,
                "sequence_id": sequence_id,
            }
        )
    # Include orthologs from selected_orthogroups.tsv for species that have no
    # characterized seed gene in the crosswalk for that orthogroup (e.g. tomato
    # orthologs when genes_of_interest.txt lists only Arabidopsis seeds).
    for row in families:
        og = (row.get("Orthogroup") or "").strip()
        members_raw = (row.get("members") or "").strip()
        if not og or not members_raw:
            continue
        gene = (row.get("reference_gene") or "").strip()
        if not gene:
            names = [part.strip() for part in (row.get("genes_of_interest") or "").split(";") if part.strip()]
            gene = names[0] if names else og
        for raw_member in members_raw.split(","):
            member = raw_member.strip()
            if not member or member in seen_sequences:
                continue
            parsed = _parse_member(member)
            if parsed is None:
                continue
            species_id, binomial, protein_id = parsed
            if (og, species_id) in seen_og_species:
                continue
            fallback = locus_key(protein_id) or protein_id
            locus = gff_locus(species_id, protein_id, fallback, maps) or fallback
            key = (species_id, locus or member, og)
            if key in seen:
                continue
            seen.add(key)
            seen_sequences.add(member)
            targets.append(
                {
                    "Orthogroup": og,
                    "gene": gene,
                    "species_id": species_id,
                    "binomial": binomial,
                    "locus_id": locus,
                    "protein_id": protein_id,
                    "sequence_id": member,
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
