#!/usr/bin/env python3
"""Match the graft-junction catalog to the species and genes in this run.

A study is ready when its RNA was sampled from the union or its flanks, a
public accession is recorded, one sequenced partner is in species.yaml, and
at least one characterized gene belongs to that species. Other studies stay
in the plan with the reason they are not run.
"""

from __future__ import annotations

import argparse

from expression_common import (
    load_species,
    read_tsv,
    species_index,
    split_binomials,
    write_tsv,
)


PLAN_FIELDS = (
    "study_id",
    "citation",
    "use",
    "priority",
    "sampling",
    "library",
    "accessions",
    "species_ids",
    "n_targets",
    "status",
    "reason",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", required=True)
    parser.add_argument("--species-yaml", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--use", default="rna-seq", help="Comma-separated catalog use values to run")
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def parse_uses(value: str) -> set[str]:
    return {part.strip() for part in value.split(",") if part.strip()}


def plan_studies(
    catalog: list[dict],
    species: dict[str, str],
    targets: list[dict],
    allowed: set[str],
) -> list[dict]:
    genes_by_species: dict[str, int] = {}
    for target in targets:
        species_id = (target.get("species_id") or "").strip()
        if species_id:
            genes_by_species[species_id] = genes_by_species.get(species_id, 0) + 1
    rows = []
    for study in catalog:
        names = split_binomials(study.get("species_binomials") or "")
        matched = []
        for name in names:
            species_id = species.get(name.lower())
            if species_id and species_id not in matched:
                matched.append(species_id)
        gene_count = sum(genes_by_species.get(species_id, 0) for species_id in matched)
        use = (study.get("use") or "").strip()
        accessions = (study.get("accessions") or "").strip()
        if use not in allowed:
            status = "deferred"
            reason = f"{use or 'unclassified'} is outside --use"
        elif not accessions:
            status = "deferred"
            reason = "no public accession"
        elif not matched:
            status = "no_genome"
            reason = "none of the sequenced partners is in species.yaml"
        elif gene_count == 0:
            status = "no_candidate"
            reason = "no characterized gene from the sequenced species"
        else:
            status = "ready"
            reason = "a sequenced partner has a characterized gene"
        rows.append(
            {
                "study_id": study.get("study_id") or "",
                "citation": study.get("citation") or "",
                "use": use,
                "priority": study.get("priority") or "",
                "sampling": study.get("sampling") or "",
                "library": study.get("library") or "",
                "accessions": accessions,
                "species_ids": ";".join(matched),
                "n_targets": gene_count,
                "status": status,
                "reason": reason,
            }
        )
    return rows


def main() -> None:
    args = parse_args()
    rows = plan_studies(
        read_tsv(args.catalog),
        species_index(load_species(args.species_yaml)),
        read_tsv(args.targets),
        parse_uses(args.use),
    )
    write_tsv(args.out, rows, PLAN_FIELDS)
    ready = sum(1 for row in rows if row["status"] == "ready")
    print(f"[expression_plan] {ready} of {len(rows)} studies ready -> {args.out}")


if __name__ == "__main__":
    main()
