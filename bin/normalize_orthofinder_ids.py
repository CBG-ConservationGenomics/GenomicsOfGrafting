#!/usr/bin/env python3
"""Rewrite OrthoFinder ids so species names stay Ath, Sly, Nbe, and Cpe."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from species_ids import canonical_sequence_id, canonical_species

MARKER = ".species_ids_short"
_TOKEN = re.compile(r"[A-Za-z0-9_.|-]+")
_TEXT_SUFFIXES = {
    ".fa",
    ".faa",
    ".fasta",
    ".aln",
    ".txt",
    ".tsv",
    ".csv",
    ".tre",
    ".tree",
    ".nwk",
    ".newick",
    ".phy",
    ".nex",
    ".ids",
}
_DIRECTORIES = (
    "Orthogroups",
    "MultipleSequenceAlignments",
    "Gene_Trees",
    "Resolved_Gene_Trees",
    "Species_Tree",
    "Phylogenetic_Hierarchical_Orthogroups",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True, help="One OrthoFinder Results_* directory")
    return parser.parse_args()


def rewrite_text(text: str) -> str:
    def replace(match: re.Match[str]) -> str:
        token = match.group(0)
        if "|" in token:
            return canonical_sequence_id(token)
        shortened = canonical_species(token)
        # Leave accessions and branch lengths alone. Only a real species
        # label such as Ath_clean or Sly.clean changes.
        if shortened and shortened != token and shortened != token.replace(".", "_"):
            return shortened
        return token

    return _TOKEN.sub(replace, text)


def files_to_rewrite(results: Path) -> list[Path]:
    found: list[Path] = []
    for name in _DIRECTORIES:
        folder = results / name
        if not folder.is_dir():
            continue
        for path in folder.rglob("*"):
            if path.is_file() and path.suffix.lower() in _TEXT_SUFFIXES:
                found.append(path)
    sequence_ids = results / "WorkingDirectory" / "SequenceIDs.txt"
    if sequence_ids.is_file():
        found.append(sequence_ids)
    return found


def main() -> None:
    args = parse_args()
    results = Path(args.results).resolve()
    if not results.is_dir():
        raise SystemExit(f"[normalize_orthofinder_ids] not a directory: {results}")
    changed = 0
    for path in files_to_rewrite(results):
        original = path.read_text(errors="replace")
        updated = rewrite_text(original)
        if updated != original:
            path.write_text(updated)
            changed += 1
    marker = results / MARKER
    marker.write_text(
        "Species ids in this OrthoFinder result use the short catalog form (Ath, not Ath_clean_Ath).\n"
    )
    print(f"[normalize_orthofinder_ids] rewrote {changed} files in {results}")


if __name__ == "__main__":
    main()
