#!/usr/bin/env python3
"""Decide which published steps are still valid for this run.

A step is reused only when its inputs are the ones that produced the files
already in the output directory. A missing record, a missing table, or a
superset of the current orthogroups is not a match.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

from species_ids import canonical_species

SELECTION = Path("06_selected_orthogroups")
GENE_STAMP = SELECTION / "selected_orthogroups.inputs"
SELECTED_TABLE = SELECTION / "selected_orthogroups.tsv"
CANDIDATE_SUMMARY = SELECTION / "candidate_cds_check.summary.txt"
CODON_REPORT = Path("07_codon_alignments") / "codon_alignment_report.tsv"
RANKING = Path("09_evolutionary_patterns") / "graft_candidate_ranking.tsv"
GRAFT_STAMP = Path("09_evolutionary_patterns") / "graft_matrix.sha256"
DOWNSTREAM = (
    SELECTED_TABLE,
    Path("08_percent_identity") / "summary_percent_identity.tsv",
    Path("13_tables") / "gene_families_of_interest.tsv",
    RANKING,
    Path("11_alphafold_inputs") / "alphafold_inputs" / "manifest.tsv",
    Path("15_curated") / "index.html",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_stamp(source: Path, dest: Path) -> None:
    dest.write_text(sha256_file(source) + "\n")


def stamp_matches(stamp: Path, source: Path) -> bool:
    if not stamp.is_file() or not source.is_file():
        return False
    recorded = stamp.read_text().strip().split()
    if not recorded:
        return False
    return recorded[0] == sha256_file(source)


def orthogroup_ids(path: Path | None) -> set[str] | None:
    """Orthogroup ids from a table. None when the table is missing or empty."""
    if path is None or not path.is_file() or path.stat().st_size == 0:
        return None
    lines = path.read_text(errors="replace").splitlines()
    if not lines:
        return None
    header = lines[0].split("\t")
    if "Orthogroup" not in header:
        return None
    index = header.index("Orthogroup")
    found: set[str] = set()
    for line in lines[1:]:
        if not line.strip():
            continue
        cols = line.split("\t")
        if index < len(cols) and cols[index].strip():
            found.add(cols[index].strip())
    if not found:
        return None
    return found


def same_orthogroups(have: set[str] | None, want: set[str] | None) -> bool:
    """True only when both sets exist and list the same ids."""
    if not have or not want:
        return False
    return have == want


def species_ids_from_orthogroups(path: Path) -> set[str]:
    header = path.read_text(errors="replace").splitlines()[0].split("\t")
    return {canonical_species(column) for column in header if column and column != "Orthogroup"}


def complete_result_dirs(outdir: Path) -> list[Path]:
    root = outdir / "05_orthofinder" / "OrthoFinder"
    if not root.is_dir():
        return []
    found = []
    for child in root.iterdir():
        if not child.is_dir() or not child.name.startswith("Results_"):
            continue
        groups = child / "Orthogroups" / "Orthogroups.tsv"
        alignments = child / "MultipleSequenceAlignments"
        tree = child / "Species_Tree" / "SpeciesTree_rooted.txt"
        if (
            groups.is_file()
            and groups.stat().st_size > 0
            and alignments.is_dir()
            and tree.is_file()
            and tree.stat().st_size > 0
        ):
            found.append(child)
    return found


def newest_result(dirs: list[Path]) -> Path | None:
    """The newest complete Results_* directory, not the last name in directory order."""
    if not dirs:
        return None
    return max(dirs, key=lambda path: (path.stat().st_mtime_ns, path.name))


def busco_verdict(outdir: Path, species_id: str) -> str | None:
    path = outdir / "04_busco" / species_id / f"{species_id}.busco_status.txt"
    if not path.is_file():
        return None
    text = path.read_text().strip().lower()
    if text in {"pass", "fail"}:
        return text
    return None


def expected_species(outdir: Path, species_ids: list[str], run_busco: bool) -> set[str] | None:
    """Species that should be in the OrthoFinder result.

    None means a configured species has no saved BUSCO pass or fail, so the
    current result cannot be compared.
    """
    wanted = {species_id for species_id in species_ids if species_id}
    if not run_busco:
        return wanted
    expected: set[str] = set()
    for species_id in wanted:
        verdict = busco_verdict(outdir, species_id)
        if verdict is None:
            return None
        if verdict == "pass":
            expected.add(species_id)
    return expected


def _exists(outdir: Path, relative: Path) -> bool:
    path = outdir / relative
    return path.is_file() and path.stat().st_size > 0


def _any_glob(directory: Path, pattern: str) -> bool:
    return directory.is_dir() and any(path.is_file() and path.stat().st_size > 0 for path in directory.glob(pattern))


def proteomes_predate_one_isoform(outdir: Path) -> bool:
    """True when a published id_map was written before one protein per gene used the GFF."""
    directory = outdir / "02_clean_proteomes"
    if not directory.is_dir():
        return False
    for path in directory.glob("*.id_map.tsv"):
        if not path.is_file() or path.stat().st_size == 0:
            continue
        with path.open() as handle:
            header = handle.readline().rstrip("\n").split("\t")
        if "gene_source" not in header:
            return True
    return False


def early_flags(
    *,
    reuse_outputs: bool,
    reuse_downloads: bool,
    reuse_proteome_qc: bool,
    reuse_cds_qc: bool,
    reuse_busco: bool,
    run_busco: bool,
) -> dict[str, bool]:
    downloads = reuse_outputs and reuse_downloads
    proteome = downloads and reuse_proteome_qc
    cds = proteome and reuse_cds_qc
    busco = proteome and reuse_busco
    orthofinder_inputs = proteome and (busco if run_busco else True)
    return {
        "downloads": downloads,
        "proteome_qc": proteome,
        "cds_qc": cds,
        "busco": busco,
        "orthofinder_inputs": orthofinder_inputs,
    }


def early_reason(
    outdir: Path,
    *,
    reuse_outputs: bool,
    reuse_downloads: bool,
    reuse_proteome_qc: bool,
    reuse_cds_qc: bool,
    reuse_busco: bool,
    run_busco: bool,
    genome_dir: Path | None = None,
) -> str:
    if not reuse_outputs:
        return ""
    proteomes = _any_glob(outdir / "02_clean_proteomes", "*.clean.faa")
    cds = _any_glob(outdir / "03_clean_cds", "*.cds_qc_report.tsv")
    busco_root = outdir / "04_busco"
    busco = busco_root.is_dir() and any(busco_root.glob("*/*.busco_status.txt"))
    orthofinder = bool(complete_result_dirs(outdir))
    raw_dir = genome_dir if genome_dir is not None else (outdir / "01_raw_proteomes")
    downloads = _any_glob(raw_dir, "*.proteins.faa")
    if not reuse_downloads and (downloads or proteomes or cds or busco or orthofinder):
        return (
            "Downloads are being fetched again, so protein QC, CDS QC, BUSCO, and OrthoFinder will run again, "
            "along with the steps that read those orthogroups."
        )
    if not reuse_proteome_qc and (proteomes or orthofinder):
        return (
            "Protein QC is running again, so CDS QC, BUSCO, and OrthoFinder will run again, "
            "along with the steps that read those orthogroups."
        )
    if run_busco and not reuse_busco and (busco or orthofinder):
        return "BUSCO is running again, so OrthoFinder will run again, along with the steps that read those orthogroups."
    if not reuse_cds_qc and cds:
        return "CDS QC is running again, so the candidate CDS check and codon alignments will be built again."
    return ""


def _orthofinder_choice(outdir: Path, species_ids: list[str], run_busco: bool, inputs_current: bool) -> tuple[str | None, bool, str]:
    if not inputs_current:
        return None, False, ""
    chosen = newest_result(complete_result_dirs(outdir))
    if chosen is None:
        if any(_exists(outdir, relative) for relative in DOWNSTREAM):
            return (
                None,
                False,
                "OrthoFinder results are not in the output directory, so selection and the later orthogroup steps will run again.",
            )
        return None, False, ""
    groups = chosen / "Orthogroups" / "Orthogroups.tsv"
    found = species_ids_from_orthogroups(groups)
    expected = expected_species(outdir, species_ids, run_busco)
    if expected is None:
        return (
            None,
            False,
            "A configured species has no BUSCO result, so OrthoFinder will run again.",
        )
    if found != expected:
        found_text = ", ".join(sorted(found)) or "none"
        expected_text = ", ".join(sorted(expected)) or "none"
        return (
            None,
            False,
            f"OrthoFinder results cover {found_text}; this run includes {expected_text}. OrthoFinder will run again.",
        )
    current = (chosen / ".species_ids_short").is_file()
    return str(chosen.resolve()), current, ""


def build_plan(
    outdir: Path,
    species_ids: list[str],
    genes: Path,
    graft_matrix: Path,
    *,
    reuse_outputs: bool,
    reuse_downloads: bool,
    reuse_proteome_qc: bool,
    reuse_cds_qc: bool,
    reuse_busco: bool,
    run_busco: bool,
    run_patterns: bool,
    genome_dir: Path | None = None,
) -> dict:
    outdir = outdir.resolve()
    isoform_reason = ""
    if reuse_outputs and reuse_downloads and reuse_proteome_qc and proteomes_predate_one_isoform(outdir):
        reuse_proteome_qc = False
        isoform_reason = (
            "Protein QC now keeps one protein per gene for NCBI proteomes, so protein QC, CDS QC, BUSCO, "
            "and OrthoFinder will run again, along with the steps that read those orthogroups."
        )
    flags = early_flags(
        reuse_outputs=reuse_outputs,
        reuse_downloads=reuse_downloads,
        reuse_proteome_qc=reuse_proteome_qc,
        reuse_cds_qc=reuse_cds_qc,
        reuse_busco=reuse_busco,
        run_busco=run_busco,
    )
    cascade = early_reason(
        outdir,
        reuse_outputs=reuse_outputs,
        reuse_downloads=reuse_downloads,
        reuse_proteome_qc=reuse_proteome_qc,
        reuse_cds_qc=reuse_cds_qc,
        reuse_busco=reuse_busco,
        run_busco=run_busco,
        genome_dir=genome_dir,
    )
    if isoform_reason:
        cascade = isoform_reason
    orthofinder_dir, orthofinder_current, orthofinder_reason = _orthofinder_choice(
        outdir, species_ids, run_busco, flags["orthofinder_inputs"]
    )
    if (
        reuse_outputs
        and not cascade
        and not orthofinder_reason
        and not flags["orthofinder_inputs"]
        and any(_exists(outdir, relative) for relative in DOWNSTREAM)
    ):
        orthofinder_reason = (
            "OrthoFinder will run again because its inputs are being built again, "
            "so the later orthogroup steps will run again."
        )

    gene_stamp = outdir / GENE_STAMP
    selection_current = orthofinder_current and stamp_matches(gene_stamp, genes)
    selection_reason = ""
    if _exists(outdir, SELECTED_TABLE) and not selection_current and orthofinder_current:
        if not gene_stamp.is_file():
            selection_reason = (
                "Selected orthogroups have no record of the gene list, so they will be selected again "
                "and the later orthogroup steps will run again."
            )
        else:
            selection_reason = (
                "The gene list changed, so orthogroups will be selected again "
                "and the later orthogroup steps will run again."
            )

    candidate_current = selection_current and flags["cds_qc"]
    candidate_reason = ""
    if _exists(outdir, CANDIDATE_SUMMARY) and not candidate_current and selection_current:
        candidate_reason = "The candidate CDS check will run again because CDS QC is running again."

    codon_current = selection_current and flags["cds_qc"]
    codon_reason = ""
    if _exists(outdir, CODON_REPORT) and not codon_current and selection_current:
        codon_reason = "Codon alignments will be built again because CDS QC is running again."

    ranking_path = outdir / RANKING
    selected_path = outdir / SELECTED_TABLE
    graft_stamp = outdir / GRAFT_STAMP
    ranking_ogs = orthogroup_ids(ranking_path)
    selected_ogs = orthogroup_ids(selected_path)
    graft_ok = stamp_matches(graft_stamp, graft_matrix)
    ranking_current = bool(
        run_patterns
        and orthofinder_current
        and selection_current
        and graft_ok
        and same_orthogroups(ranking_ogs, selected_ogs)
    )
    ranking_reason = ""
    if run_patterns and ranking_path.is_file() and ranking_path.stat().st_size > 0 and not ranking_current:
        if not orthofinder_current or not selection_current:
            ranking_reason = (
                "The evolutionary-pattern ranking will be calculated again because the orthogroups changed. "
                "The AlphaFold handoff and the curated report will be built again."
            )
        elif not graft_ok:
            if not graft_stamp.is_file():
                ranking_reason = (
                    "The evolutionary-pattern ranking has no record of the graft table, so it will be calculated again. "
                    "The AlphaFold handoff and the curated report will be built again."
                )
            else:
                ranking_reason = (
                    "The graft table changed, so the ranking will be calculated again. "
                    "The AlphaFold handoff and the curated report will be built again."
                )
        else:
            ranking_reason = (
                "The ranking lists a different set of orthogroups, so it will be calculated again. "
                "The AlphaFold handoff and the curated report will be built again."
            )

    return {
        "proteome_qc": flags["proteome_qc"],
        "cds_qc": flags["cds_qc"],
        "busco": flags["busco"],
        "orthofinder_dir": orthofinder_dir,
        "orthofinder_current": orthofinder_current,
        "orthofinder_reason": orthofinder_reason,
        "early_reason": cascade,
        "selection_current": selection_current,
        "selection_reason": selection_reason,
        "candidate_cds_current": candidate_current,
        "candidate_reason": candidate_reason,
        "codon_current": codon_current,
        "codon_reason": codon_reason,
        "ranking_current": ranking_current,
        "ranking_reason": ranking_reason,
    }


def _flag(text: str) -> bool:
    return text.strip().lower() in {"1", "true", "yes"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    plan = sub.add_parser("plan")
    plan.add_argument("--outdir", required=True, type=Path)
    plan.add_argument("--genome-dir", default=None, type=Path)
    plan.add_argument("--species", required=True, help="Comma-separated species ids for this run")
    plan.add_argument("--genes", required=True, type=Path)
    plan.add_argument("--graft-matrix", required=True, type=Path)
    plan.add_argument("--reuse-outputs", required=True)
    plan.add_argument("--reuse-downloads", required=True)
    plan.add_argument("--reuse-proteome-qc", required=True)
    plan.add_argument("--reuse-cds-qc", required=True)
    plan.add_argument("--reuse-busco", required=True)
    plan.add_argument("--run-busco", required=True)
    plan.add_argument("--run-patterns", required=True)

    stamp = sub.add_parser("stamp")
    stamp.add_argument("--source", required=True, type=Path)
    stamp.add_argument("--out", required=True, type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.command == "stamp":
        if not args.source.is_file():
            raise SystemExit(f"[reuse_decisions] source not found: {args.source}")
        write_stamp(args.source, args.out)
        return
    species_ids = [item.strip() for item in args.species.split(",") if item.strip()]
    plan = build_plan(
        args.outdir,
        species_ids,
        args.genes,
        args.graft_matrix,
        reuse_outputs=_flag(args.reuse_outputs),
        reuse_downloads=_flag(args.reuse_downloads),
        reuse_proteome_qc=_flag(args.reuse_proteome_qc),
        reuse_cds_qc=_flag(args.reuse_cds_qc),
        reuse_busco=_flag(args.reuse_busco),
        run_busco=_flag(args.run_busco),
        run_patterns=_flag(args.run_patterns),
        genome_dir=args.genome_dir,
    )
    json.dump(plan, sys.stdout)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
