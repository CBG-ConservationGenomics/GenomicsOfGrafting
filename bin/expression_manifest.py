#!/usr/bin/env python3
"""Sample manifest for the graft-junction studies.

Technical fields come from the ENA run table and the study plan. The sampled
side, clock time, and control class stay blank until they are curated. A
union or flank library is eligible for a formal contrast only after that
curation. Near-union libraries stay descriptive. Libraries that are not mRNA,
or that are not on SRA/ENA, do not enter the contrasts.
"""

from __future__ import annotations

import argparse

from expression_common import read_tsv, write_tsv


MANIFEST_FIELDS = (
    "study_id",
    "run_accession",
    "sample_accession",
    "sample_title",
    "scientific_name",
    "library_layout",
    "library_strategy",
    "tissue_class",
    "tissue_source",
    "sampled_side",
    "time_value",
    "time_unit",
    "control_class",
    "scion",
    "rootstock",
    "eligibility",
    "notes",
)
CURATED_CLASSES = {
    "intact",
    "wound",
    "homograft",
    "compatible_heterograft",
    "incompatible_heterograft",
}
SAMPLE_FIELDS = (
    "sample",
    "condition",
    "study_id",
    "species_id",
    "reference",
    "time_value",
    "time_unit",
    "sampled_side",
    "scion",
    "rootstock",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", required=True, help="sra_runs.tsv")
    parser.add_argument("--plan", required=True, help="study_plan.tsv")
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def eligibility(run_status: str, sampling: str) -> str:
    if run_status == "fastq" and sampling in {"union", "flanks"}:
        return "needs_curation"
    if run_status == "fastq" and sampling == "near":
        return "descriptive"
    if run_status in {"not_on_ena", "no_fastq", "lookup_failed"}:
        return "unavailable"
    return "exclude"


def build_manifest(runs: list[dict], plan: list[dict]) -> list[dict]:
    sampling = {row.get("study_id") or "": row.get("sampling") or "" for row in plan}
    notes = {row.get("study_id") or "": row.get("reason") or "" for row in plan}
    rows = []
    for run in runs:
        study_id = run.get("study_id") or ""
        status = run.get("status") or ""
        tissue = sampling.get(study_id, "")
        detail = []
        if run.get("notes"):
            detail.append(run["notes"])
        if not run.get("run_accession") and notes.get(study_id):
            detail.append(notes[study_id])
        rows.append(
            {
                "study_id": study_id,
                "run_accession": run.get("run_accession") or "",
                "sample_accession": run.get("sample_accession") or "",
                "sample_title": run.get("sample_title") or "",
                "scientific_name": run.get("scientific_name") or "",
                "library_layout": run.get("library_layout") or "",
                "library_strategy": run.get("library_strategy") or "",
                "tissue_class": tissue if status == "fastq" else "",
                "tissue_source": "study" if tissue and status == "fastq" else "",
                "sampled_side": "",
                "time_value": "",
                "time_unit": "",
                "control_class": "",
                "scion": "",
                "rootstock": "",
                "eligibility": eligibility(status, tissue),
                "notes": "; ".join(detail),
            }
        )
    return rows


def samples_from_manifest(manifest: list[dict], species_id: str = "") -> list[dict]:
    """Sample sheet for the expression model. Uncurated runs stay unlabeled."""
    samples = []
    for row in manifest:
        run = (row.get("run_accession") or "").strip()
        if not run or row.get("eligibility") not in {"needs_curation", "formal", "descriptive"}:
            continue
        control = (row.get("control_class") or "").strip()
        samples.append(
            {
                "sample": run,
                "condition": control if control in CURATED_CLASSES else "",
                "study_id": row.get("study_id") or "",
                "species_id": species_id,
                "reference": "yes" if control == "intact" else "",
                "time_value": (row.get("time_value") or "").strip(),
                "time_unit": (row.get("time_unit") or "").strip(),
                "sampled_side": (row.get("sampled_side") or "").strip(),
                "scion": (row.get("scion") or "").strip(),
                "rootstock": (row.get("rootstock") or "").strip(),
            }
        )
    return samples


def main() -> None:
    args = parse_args()
    rows = build_manifest(read_tsv(args.runs), read_tsv(args.plan))
    write_tsv(args.out, rows, MANIFEST_FIELDS)
    waiting = sum(1 for row in rows if row["eligibility"] == "needs_curation")
    print(f"[expression_manifest] {len(rows)} samples, {waiting} waiting for control class -> {args.out}")


if __name__ == "__main__":
    main()
