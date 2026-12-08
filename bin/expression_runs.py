#!/usr/bin/env python3
"""Resolve catalog accessions to ENA FASTQ links and download those runs.

GEO series are followed to their BioProject. SRA, ENA, and DDBJ studies are
read from the ENA run report. NGDC accessions (CRA, PRJCA, OMIX) are recorded
and not downloaded. Runs are deduplicated when a GSE and its PRJNA list the
same SRR.
"""

from __future__ import annotations

import argparse
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

from expression_common import read_tsv, write_tsv


RUN_FIELDS = (
    "study_id",
    "source_accession",
    "run_accession",
    "sample_accession",
    "sample_title",
    "library_strategy",
    "library_layout",
    "scientific_name",
    "fastq_ftp",
    "status",
    "notes",
)
SKIP_STRATEGY = {
    "mirna-seq",
    "ncrna-seq",
    "chip-seq",
    "atac-seq",
    "wgs",
    "wga",
    "amplicon",
    "bisulfite-seq",
}
ENA_FIELDS = (
    "run_accession,sample_accession,sample_title,experiment_accession,library_strategy,"
    "library_layout,library_source,scientific_name,fastq_ftp"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True, help="study_plan.tsv")
    parser.add_argument("--studies", default="", help="Comma-separated study ids. Empty keeps every ready study.")
    parser.add_argument("--out", required=True)
    parser.add_argument("--download-field", default="", help="Semicolon-separated FASTQ URLs to download")
    parser.add_argument("--dest", default="", help="Directory for --download-field")
    return parser.parse_args()


def accession_list(value: str) -> list[str]:
    return [part.strip() for part in (value or "").split(";") if part.strip()]


def wanted_studies(value: str) -> set[str]:
    return {part.strip() for part in (value or "").split(",") if part.strip()}


def https_url(value: str) -> str:
    text = (value or "").strip()
    if text.startswith("ftp://"):
        return "https://" + text[len("ftp://") :]
    if text.startswith("http://"):
        return "https://" + text[len("http://") :]
    if text.startswith("https://"):
        return text
    return "https://" + text


def https_urls(field: str) -> list[str]:
    return [https_url(part) for part in (field or "").split(";") if part.strip()]


def ena_url(accession: str) -> str:
    query = urllib.parse.urlencode(
        {
            "accession": accession,
            "result": "read_run",
            "fields": ENA_FIELDS,
            "format": "tsv",
            "limit": "0",
        }
    )
    return "https://www.ebi.ac.uk/ena/portal/api/filereport?" + query


def geo_url(accession: str) -> str:
    query = urllib.parse.urlencode({"acc": accession, "targ": "self", "form": "text", "view": "quick"})
    return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?" + query


def bioproject_from_geo(text: str) -> str:
    for token in ("PRJNA", "SRP", "ERP", "DRP"):
        start = text.find(token)
        if start < 0:
            continue
        end = start + len(token)
        while end < len(text) and text[end].isdigit():
            end += 1
        if end > start + len(token):
            return text[start:end]
    return ""


def parse_ena_tsv(text: str) -> list[dict]:
    lines = [line for line in (text or "").splitlines() if line.strip()]
    if len(lines) < 2 or "run_accession" not in lines[0]:
        return []
    header = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        cells = line.split("\t")
        row = {header[index]: cells[index] if index < len(cells) else "" for index in range(len(header))}
        if row.get("run_accession"):
            rows.append(row)
    return rows


def on_ena(accession: str) -> bool:
    prefix = accession.split(".", 1)[0]
    return prefix.startswith(
        ("SRR", "ERR", "DRR", "SRX", "ERX", "DRX", "PRJNA", "PRJEB", "PRJDB", "SRP", "ERP", "DRP")
    )


def not_on_ena(accession: str) -> bool:
    return accession.startswith(("CRA", "PRJCA", "OMIX", "GSA"))


def run_status(record: dict) -> tuple[str, str]:
    strategy = (record.get("library_strategy") or "").strip().lower()
    links = https_urls(record.get("fastq_ftp") or "")
    if strategy in SKIP_STRATEGY:
        return "skipped_library", f"library strategy {record.get('library_strategy') or strategy}"
    if not links:
        return "no_fastq", "ENA has this run and no FASTQ link"
    return "fastq", ""


def resolve_accession(accession: str, fetch) -> tuple[list[dict], str]:
    """Return ENA run records and a note. The note is set when nothing was resolved."""
    if not_on_ena(accession):
        return [], "not on SRA or ENA"
    lookup = accession
    if accession.startswith("GSE") or accession.startswith("GDS"):
        project = bioproject_from_geo(fetch(geo_url(accession)))
        if not project:
            return [], "GEO series has no BioProject link"
        lookup = project
    elif accession.startswith(("E-MTAB-", "E-MEXP-")):
        lookup = accession
    elif not on_ena(accession):
        return [], "accession is not an SRA, ENA, DDBJ, or GEO run"
    return parse_ena_tsv(fetch(ena_url(lookup))), ""


def resolve_studies(plan: list[dict], fetch, studies: set[str], pause: float = 0.0) -> list[dict]:
    by_id = {row.get("study_id") or "": row for row in plan}
    chosen = []
    if studies:
        for study_id in sorted(studies):
            row = by_id.get(study_id)
            if row is None:
                chosen.append({"study_id": study_id, "status": "missing", "accessions": "", "reason": "not in the study plan"})
            else:
                chosen.append(row)
    else:
        chosen = [row for row in plan if (row.get("status") or "") == "ready"]
    resolved = []
    seen = set()
    for row in chosen:
        study_id = row.get("study_id") or ""
        status = row.get("status") or ""
        if status != "ready":
            resolved.append(
                {
                    "study_id": study_id,
                    "source_accession": "",
                    "run_accession": "",
                    "sample_accession": "",
                    "library_strategy": "",
                    "library_layout": "",
                    "scientific_name": "",
                    "fastq_ftp": "",
                    "status": "not_ready",
                    "notes": row.get("reason") or status or "not a ready study",
                }
            )
            continue
        accessions = accession_list(row.get("accessions") or "")
        if not accessions:
            resolved.append(
                {
                    "study_id": study_id,
                    "source_accession": "",
                    "run_accession": "",
                    "sample_accession": "",
                    "library_strategy": "",
                    "library_layout": "",
                    "scientific_name": "",
                    "fastq_ftp": "",
                    "status": "no_fastq",
                    "notes": "ready study has no accession",
                }
            )
            continue
        for accession in accessions:
            if pause:
                time.sleep(pause)
            try:
                records, note = resolve_accession(accession, fetch)
            except Exception as exc:
                resolved.append(
                    {
                        "study_id": study_id,
                        "source_accession": accession,
                        "run_accession": "",
                        "sample_accession": "",
                        "library_strategy": "",
                        "library_layout": "",
                        "scientific_name": "",
                        "fastq_ftp": "",
                        "status": "lookup_failed",
                        "notes": str(exc),
                    }
                )
                continue
            if not records:
                resolved.append(
                    {
                        "study_id": study_id,
                        "source_accession": accession,
                        "run_accession": "",
                        "sample_accession": "",
                        "library_strategy": "",
                        "library_layout": "",
                        "scientific_name": "",
                        "fastq_ftp": "",
                        "status": "not_on_ena" if note else "no_fastq",
                        "notes": note or "no runs in the ENA report",
                    }
                )
                continue
            for record in records:
                run_accession = record.get("run_accession") or ""
                key = (study_id, run_accession)
                if key in seen:
                    continue
                seen.add(key)
                state, why = run_status(record)
                resolved.append(
                    {
                        "study_id": study_id,
                        "source_accession": accession,
                        "run_accession": run_accession,
                        "sample_accession": record.get("sample_accession") or "",
                        "sample_title": record.get("sample_title") or "",
                        "library_strategy": record.get("library_strategy") or "",
                        "library_layout": record.get("library_layout") or "",
                        "scientific_name": record.get("scientific_name") or "",
                        "fastq_ftp": ";".join(https_urls(record.get("fastq_ftp") or "")) if state == "fastq" else "",
                        "status": state,
                        "notes": why,
                    }
                )
    return resolved


def fetch(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "grafting-expression"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read().decode("utf-8", "replace")


def download_fastqs(field: str, dest: str) -> None:
    directory = Path(dest)
    directory.mkdir(parents=True, exist_ok=True)
    urls = https_urls(field)
    if not urls:
        raise SystemExit("No FASTQ URL to download")
    for url in urls:
        name = url.rstrip("/").split("/")[-1] or "reads.fastq.gz"
        target = directory / name
        subprocess.run(
            ["curl", "-L", "--fail", "--retry", "5", "--retry-delay", "10", "-o", str(target), url],
            check=True,
        )
    (directory / "download.txt").write_text("\n".join(urls) + "\n")


def main() -> None:
    args = parse_args()
    if args.download_field:
        if not args.dest:
            raise SystemExit("--dest is required with --download-field")
        download_fastqs(args.download_field, args.dest)
        print(f"[expression_runs] downloaded {args.dest}")
        return
    rows = resolve_studies(read_tsv(args.plan), fetch, wanted_studies(args.studies), pause=0.34)
    write_tsv(args.out, rows, RUN_FIELDS)
    fastq = sum(1 for row in rows if row["status"] == "fastq")
    print(f"[expression_runs] {fastq} runs with FASTQ links, {len(rows)} manifest rows -> {args.out}")


if __name__ == "__main__":
    main()
