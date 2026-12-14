#!/usr/bin/env python3
"""Report page that shows the MultiQC report inside the shared navigation.

The curated copy gets its own multiqc_report.html beside it. Nextflow
publishes 14_expression only after the task succeeds, so a page that pointed
there could be written while its report never arrived.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from write_summary_pages import esc, page, refresh_report_nav


LOCAL_IFRAME = "multiqc_report.html"
CURATED_IFRAME = "multiqc_report.html"

_EXTRA = """
<style>
  .wrap { max-width: 1400px; }
  iframe.mqc {
    width: 100%; height: 85vh; border: 1px solid var(--line); border-radius: 12px; background: #fff;
  }
</style>
"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--iframe", default=LOCAL_IFRAME)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report-dir", default="", help="Curated report directory; its nav gains a Read QC link")
    return parser.parse_args()


def render(iframe: str) -> str:
    src = iframe or LOCAL_IFRAME
    body = (
        _EXTRA
        + '<section class="panel">'
        + f'<iframe class="mqc" src="{esc(src)}" title="MultiQC report"></iframe>'
        + f'<p class="note"><a href="{esc(src)}">Open the MultiQC report directly</a>. '
        + "Per-sample FastQC pages are in 14_expression/fastqc.</p>"
        + "</section>"
    )
    return page(
        "Read QC",
        "Read QC",
        "FastQC on the downloaded reads, and STAR and featureCounts when those reads were quantified. MultiQC draws the sample table.",
        "qc",
        body,
        "Mapping rate is STAR's percent of uniquely mapped reads against the genome of each partner. "
        "Assigned reads are the uniquely mapped reads featureCounts placed on a gene.",
    )


def main() -> None:
    args = parse_args()
    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(render(args.iframe))
    if args.report_dir:
        source = dest.parent / (args.iframe or LOCAL_IFRAME)
        if not source.is_file():
            raise SystemExit(f"MultiQC report not found: {source}")
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, report / CURATED_IFRAME)
        (report / "expression_qc.html").write_text(render(CURATED_IFRAME))
        refresh_report_nav(report)
    print(f"[expression_qc_page] {dest}")


if __name__ == "__main__":
    main()
