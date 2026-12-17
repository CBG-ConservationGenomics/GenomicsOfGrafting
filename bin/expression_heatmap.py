#!/usr/bin/env python3
"""HTML heatmaps of the characterized genes, one panel per expression experiment.

Color is log2(CPM + 1), scaled within that experiment. CPM uses the whole
count matrix as the library size. A locus absent from the matrix is left
blank rather than drawn as zero.
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

from expression_common import locus_key, read_tsv
from write_summary_pages import esc, mix, page, refresh_report_nav


# 11-stop viridis (0.0..1.0): perceptually uniform and colorblind-safe for
# sequential log2(CPM + 1) expression values.
VIRIDIS: tuple[tuple[int, int, int], ...] = (
    (68, 1, 84),
    (72, 36, 117),
    (65, 68, 135),
    (53, 95, 141),
    (42, 120, 142),
    (33, 145, 140),
    (34, 168, 132),
    (68, 191, 112),
    (122, 209, 81),
    (189, 223, 38),
    (253, 231, 37),
)
_VIRIDIS_CSS = ", ".join(f"rgb({r},{g},{b})" for r, g, b in VIRIDIS)


_EXTRA = f"""
<style>
  table.expr th.sample {{ font-size: 0.72rem; min-width: 4.4rem; }}
  table.expr th.sample small, table.expr th.gene small {{
    display: block; font-weight: 400; color: var(--muted);
    text-transform: none; letter-spacing: 0; font-size: 0.68rem;
  }}
  table.expr th.gene {{ text-align: left; white-space: nowrap; }}
  table.expr td {{ text-align: center; font-variant-numeric: tabular-nums; min-width: 3.2rem; }}
  table.expr td.missing {{ background: #ece8e1; color: #7e776c; }}
  .heat-legend {{
    display: flex; align-items: center; flex-wrap: wrap; gap: 0.5rem 0.75rem;
    margin: 0.5rem 0 0.75rem; font-size: 0.78rem; color: var(--muted);
    font-variant-numeric: tabular-nums;
  }}
  .heat-bar {{
    width: 11rem; height: 0.7rem; border-radius: 3px;
    background: linear-gradient(to right, {_VIRIDIS_CSS});
    border: 1px solid rgba(0, 0, 0, 0.12);
  }}
  .heat-missing {{
    display: inline-flex; align-items: center; gap: 0.35rem; margin-left: 0.5rem;
  }}
  table.expr th.sample a {{ color: inherit; text-decoration: underline dotted; text-underline-offset: 2px; }}
  table.expr th.sample a:hover {{ color: var(--green); }}
  table.expr th.sample small.term {{ color: var(--ink); max-width: 9rem; white-space: normal; }}
  .study-links a {{ margin-right: 0.6rem; }}
  .heat-swatch {{
    display: inline-block; width: 0.95rem; height: 0.95rem; line-height: 0.95rem;
    text-align: center; border-radius: 2px; background: #ece8e1; color: #7e776c;
    border: 1px solid rgba(0, 0, 0, 0.1);
  }}
</style>
"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--plan", default="")
    parser.add_argument("--manifest", default="", help="sample_manifest.tsv: sample titles and curated design per run")
    parser.add_argument("--catalog", default="", help="graft_junction_rnaseq.tsv: study description and accessions")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report-dir", default="", help="Curated report directory; its nav gains an Expression link")
    return parser.parse_args()


def load_counts(path: str) -> tuple[dict[str, dict[str, float]], list[str]]:
    rows = read_tsv(path)
    if not rows:
        return {}, []
    samples = [key for key in rows[0] if key and key not in {"gene_id", "gene", "locus_id"}]
    matrix: dict[str, dict[str, float]] = {}
    for row in rows:
        gene = (row.get("gene_id") or row.get("gene") or row.get("locus_id") or "").strip()
        key = locus_key(gene)
        if not key:
            continue
        bucket = matrix.setdefault(key, {})
        for sample in samples:
            try:
                value = float(row.get(sample) or 0)
            except ValueError:
                value = 0.0
            if value < 0 or math.isnan(value):
                value = 0.0
            bucket[sample] = bucket.get(sample, 0.0) + value
    return matrix, samples


def log2_cpm(count: float, library: float) -> float | None:
    if library <= 0:
        return None
    return math.log2(count / library * 1_000_000 + 1)


def experiments(
    counts: dict[str, dict[str, float]],
    samples: list[str],
    sheet: list[dict],
    targets: list[dict],
    plan: list[dict],
    manifest: list[dict] | None = None,
    catalog: list[dict] | None = None,
) -> list[dict]:
    by_sample = {row.get("sample") or "": row for row in sheet}
    by_run = {(row.get("run_accession") or "").strip(): row for row in (manifest or [])}
    catalog_by = {(row.get("study_id") or "").strip(): row for row in (catalog or [])}
    grouped: dict[tuple[str, str], list[str]] = {}
    for sample in samples:
        meta = by_sample.get(sample, {})
        study = (meta.get("study_id") or "").strip() or "unassigned"
        species_id = (meta.get("species_id") or "").strip()
        grouped.setdefault((study, species_id), []).append(sample)
    plan_by = {row.get("study_id") or "": row for row in plan}
    plan_order = [row.get("study_id") or "" for row in plan if row.get("study_id")]
    order = sorted(
        grouped,
        key=lambda item: (
            plan_order.index(item[0]) if item[0] in plan_order else len(plan_order),
            item[0],
            item[1],
        ),
    )
    panels = []
    for study, species_id in order:
        cols = grouped[(study, species_id)]
        libraries = [sum(row.get(sample, 0.0) for row in counts.values()) for sample in cols]
        genes = []
        for target in targets:
            key = locus_key(target.get("locus_id") or "")
            target_species = (target.get("species_id") or "").strip()
            measured = bool(key) and key in counts
            if species_id:
                if target_species == species_id:
                    genes.append(target)
            elif measured:
                genes.append(target)
        genes.sort(key=lambda target: ((target.get("gene") or "").lower(), target.get("locus_id") or ""))
        info = plan_by.get(study, {})
        study_row = catalog_by.get(study, {})
        accessions = info.get("accessions") or study_row.get("accessions") or ""
        panels.append(
            {
                "study_id": study,
                "species_id": species_id,
                "citation": info.get("citation") or study,
                "sampling": info.get("sampling") or "",
                "samples": cols,
                "meta": [by_sample.get(sample, {}) for sample in cols],
                "runs": [by_run.get(sample, {}) for sample in cols],
                "accessions": [a.strip() for a in re.split(r"[;,\s]+", accessions) if a.strip()],
                "description": "; ".join(
                    part for part in (study_row.get("combinations") or "", study_row.get("timepoints") or "") if part.strip()
                ),
                "libraries": libraries,
                "genes": genes,
            }
        )
    return panels


_RUN_RE = re.compile(r"^[SED]RR\d+$")


def accession_url(accession: str) -> str:
    """NCBI page for a run, BioProject, GEO series, or SRA study accession."""
    token = (accession or "").strip()
    if _RUN_RE.match(token) or re.match(r"^[SED]R[PSX]\d+$", token):
        return f"https://www.ncbi.nlm.nih.gov/sra/{token}"
    if re.match(r"^PRJ[A-Z]{1,2}\d+$", token):
        return f"https://www.ncbi.nlm.nih.gov/bioproject/{token}"
    if re.match(r"^GS[EM]\d+$", token):
        return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={token}"
    if re.match(r"^SAM[NED][A-Z]?\d+$", token):
        return f"https://www.ncbi.nlm.nih.gov/biosample/{token}"
    return ""


def _link(accession: str, text: str = "") -> str:
    url = accession_url(accession)
    label = esc(text or accession)
    if not url:
        return label
    return f'<a href="{esc(url)}" target="_blank" rel="noopener" title="Open {esc(accession)} at NCBI">{label}</a>'


def sample_term(meta: dict, manifest_row: dict) -> str:
    """Short description of one run: curated graft class, time, side, and tissue, else the submitter's title."""
    merged = {**manifest_row, **{k: v for k, v in meta.items() if (v or "").strip()}}
    bits = []
    control = (merged.get("condition") or merged.get("control_class") or "").strip()
    if control:
        bits.append(control.replace("_", " "))
    time_value = (merged.get("time_value") or "").strip()
    if time_value:
        unit = (merged.get("time_unit") or "").strip()
        bits.append(f"{time_value} {unit}".strip())
    side = (merged.get("sampled_side") or "").strip()
    if side and side not in {"union", "junction", "both"}:
        bits.append(side)
    tissue = (merged.get("tissue_class") or "").strip()
    if tissue and len(bits) < 3:
        bits.append(tissue.replace("_", " "))
    if bits:
        return " · ".join(bits)
    return (merged.get("sample_title") or "").strip()


def heat_color(fraction: float) -> tuple[int, int, int]:
    """Interpolate a value in [0, 1] along the viridis palette."""
    t = max(0.0, min(1.0, fraction))
    scaled = t * (len(VIRIDIS) - 1)
    index = int(math.floor(scaled))
    if index >= len(VIRIDIS) - 1:
        return VIRIDIS[-1]
    return mix(VIRIDIS[index], VIRIDIS[index + 1], scaled - index)


def _luminance(rgb: tuple[int, int, int]) -> float:
    def channel(value: int) -> float:
        s = value / 255.0
        return s / 12.92 if s <= 0.04045 else ((s + 0.055) / 1.055) ** 2.4

    return 0.2126 * channel(rgb[0]) + 0.7152 * channel(rgb[1]) + 0.0722 * channel(rgb[2])


def _contrast(l1: float, l2: float) -> float:
    lighter, darker = (l1, l2) if l1 >= l2 else (l2, l1)
    return (lighter + 0.05) / (darker + 0.05)


_DARK_INK = "#111111"
_LIGHT_INK = "#ffffff"
_DARK_LUM = _luminance((17, 17, 17))
_LIGHT_LUM = _luminance((255, 255, 255))


def heat_style(rgb: tuple[int, int, int]) -> str:
    """Background and ink color choosing the higher WCAG contrast against rgb."""
    lum = _luminance(rgb)
    ink = _DARK_INK if _contrast(lum, _DARK_LUM) >= _contrast(lum, _LIGHT_LUM) else _LIGHT_INK
    return f"background:rgb({rgb[0]},{rgb[1]},{rgb[2]});color:{ink}"


def _cell(count: float | None, library: float, low: float, high: float) -> str:
    if count is None or library <= 0:
        return '<td class="missing" title="Not in this count matrix">·</td>'
    value = log2_cpm(count, library)
    if value is None:
        return '<td class="missing" title="Not in this count matrix">·</td>'
    span = high - low
    fraction = 0.5 if span <= 0 else (value - low) / span
    color = heat_color(fraction)
    title = f"log2(CPM+1) {value:.2f}; count {count:.1f}"
    return f'<td class="heat" style="{heat_style(color)}" title="{esc(title)}">{value:.1f}</td>'


def heatmap_html(panel: dict, counts: dict[str, dict[str, float]]) -> str:
    measured = []
    for gene in panel["genes"]:
        key = locus_key(gene.get("locus_id") or "")
        row = counts.get(key)
        if not row:
            continue
        for sample, library in zip(panel["samples"], panel["libraries"]):
            value = log2_cpm(row.get(sample, 0.0), library)
            if value is not None:
                measured.append(value)
    low = min(measured) if measured else 0.0
    high = max(measured) if measured else 1.0
    headers = []
    for sample, meta, run_row in zip(panel["samples"], panel["meta"], panel.get("runs") or [{}] * len(panel["samples"])):
        term = sample_term(meta, run_row)
        title = (run_row.get("sample_title") or "").strip()
        tip = f"{sample}: {title}" if title and title != sample else sample
        short = term if len(term) <= 40 else term[:38] + "…"
        headers.append(
            f'<th class="sample" title="{esc(tip)}">{_link(sample)}'
            f'<small class="term">{esc(short) if short else "&nbsp;"}</small></th>'
        )
    body = []
    for gene in panel["genes"]:
        key = locus_key(gene.get("locus_id") or "")
        row = counts.get(key)
        name = gene.get("gene") or gene.get("locus_id") or key
        locus = gene.get("locus_id") or ""
        cells = []
        for sample, library in zip(panel["samples"], panel["libraries"]):
            count = None if row is None else row.get(sample, 0.0)
            cells.append(_cell(count, library, low, high))
        body.append(
            "<tr>"
            f'<th class="gene" title="{esc(gene.get("Orthogroup") or "")}">{esc(name)}'
            f"<small>{esc(locus)}</small></th>{''.join(cells)}</tr>"
        )
    bits = [panel["study_id"]]
    if panel["species_id"]:
        bits.append(panel["species_id"])
    if panel["sampling"]:
        bits.append(panel["sampling"])
    gene_word = "gene" if len(panel["genes"]) == 1 else "genes"
    sample_word = "sample" if len(panel["samples"]) == 1 else "samples"
    note = " · ".join(bits)
    note += f" · {len(panel['samples'])} {sample_word} · {len(panel['genes'])} {gene_word} of interest"
    note += ". Color is log2(CPM + 1) on a colorblind-safe viridis scale, scaled within this experiment. A dot is a locus that was not in the count matrix."
    legend = (
        '<div class="heat-legend" aria-label="Expression color scale">'
        f"<span>{low:.1f}</span>"
        '<span class="heat-bar" role="img" aria-label="Viridis scale from low purple to high yellow"></span>'
        f"<span>{high:.1f} log2(CPM + 1)</span>"
        '<span class="heat-missing"><span class="heat-swatch" aria-hidden="true">·</span>not in count matrix</span>'
        "</div>"
    )
    table = (
        legend
        + '<div class="scroller"><table class="expr">'
        f"<thead><tr><th>Gene</th>{''.join(headers)}</tr></thead>"
        f"<tbody>{''.join(body)}</tbody></table></div>"
    )
    if not panel["genes"]:
        table = '<p class="note">None of the characterized genes were found in this count matrix.</p>'
    heading = panel["citation"] or panel["study_id"]
    if panel["species_id"]:
        heading = f"{heading} · {panel['species_id']}"
    anchor = panel["study_id"]
    if panel["species_id"]:
        anchor = f"{anchor}-{panel['species_id']}"
    about = ""
    if panel.get("description"):
        about += f'<p class="note"><b>Study:</b> {esc(panel["description"])}</p>'
    links = [_link(acc) for acc in panel.get("accessions") or [] if accession_url(acc)]
    if links:
        about += f'<p class="note study-links"><b>NCBI:</b> {" ".join(links)}</p>'
    return (
        f'<section class="panel" id="{esc(anchor)}">'
        f"<h2>{esc(heading)}</h2>"
        f"{about}"
        f'<p class="note">{esc(note)} Each column header is the SRA run (linked to NCBI) and its graft class, time, '
        f"and side when curated, or the submitter's sample title otherwise.</p>{table}</section>"
    )


def render(counts, samples, sheet, targets, plan, manifest=None, catalog=None) -> str:
    panels = experiments(counts, samples, sheet, targets, plan, manifest, catalog)
    shown = sum(1 for panel in panels if panel["genes"])
    stats = (
        '<section class="stats">'
        f"<div class=\"stat\"><b>{len(panels)}</b><span>Experiments</span></div>"
        f"<div class=\"stat\"><b>{shown}</b><span>With genes of interest</span></div>"
        f"<div class=\"stat\"><b>{len(targets)}</b><span>Characterized genes</span></div>"
        f"<div class=\"stat\"><b>{len(samples)}</b><span>Samples</span></div>"
        "</section>"
    )
    if not panels:
        body = stats + '<section class="panel"><p class="note">No samples were found in the count matrix.</p></section>'
    else:
        body = stats + "".join(heatmap_html(panel, counts) for panel in panels)
    return page(
        "Expression",
        "Expression",
        "Genes of interest in each downloaded experiment. One heatmap per study and species, and the heading names that species. Read counts and mapping rates are on the Read QC page. Spearman neighborhoods are on the Spearman page. WGCNA modules, for a study with enough samples, are on the WGCNA page.",
        "expression",
        _EXTRA + body,
        "log2(CPM + 1) is for display. Differential expression still uses the estimated counts.",
    )


def main() -> None:
    args = parse_args()
    counts, samples = load_counts(args.counts)
    html = render(
        counts,
        samples,
        read_tsv(args.samples),
        read_tsv(args.targets),
        read_tsv(args.plan),
        read_tsv(args.manifest) if args.manifest else [],
        read_tsv(args.catalog) if args.catalog else [],
    )
    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(html)
    if args.report_dir:
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / "expression.html").write_text(html)
        refresh_report_nav(report)
    print(f"[expression_heatmap] {dest}")


if __name__ == "__main__":
    main()
