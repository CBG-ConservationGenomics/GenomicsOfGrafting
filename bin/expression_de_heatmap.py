#!/usr/bin/env python3
"""Heatmap of DESeq2 log2 fold changes for the characterized genes.

One panel per species: rows are the characterized loci of that species grouped
by orthogroup, columns are the contrasts tested in that species (condition
relative to its control inside one study). Color is log2 fold change on a
diverging blue-white-red scale; the adjusted p-value is printed under it and
significant cells are outlined.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

from expression_common import locus_key, read_tsv
from expression_heatmap import heat_style
from write_summary_pages import esc, mix, page, refresh_report_nav

# ColorBrewer RdBu ends with a near-white center; colorblind-safe.
DOWN = (33, 102, 172)
MID = (247, 247, 247)
UP = (178, 24, 43)
ALPHA = 0.05

_EXTRA = f"""
<style>
  table.deheat {{ border-collapse: separate; border-spacing: 2px; }}
  table.deheat th.contrast {{ font-size: 0.72rem; min-width: 5rem; vertical-align: bottom; }}
  table.deheat th small {{ display: block; font-weight: 400; color: var(--muted); text-transform: none; letter-spacing: 0; font-size: 0.68rem; }}
  table.deheat th.gene {{ text-align: left; white-space: nowrap; }}
  table.deheat th.og {{ text-align: left; font-size: 0.72rem; color: var(--muted); background: transparent; padding-top: 0.6rem; }}
  table.deheat td {{ text-align: center; font-variant-numeric: tabular-nums; min-width: 4.6rem; padding: 0.3rem 0.25rem; border-radius: 3px; }}
  table.deheat td b {{ display: block; font-size: 0.85rem; }}
  table.deheat td small {{ display: block; font-size: 0.66rem; opacity: 0.9; }}
  table.deheat td.sig {{ outline: 2px solid #111; outline-offset: -2px; }}
  table.deheat td.missing {{ background: #ece8e1; color: #7e776c; }}
  table.deheat td.filtered {{ background: repeating-linear-gradient(45deg, #f4f1ec, #f4f1ec 4px, #e4dfd6 4px, #e4dfd6 8px); color: #5e584e; }}
  .de-legend {{ display: flex; align-items: center; flex-wrap: wrap; gap: 0.5rem 0.9rem; margin: 0.5rem 0 1rem; font-size: 0.78rem; color: var(--muted); }}
  .de-bar {{ width: 12rem; height: 0.7rem; border-radius: 3px; border: 1px solid rgba(0,0,0,0.12);
    background: linear-gradient(to right, rgb{DOWN}, rgb{MID}, rgb{UP}); }}
  .de-swatch {{ display: inline-block; width: 1rem; height: 0.8rem; border-radius: 2px; vertical-align: middle; margin-right: 0.25rem; }}
</style>
"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--de", required=True, help="de_results.tsv from DIFFERENTIAL_EXPRESSION")
    parser.add_argument("--targets", required=True)
    parser.add_argument("--out", default="de_heatmap.html")
    parser.add_argument("--report-dir", default=None)
    return parser.parse_args()


def _float(value: str | None) -> float | None:
    try:
        number = float(value or "")
    except ValueError:
        return None
    return None if math.isnan(number) else number


def de_color(lfc: float, limit: float) -> tuple[int, int, int]:
    t = max(-1.0, min(1.0, lfc / limit)) if limit else 0.0
    return mix(MID, UP, t) if t >= 0 else mix(MID, DOWN, -t)


def color_limit(values: list[float]) -> float:
    """Symmetric scale: the 95th percentile of |log2FC|, at least 1, rounded up."""
    magnitudes = sorted(abs(v) for v in values)
    if not magnitudes:
        return 1.0
    p95 = magnitudes[min(len(magnitudes) - 1, int(0.95 * (len(magnitudes) - 1) + 0.5))]
    return float(max(1, math.ceil(p95)))


def _p(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.1e}" if value < 0.001 else f"{value:.3f}"


def gene_rows(targets: list[dict]) -> dict[str, list[dict]]:
    """Characterized loci per species: locus, display name, orthogroup."""
    by_species: dict[str, dict[str, dict]] = defaultdict(dict)
    for target in targets:
        species = target.get("species_id") or ""
        locus = (target.get("locus_id") or "").strip()
        if not species or not locus:
            continue
        row = by_species[species].setdefault(
            locus_key(locus), {"locus": locus, "names": [], "orthogroup": target.get("Orthogroup") or ""}
        )
        name = (target.get("gene") or "").strip()
        if name and name not in row["names"]:
            row["names"].append(name)
    return {
        species: sorted(rows.values(), key=lambda r: (r["orthogroup"] or "~", ", ".join(r["names"]) or r["locus"]))
        for species, rows in by_species.items()
    }


def contrast_columns(de: list[dict]) -> dict[str, list[dict]]:
    columns: dict[str, dict[tuple[str, str], dict]] = defaultdict(dict)
    for row in de:
        key = (row.get("study_id") or "", row.get("contrast") or "")
        columns[row.get("species_id") or ""].setdefault(
            key,
            {
                "key": key,
                "study": key[0],
                "contrast": key[1],
                "reference": row.get("reference") or "",
                "condition": row.get("condition") or "",
                "n_reference": row.get("n_reference") or "",
                "n_condition": row.get("n_condition") or "",
            },
        )
    return {species: sorted(cols.values(), key=lambda c: c["key"]) for species, cols in columns.items()}


def _cell(result: dict | None, limit: float, column: dict) -> str:
    if result is None:
        return '<td class="missing" title="Not in the DESeq2 results for this study (no reads or not in the count matrix)">–</td>'
    lfc = _float(result.get("log2_fold_change"))
    padj = _float(result.get("padj"))
    pvalue = _float(result.get("pvalue"))
    vs = f'{column["condition"]} vs {column["reference"]}'
    if lfc is None:
        return f'<td class="missing" title="{esc(vs)}: DESeq2 gave no estimate">–</td>'
    title = f"{vs}: log2FC {lfc:.2f}, p {_p(pvalue) or 'NA'}, padj {_p(padj) or 'filtered'}"
    if padj is None:
        return f'<td class="filtered" title="{esc(title)} (removed by independent filtering or as an outlier)"><b>{lfc:.2f}</b><small>filtered</small></td>'
    cls = ' class="sig"' if padj < ALPHA else ""
    return f'<td{cls} style="{heat_style(de_color(lfc, limit))}" title="{esc(title)}"><b>{lfc:.2f}</b><small>{_p(padj)}</small></td>'


def panel_html(species: str, genes: list[dict], columns: list[dict], results: dict, limit: float) -> str:
    head = "".join(
        f'<th class="contrast" title="{esc(c["contrast"])}">{esc(c["condition"])}'
        f'<small>vs {esc(c["reference"])}</small><small>{esc(c["study"])} · n={esc(c["n_condition"])}/{esc(c["n_reference"])}</small></th>'
        for c in columns
    )
    body = []
    current = None
    n_sig = 0
    for gene in genes:
        if gene["orthogroup"] != current:
            current = gene["orthogroup"]
            body.append(f'<tr><th class="og" colspan="{len(columns) + 1}">{esc(current or "No orthogroup")}</th></tr>')
        label = ", ".join(gene["names"]) or gene["locus"]
        cells = []
        for column in columns:
            result = results.get((species, column["key"], locus_key(gene["locus"])))
            cells.append(_cell(result, limit, column))
            padj = _float(result.get("padj")) if result else None
            n_sig += 1 if padj is not None and padj < ALPHA else 0
        body.append(f'<tr><th class="gene">{esc(label)}<small>{esc(gene["locus"])}</small></th>{"".join(cells)}</tr>')
    return (
        f'<section class="panel"><h2>{esc(species)}</h2>'
        f'<p class="note">{len(genes)} characterized genes × {len(columns)} contrasts · {n_sig} cells with padj &lt; {ALPHA}</p>'
        f'<div class="scroller"><table class="deheat"><thead><tr><th class="gene">Gene</th>{head}</tr></thead>'
        f'<tbody>{"".join(body)}</tbody></table></div></section>'
    )


def render(de: list[dict], targets: list[dict]) -> str:
    genes = gene_rows(targets)
    columns = contrast_columns(de)
    results = {}
    for row in de:
        key = (row.get("species_id") or "", (row.get("study_id") or "", row.get("contrast") or ""))
        for value in (row.get("locus_id"), row.get("gene_id")):
            if value:
                results.setdefault((key[0], key[1], locus_key(value)), row)
    values = [v for v in (_float(r.get("log2_fold_change")) for r in de) if v is not None]
    limit = color_limit(values)
    legend = (
        f'<div class="de-legend"><span>log2 fold change</span><span>−{limit:g}</span><span class="de-bar"></span><span>+{limit:g}</span>'
        f'<span>blue = lower than control, red = higher; values beyond ±{limit:g} use the end color</span>'
        f'<span><span class="de-swatch" style="outline:2px solid #111;outline-offset:-2px;background:#fff"></span>padj &lt; {ALPHA}</span>'
        f'<span><span class="de-swatch" style="background:repeating-linear-gradient(45deg,#f4f1ec,#f4f1ec 3px,#e4dfd6 3px,#e4dfd6 6px)"></span>filtered by DESeq2</span>'
        f'<span><span class="de-swatch" style="background:#ece8e1"></span>not measured</span></div>'
    )
    panels = [
        panel_html(species, genes.get(species, []), columns[species], results, limit)
        for species in sorted(columns)
        if genes.get(species) and columns[species]
    ]
    if not panels:
        body = '<section class="panel"><p class="note">No DESeq2 contrast has results for a characterized gene yet. Contrasts need a control class and two samples on each side.</p></section>'
    else:
        body = legend + "".join(panels)
    lede = (
        "DESeq2 log2 fold change of each characterized gene, condition relative to its control within one study. "
        "The number under each value is the Benjamini-Hochberg adjusted p-value over all genes tested in that contrast. "
        "Hover a cell for the raw p-value."
    )
    footer = "Source: 14_expression/de_results.tsv (DESeq2 Wald test, ~ condition per study and species)."
    return page("DE heatmap", "Differential expression of characterized genes", lede, "de_heatmap", _EXTRA + body, footer)


def main() -> None:
    args = parse_args()
    html = render(read_tsv(args.de), read_tsv(args.targets))
    Path(args.out).write_text(html)
    if args.report_dir:
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / Path(args.out).name).write_text(html)
        refresh_report_nav(report)
    print(f"[de_heatmap] wrote {args.out}")


if __name__ == "__main__":
    main()
