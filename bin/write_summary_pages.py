#!/usr/bin/env python3
"""Write genome and codon-alignment HTML pages next to the family report."""

from __future__ import annotations

import argparse
import csv
import html
import json
import re
import shutil
from dataclasses import dataclass
from pathlib import Path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--provenance", nargs="*", default=[])
    p.add_argument("--busco", default="")
    p.add_argument("--codon-report", default="")
    p.add_argument("--codon-dir", default="")
    p.add_argument("--families", default="", help="gene_families_of_interest.tsv, for the protein page")
    p.add_argument("--protein-alignments", default="", help="OrthoFinder MultipleSequenceAlignments directory")
    p.add_argument("--interproscan", default="", help="InterProScan TSV; domains are drawn on the alignments")
    p.add_argument("--signalp", default="", help="SignalP table or GFF; signal peptides are drawn on the alignments")
    p.add_argument("--deeptmhmm", default="", help="DeepTMHMM topology table; transmembrane helices are drawn on the alignments")
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def read_tsv(path: str | Path | None) -> list[dict]:
    if not path:
        return []
    file = Path(path)
    if not file.is_file() or file.stat().st_size == 0:
        return []
    lines = [ln for ln in file.read_text(errors="replace").splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines or "\t" not in lines[0]:
        return []
    return list(csv.DictReader(lines, delimiter="\t"))


def num(value: str | None) -> float | None:
    if value is None:
        return None
    text = str(value).strip().replace(",", "")
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def comma(value: float | None, digits: int = 0) -> str:
    if value is None:
        return "—"
    if digits == 0:
        return f"{int(round(value)):,}"
    return f"{value:,.{digits}f}"


def esc(value: object) -> str:
    return html.escape("" if value is None else str(value), quote=True)


def mix(a: tuple[int, int, int], b: tuple[int, int, int], t: float) -> tuple[int, int, int]:
    t = max(0.0, min(1.0, t))
    return tuple(round(a[i] + (b[i] - a[i]) * t) for i in range(3))


def style_for(rgb: tuple[int, int, int], t: float) -> str:
    color = "#f8f1e8" if t > 0.55 else "#1c1915"
    return f"background:rgb({rgb[0]},{rgb[1]},{rgb[2]});color:{color}"


def good_style(pct: float) -> str:
    t = max(0.0, min(1.0, (pct - 55) / 45))
    return style_for(mix((246, 236, 220), (27, 67, 50), t), t)


def bad_style(pct: float) -> str:
    t = max(0.0, min(1.0, pct / 18))
    return style_for(mix((246, 236, 220), (138, 62, 43), t), t)


def load_provenance(paths: list[str]) -> list[dict]:
    rows: list[dict] = []
    for path in paths:
        rows.extend(read_tsv(path))
    return rows


def genome_rows(provenance: list[dict], busco: list[dict]) -> list[dict]:
    by: dict[str, dict] = {}
    for row in provenance:
        sid = (row.get("species_id") or "").strip()
        if not sid:
            continue
        item = by.setdefault(sid, {"id": sid})
        item["taxon"] = row.get("configured_taxon") or item.get("taxon") or ""
        item["proteins"] = num(row.get("n_proteins"))
        item["cds"] = num(row.get("n_cds"))
        item["expected"] = num(row.get("expected_protein_coding"))
        item["source"] = row.get("source") or ""
        item["organism"] = row.get("remote_organism") or ""
        item["warning"] = row.get("warning") or ""
    for row in busco:
        sid = (row.get("species_id") or "").strip()
        if not sid or "complete_pct" not in row:
            continue
        item = by.setdefault(sid, {"id": sid})
        item["busco"] = {
            "lineage": row.get("lineage") or "",
            "complete": num(row.get("complete_pct")),
            "single": num(row.get("single_pct")),
            "duplicated": num(row.get("duplicated_pct")),
            "fragmented": num(row.get("fragmented_pct")),
            "missing": num(row.get("missing_pct")),
            "n_markers": num(row.get("n_markers")),
            "min_complete": num(row.get("min_complete_pct")),
            "pass": (row.get("pass") or "").strip().lower(),
        }
    return [by[sid] for sid in sorted(by)]


def median(values: list[float]) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2


SHELL = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  :root {{
    --ink: #1c1915; --muted: #5e584e; --paper: #f3efe6; --card: #fffdf8;
    --line: #e3dacb; --green: #1b4332; --rust: #8a3e2b; --sand: #f4ecdc;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; color: var(--ink); background: var(--paper);
    font-family: "Avenir Next", "Segoe UI", sans-serif; font-size: 15px; line-height: 1.45;
  }}
  .hero {{ background: var(--green); color: #f6f1e6; padding: 2.2rem 1.5rem 4rem; }}
  .wrap {{ max-width: 1180px; margin: 0 auto; }}
  .kicker {{
    margin: 0 0 0.4rem; letter-spacing: 0.14em; text-transform: uppercase;
    font-size: 0.72rem; opacity: 0.75;
  }}
  h1 {{
    margin: 0; font-family: "Iowan Old Style", Palatino, Georgia, serif;
    font-weight: 500; font-size: 2.4rem; letter-spacing: -0.02em;
  }}
  .lede {{ max-width: 42rem; margin: 0.7rem 0 0; color: #e4efe8; }}
  .nav {{ display: flex; flex-wrap: wrap; gap: 1.1rem; margin: 1.15rem 0 0; }}
  .nav a {{ color: #f6f1e6; text-decoration: none; border-bottom: 1px solid transparent; }}
  .nav a[aria-current="page"] {{ border-bottom-color: #f6f1e6; }}
  .stats {{
    display: grid; grid-template-columns: repeat(4, 1fr); gap: 0.8rem; margin-top: -2.4rem;
  }}
  .stat {{
    background: var(--card); border: 1px solid var(--line); border-radius: 10px;
    padding: 0.9rem 1rem 0.8rem; box-shadow: 0 8px 24px rgba(28, 25, 21, 0.05);
  }}
  .stat b {{
    display: block; font-family: "Iowan Old Style", Palatino, Georgia, serif;
    font-size: 1.7rem; font-weight: 500;
  }}
  .stat span {{ color: var(--muted); font-size: 0.82rem; line-height: 1.3; }}
  .panel {{
    background: var(--card); border: 1px solid var(--line); border-radius: 12px;
    padding: 1rem 1rem 0.6rem; margin-top: 1.1rem;
  }}
  h2 {{ margin: 0.2rem 0 0.35rem; font-size: 1.05rem; }}
  .note {{ color: var(--muted); font-size: 0.86rem; margin: 0 0 0.8rem; }}
  .bar-row {{ display: grid; grid-template-columns: 11rem 1fr auto; gap: 0.7rem; align-items: center; margin: 0.45rem 0; }}
  .bar-name {{ font-weight: 600; }}
  .bar-name small {{ display: block; color: var(--muted); font-weight: 400; }}
  .track {{ background: var(--sand); border-radius: 999px; height: 0.72rem; overflow: hidden; }}
  .fill {{ background: var(--green); height: 100%; border-radius: 999px; }}
  .bar-num {{ font-variant-numeric: tabular-nums; min-width: 5.5rem; text-align: right; }}
  .stack-row {{ display: grid; grid-template-columns: 11rem 1fr auto; gap: 0.7rem; align-items: center; margin: 0.55rem 0; }}
  .stack {{ display: flex; height: 0.85rem; border-radius: 999px; overflow: hidden; background: var(--sand); }}
  .stack i {{ display: block; height: 100%; }}
  .legend-pills {{ display: flex; flex-wrap: wrap; gap: 0.7rem; color: var(--muted); font-size: 0.8rem; margin: 0.2rem 0 0.6rem; }}
  .legend-pills i {{ display: inline-block; width: 0.7rem; height: 0.7rem; border-radius: 2px; margin-right: 0.25rem; vertical-align: -1px; }}
  table {{ width: 100%; border-collapse: collapse; }}
  th, td {{ text-align: left; padding: 0.55rem 0.65rem; vertical-align: top; }}
  th {{
    font-size: 0.75rem; letter-spacing: 0.04em; text-transform: uppercase; color: var(--muted);
    font-weight: 600; border-bottom: 1px solid var(--line); white-space: nowrap;
  }}
  td {{ border-top: 1px solid var(--line); }}
  .heat {{ text-align: center; font-variant-numeric: tabular-nums; border-radius: 6px; min-width: 4.2rem; }}
  .scroller {{ overflow-x: auto; }}
  .badge {{
    display: inline-block; border-radius: 999px; padding: 0.05rem 0.45rem; font-size: 0.75rem;
    background: #e7f3ec; color: var(--green);
  }}
  .badge.fail {{ background: #f3ddd4; color: var(--rust); }}
  .warn {{ color: var(--rust); font-size: 0.8rem; }}
  .aln {{ margin: 0.4rem 0 1.1rem; }}
  .block {{ margin: 0.15rem 0 0.55rem; }}
  .seq, .pos {{
    font-family: ui-monospace, "SF Mono", Menlo, Consolas, monospace;
    font-size: 12.5px; line-height: 1.35; white-space: pre;
  }}
  .pos {{ color: var(--muted); }}
  .lab {{ display: inline-block; width: 16rem; overflow: hidden; text-overflow: ellipsis; vertical-align: bottom; }}
  .seq.ref .lab {{
    font-weight: 700; color: #6d4e09; background: #f4e4bc; border-radius: 4px; padding: 0 0.3rem;
  }}
  .codon {{ margin-right: 0.28em; }}
  .bA, .aaH {{ background: #d7ebdf; color: #1b4332; }}
  .bC, .aaPos {{ background: #d5e4f2; color: #1a3f66; }}
  .bG, .aaP {{ background: #f4e4bc; color: #6d4e09; }}
  .bT, .aaNeg {{ background: #f3ddd4; color: #8a3e2b; }}
  .bN, .aaG {{ background: #ece7df; color: #5e584e; }}
  .bg {{ color: #b7ad9f; }}
  .tick {{ margin-right: 0.45em; }}
  .domrow {{
    font-family: ui-monospace, "SF Mono", Menlo, Consolas, monospace;
    font-size: 12.5px; line-height: 1; white-space: pre;
  }}
  .domrow .lab {{
    font-family: "Avenir Next", "Segoe UI", sans-serif;
    font-size: 11px; color: var(--ink); line-height: 1.2;
  }}
  .domrow .tick, .domrow .codon {{ line-height: 0; }}
  .dom {{ display: inline-block; width: 1ch; height: 0.48em; vertical-align: top; }}
  .dom.on {{ border-radius: 1px; }}
  .track-toggles {{
    position: sticky; top: 0.6rem; z-index: 3;
    display: flex; flex-wrap: wrap; gap: 0.45rem; margin: 1rem 0 0;
    background: var(--paper); padding-bottom: 0.35rem;
  }}
  .track-toggles .note {{ flex-basis: 100%; margin: 0.15rem 0 0; }}
  .domain-toggle {{
    display: inline-flex; align-items: center; gap: 0.45rem;
    background: var(--card); border: 1px solid var(--line); border-radius: 999px;
    padding: 0.4rem 0.85rem;
    box-shadow: 0 6px 18px rgba(28, 25, 21, 0.08);
    font-size: 0.92rem; cursor: pointer;
    transition: border-color 0.12s, background 0.12s;
  }}
  .domain-toggle.is-on {{
    border-color: var(--green); background: #edf4ef;
  }}
  .domain-toggle .track-num {{
    color: var(--muted); font-size: 0.82rem; font-variant-numeric: tabular-nums;
  }}
  [hidden] {{ display: none !important; }}
  body.hide-interpro .kind-interpro,
  body.hide-signal .kind-signal,
  body.hide-transmembrane .kind-transmembrane,
  body.hide-glycan .kind-glycan {{ display: none; }}
  .footer-note {{ color: var(--muted); font-size: 0.82rem; padding: 0.8rem 0 1.6rem; }}
  @media (max-width: 800px) {{
    .stats {{ grid-template-columns: 1fr 1fr; }}
    .bar-row, .stack-row {{ grid-template-columns: 1fr; }}
    h1 {{ font-size: 1.8rem; }}
  }}
</style>
</head>
<body>
<header class="hero">
  <div class="wrap">
    <p class="kicker">GraftingGeneFamilies</p>
    <h1>{heading}</h1>
    <p class="lede">{lede}</p>
    <nav class="nav" aria-label="Summary pages">{nav}</nav>
  </div>
</header>
<main class="wrap">
{body}
<p class="footer-note">{footer}</p>
</main>
</body>
</html>
"""


def nav(active: str) -> str:
    items = [
        ("families", "index.html", "Families"),
        ("genomes", "genomes.html", "Genomes"),
        ("proteins", "protein_alignments.html", "Protein alignments"),
        ("codons", "codon_alignments.html", "Codon alignments"),
        ("structures", "structures.html", "Structures"),
        ("comparisons", "structure_comparisons.html", "Comparisons"),
        ("candidates", "candidates.html", "Candidates"),
        ("qc", "expression_qc.html", "Read QC"),
        ("expression", "expression.html", "Expression"),
        ("timecourse", "timecourse.html", "Time courses"),
        ("network", "network.html", "Spearman"),
        ("wgcna", "wgcna.html", "WGCNA"),
        ("wgcna_compare", "wgcna_compare.html", "WGCNA compare"),
        ("de_heatmap", "de_heatmap.html", "DE heatmap"),
        ("promoters", "promoter_motifs.html", "Promoter motifs"),
        ("regulation", "regulation.html", "Regulation"),
    ]
    parts = []
    for key, href, label in items:
        current = ' aria-current="page"' if key == active else ""
        parts.append(f'<a href="{href}"{current}>{label}</a>')
    return "".join(parts)


_REPORT_NAV = (
    ("structure_comparisons.html", "Comparisons"),
    ("candidates.html", "Candidates"),
    ("expression_qc.html", "Read QC"),
    ("expression.html", "Expression"),
    ("timecourse.html", "Time courses"),
    ("network.html", "Spearman"),
    ("wgcna.html", "WGCNA"),
    ("wgcna_compare.html", "WGCNA compare"),
    ("de_heatmap.html", "DE heatmap"),
    ("promoter_motifs.html", "Promoter motifs"),
    ("regulation.html", "Regulation"),
)


def ensure_report_nav(html: str) -> str:
    """Add Comparisons and Candidates to a report nav that was written earlier."""
    match = re.search(r'<nav class="nav"[^>]*>.*?</nav>', html, flags=re.DOTALL)
    if not match:
        return html
    block = match.group(0)
    missing = [(href, label) for href, label in _REPORT_NAV if f'href="{href}"' not in block]
    if not missing:
        return html
    if "\n" in block:
        extra = "".join(f'\n      <a href="{href}">{label}</a>' for href, label in missing)
        updated = block.replace("</nav>", f"{extra}\n    </nav>", 1)
    else:
        extra = "".join(f'<a href="{href}">{label}</a>' for href, label in missing)
        updated = block.replace("</nav>", f"{extra}</nav>", 1)
    return html[: match.start()] + updated + html[match.end() :]


def refresh_report_nav(directory: Path) -> None:
    if not directory.is_dir():
        return
    for path in sorted(directory.glob("*.html")):
        text = path.read_text(errors="replace")
        updated = ensure_report_nav(text)
        if updated != text:
            path.write_text(updated)


def page(title: str, heading: str, lede: str, active: str, body: str, footer: str) -> str:
    return SHELL.format(
        title=esc(title),
        heading=esc(heading),
        lede=esc(lede),
        nav=nav(active),
        body=body,
        footer=esc(footer),
    )


def cards(items: list[tuple[str, str]]) -> str:
    bits = []
    for value, label in items:
        bits.append(f'<article class="stat"><b>{esc(value)}</b><span>{esc(label)}</span></article>')
    return '<section class="stats">' + "".join(bits) + "</section>"


def heat_cell(pct: float | None, kind: str) -> str:
    if pct is None:
        return '<td class="heat">·</td>'
    style = good_style(pct) if kind == "good" else bad_style(pct)
    return f'<td class="heat" style="{style}">{pct:.1f}</td>'


def stacked_bar(busco: dict) -> str:
    parts = [
        ("single", busco.get("single"), "#1b4332"),
        ("duplicated", busco.get("duplicated"), "#40916c"),
        ("fragmented", busco.get("fragmented"), "#c4a15a"),
        ("missing", busco.get("missing"), "#8a3e2b"),
    ]
    total = sum(p for _n, p, _c in parts if p)
    if not total:
        return '<div class="stack"></div>'
    spans = []
    for name, pct, color in parts:
        if not pct:
            continue
        width = 100.0 * pct / total
        spans.append(
            f'<i title="{esc(name)} {pct:.1f}%" style="width:{width:.2f}%;background:{color}"></i>'
        )
    return '<div class="stack">' + "".join(spans) + "</div>"


def render_genomes(rows: list[dict]) -> str:
    proteins = [row["proteins"] for row in rows if row.get("proteins") is not None]
    cds_vals = [row["cds"] for row in rows if row.get("cds") is not None]
    busco_rows = [row for row in rows if row.get("busco")]
    complete = [row["busco"]["complete"] for row in busco_rows if row["busco"].get("complete") is not None]
    passed = sum(1 for row in busco_rows if row["busco"].get("pass") == "pass")
    threshold = next(
        (row["busco"]["min_complete"] for row in busco_rows if row["busco"].get("min_complete") is not None),
        None,
    )
    card_html = cards(
        [
            (comma(len(rows)), "Genomes"),
            (comma(sum(proteins) if proteins else None), "Proteins"),
            (comma(sum(cds_vals) if cds_vals else None), "CDS sequences"),
            (
                f"{passed} of {len(busco_rows)}" if busco_rows else "—",
                "BUSCO passed",
            ),
        ]
    )
    max_proteins = max(proteins) if proteins else 0
    bars = []
    for row in rows:
        count = row.get("proteins")
        width = 0 if not max_proteins or count is None else 100.0 * count / max_proteins
        extra = []
        if row.get("cds") is not None:
            extra.append(f"{comma(row['cds'])} CDS")
        if row.get("expected") is not None:
            extra.append(f"{comma(row['expected'])} protein-coding in the annotation")
        detail = " · ".join(extra)
        warn = f'<div class="warn">{esc(row["warning"])}</div>' if row.get("warning") else ""
        bars.append(
            f'''<div class="bar-row">
              <div class="bar-name">{esc(row["id"])}<small>{esc(row.get("taxon") or row.get("organism") or "")}</small></div>
              <div><div class="track"><div class="fill" style="width:{width:.1f}%"></div></div>{warn}</div>
              <div class="bar-num">{comma(count)}<small style="display:block;color:#5e584e;font-weight:400">{esc(detail)}</small></div>
            </div>'''
        )
    protein_panel = f'''<section class="panel">
      <h2>Proteins per genome</h2>
      <p class="note">Each bar is the number of sequences in the protein FASTA retrieved for that genome. The CDS count is the nucleotide file staged with it. The annotation count, when the source reported one, is the number of protein-coding genes it claimed.</p>
      {"".join(bars) if bars else '<p class="note">No proteome counts were recorded for this run.</p>'}
    </section>'''

    if busco_rows:
        gate = (
            f" A species passes when complete BUSCOs are at least {comma(threshold, 0)}%."
            if threshold is not None
            else ""
        )
        stacks = []
        heat_rows = []
        table_rows = []
        for row in rows:
            busco = row.get("busco")
            if not busco:
                continue
            stacks.append(
                f'''<div class="stack-row">
                  <div class="bar-name">{esc(row["id"])}<small>{esc(row.get("taxon") or "")}</small></div>
                  {stacked_bar(busco)}
                  <div class="bar-num">{comma(busco.get("complete"), 1)}%</div>
                </div>'''
            )
            heat_rows.append(
                "<tr><td>"
                + esc(row["id"])
                + "</td>"
                + heat_cell(busco.get("complete"), "good")
                + heat_cell(busco.get("single"), "good")
                + heat_cell(busco.get("duplicated"), "bad")
                + heat_cell(busco.get("fragmented"), "bad")
                + heat_cell(busco.get("missing"), "bad")
                + "</tr>"
            )
            status = busco.get("pass") or ""
            badge = ""
            if status == "pass":
                badge = '<span class="badge">Pass</span>'
            elif status == "fail":
                badge = '<span class="badge fail">Fail</span>'
            table_rows.append(
                "<tr><td>"
                + esc(row["id"])
                + "</td><td>"
                + esc(busco.get("lineage") or "")
                + "</td><td>"
                + comma(row.get("proteins"))
                + "</td><td>"
                + comma(busco.get("complete"), 2)
                + "</td><td>"
                + comma(busco.get("single"), 2)
                + "</td><td>"
                + comma(busco.get("duplicated"), 2)
                + "</td><td>"
                + comma(busco.get("fragmented"), 2)
                + "</td><td>"
                + comma(busco.get("missing"), 2)
                + "</td><td>"
                + comma(busco.get("n_markers"))
                + "</td><td>"
                + badge
                + "</td></tr>"
            )
        median_txt = comma(median(complete), 1)
        busco_panel = f'''<section class="panel">
      <h2>BUSCO</h2>
      <p class="note">Protein-mode BUSCO. Complete is single-copy plus duplicated. Median complete is {median_txt}%.{esc(gate)} The stacked bar is the share of markers in each class. In the heatmap, complete and single-copy darken toward green as they rise. Duplicated, fragmented, and missing darken toward brown, scaled so a small percentage is already visible.</p>
      <div class="legend-pills">
        <span><i style="background:#1b4332"></i>Single-copy</span>
        <span><i style="background:#40916c"></i>Duplicated</span>
        <span><i style="background:#c4a15a"></i>Fragmented</span>
        <span><i style="background:#8a3e2b"></i>Missing</span>
      </div>
      {"".join(stacks)}
      <div class="scroller">
        <table>
          <thead><tr>
            <th>Species</th><th>Complete</th><th>Single</th><th>Duplicated</th><th>Fragmented</th><th>Missing</th>
          </tr></thead>
          <tbody>{"".join(heat_rows)}</tbody>
        </table>
      </div>
    </section>
    <section class="panel">
      <h2>Counts</h2>
      <div class="scroller">
        <table>
          <thead><tr>
            <th>Species</th><th>Lineage</th><th>Proteins</th><th>Complete</th><th>Single</th>
            <th>Duplicated</th><th>Fragmented</th><th>Missing</th><th>Markers</th><th>Gate</th>
          </tr></thead>
          <tbody>{"".join(table_rows)}</tbody>
        </table>
      </div>
    </section>'''
    else:
        busco_panel = '''<section class="panel">
      <h2>BUSCO</h2>
      <p class="note">BUSCO was not recorded for this run.</p>
    </section>'''
    return page(
        "Genomes",
        "Genomes",
        "Protein and CDS counts for each genome, and BUSCO completeness where that step ran.",
        "genomes",
        card_html + protein_panel + busco_panel,
        "Darker green in the BUSCO heatmap is a higher complete or single-copy percentage. Darker brown is a higher duplicated, fragmented, or missing percentage.",
    )


def read_fasta(path: Path, nucleotide: bool = True) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    chunks: list[str] = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                records.append((name, clean_seq("".join(chunks), nucleotide)))
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line.strip())
    if name:
        records.append((name, clean_seq("".join(chunks), nucleotide)))
    return records


def clean_seq(seq: str, nucleotide: bool) -> str:
    seq = seq.upper()
    if nucleotide:
        seq = seq.replace("U", "T")
    return seq


def same_sequence(left: str, right: str) -> bool:
    """True when two headers name one protein, including OrthoFinder's underscore form."""
    left = (left or "").strip()
    right = (right or "").strip()
    if not left or not right:
        return False
    if left == right or left.replace("|", "_") == right.replace("|", "_"):
        return True
    tail = left.split("|")[-1]
    other = right.split("|")[-1]
    if tail and tail == other:
        return True
    return right.endswith("|" + tail) or right.endswith("_" + tail) or left.endswith("|" + other) or left.endswith("_" + other)


def candidate_mark(name: str, info: dict | None, seq_ids: dict[str, str] | None) -> tuple[bool, str]:
    """Whether this alignment row is a candidate gene, and the literature name when it is the reference."""
    if not info:
        return False, ""
    names = [name]
    translated = (seq_ids or {}).get(name)
    if translated:
        names.append(translated)
    targets = [info.get("reference") or "", *(info.get("matched") or [])]
    hit = False
    is_reference = False
    for seq_name in names:
        for target in targets:
            if not same_sequence(seq_name, target):
                continue
            hit = True
            if same_sequence(seq_name, info.get("reference") or ""):
                is_reference = True
    gene = (info.get("gene") or "") if is_reference else ""
    return hit, gene


def candidate_index(families_path: str) -> dict[str, dict]:
    """Orthogroup to the candidate protein chosen from the gene list."""
    found: dict[str, dict] = {}
    for row in read_tsv(families_path):
        og = (row.get("Orthogroup") or "").strip()
        if not og or og in found:
            continue
        matched = [item.strip() for item in (row.get("matched_members") or "").split(";") if item.strip()]
        found[og] = {
            "reference": (row.get("reference_id") or row.get("reference_member") or "").strip(),
            "gene": (row.get("reference_gene") or "").strip(),
            "matched": matched,
        }
    return found


def order_candidates(
    records: list[tuple[str, str]],
    info: dict | None,
    seq_ids: dict[str, str] | None,
) -> list[tuple[str, str, bool, str]]:
    marked = []
    rest = []
    for name, seq in records:
        hit, gene = candidate_mark(name, info, seq_ids)
        (marked if hit else rest).append((name, seq, hit, gene))
    return marked + rest


def sequence_row(name: str, body: str, candidate: bool, gene: str) -> str:
    label = short_label(name)
    if candidate and gene:
        label = f"{label}  {gene}"
    row_class = "seq ref" if candidate else "seq"
    lab_class = "lab cand" if candidate else "lab"
    return (
        f'<div class="{row_class}" title="{esc(name)}">'
        f'<span class="{lab_class}">{esc(label)}</span>{body}</div>'
    )


def short_label(seq_id: str) -> str:
    from species_ids import canonical_species

    if "|" in seq_id:
        parts = seq_id.split("|")
        species = canonical_species(parts[0]) or parts[0]
        return f"{species} {parts[-1]}"
    species = canonical_species(seq_id)
    if species and species != seq_id:
        return species
    match = re.match(r"^([A-Za-z0-9]+)_([A-Z][a-z]+)_([a-z]+)_(.+)$", seq_id)
    if match:
        return f"{match.group(1)} {match.group(4)}"
    return seq_id


BASE_CLASS = {"A": "bA", "C": "bC", "G": "bG", "T": "bT", "U": "bT"}


def codon_html(codon: str) -> str:
    letters = []
    for base in codon:
        if base == "-":
            letters.append('<span class="bg">-</span>')
        else:
            cls = BASE_CLASS.get(base, "bN")
            letters.append(f'<span class="{cls}">{esc(base)}</span>')
    return '<span class="codon">' + "".join(letters) + "</span>"


def alignment_blocks(
    records: list[tuple[str, str]],
    width: int = 60,
    domains_for=None,
    info: dict | None = None,
    seq_ids: dict[str, str] | None = None,
) -> str:
    if not records:
        return ""
    ordered = order_candidates(records, info, seq_ids)
    length = max(len(seq) for _name, seq, _hit, _gene in ordered)
    padded = [(name, seq.ljust(length, "-"), hit, gene) for name, seq, hit, gene in ordered]
    blocks = []
    for start in range(0, length, width):
        rows = [
            f'<div class="pos"><span class="lab"></span>{start + 1}</div>'
        ]
        for name, seq, hit, gene in padded:
            chunk = seq[start : start + width]
            codons = [codon_html(chunk[i : i + 3]) for i in range(0, len(chunk), 3)]
            rows.append(sequence_row(name, "".join(codons), hit, gene))
            if domains_for is not None:
                rows.append(domain_rows_html(seq, start, width, 3, domains_for(name), length))
        blocks.append('<div class="block">' + "".join(rows) + "</div>")
    return "".join(blocks)


STATUS_LABEL = {
    "ok": "Written",
    "too_few_sequences": "Too few sequences",
    "alignment_missing": "No protein alignment",
    "unassigned_no_alignment": "Unassigned, no alignment",
}


def find_alignment(codon_dir: Path | None, og: str) -> Path | None:
    if codon_dir is None or not codon_dir.is_dir():
        return None
    for name in (f"{og}.codon.fna", f"{og}.codon.fa", f"{og}.codon.fasta", f"{og}.fna", f"{og}.fa"):
        candidate = codon_dir / name
        if candidate.is_file() and candidate.stat().st_size:
            return candidate
    return None


def render_codons(
    report: list[dict],
    codon_dir: Path | None,
    domain_index: dict[str, list[Domain]] | None = None,
    seq_ids: dict[str, str] | None = None,
    candidates: dict[str, dict] | None = None,
) -> str:
    written = [row for row in report if (row.get("status") or "") == "ok"]
    missing = sum(int(num(row.get("n_missing_cds")) or 0) for row in report)
    unassigned = sum(1 for row in report if (row.get("status") or "").startswith("unassigned"))
    card_html = cards(
        [
            (comma(len(written)), "Alignments written"),
            (comma(len(report)), "Orthogroups"),
            (comma(missing), "Sequences missing CDS"),
            (comma(unassigned), "Unassigned, no alignment"),
        ]
    )
    table_rows = []
    blocks = []
    present: set[str] = set()
    kind_counts: dict[str, int] = {}
    codon_shown = 0
    for row in report:
        og = row.get("Orthogroup") or ""
        status = row.get("status") or ""
        label = STATUS_LABEL.get(status, status or "—")
        table_rows.append(
            "<tr><td><a href=\"#og-"
            + esc(og)
            + "\">"
            + esc(og)
            + "</a></td><td>"
            + comma(num(row.get("n_in_msa")))
            + "</td><td>"
            + comma(num(row.get("n_codon")))
            + "</td><td>"
            + comma(num(row.get("n_missing_cds")))
            + "</td><td>"
            + comma(num(row.get("n_project_fail")))
            + "</td><td>"
            + esc(label)
            + "</td></tr>"
        )
        path = find_alignment(codon_dir, og) if og else None
        if path:
            records = read_fasta(path)
            length = max((len(seq) for _n, seq in records), default=0)
            lookup = None
            legend = ""
            if domain_index:
                lookup = lambda name, index=domain_index, ids=seq_ids or {}: domains_for(name, index, ids)
                legend = domain_legend(records, lookup)
            info = (candidates or {}).get(og)
            note = f"{len(records)} sequences, {comma(length)} nucleotides. Codons are grouped in threes. A, C, G, and T keep their own color, and a gap is a hyphen."
            if info and (info.get("reference") or info.get("matched")):
                note += " The candidate gene is highlighted and listed first."
            found = kinds_on(records, lookup)
            present |= found
            codon_shown += 1
            for kind in found:
                kind_counts[kind] = kind_counts.get(kind, 0) + 1
            if found:
                note += feature_sentence(found) + " The bars use the protein coordinates."
            attr = feature_attr(found)
            blocks.append(
                f'''<section class="panel aln-block" id="og-{esc(og)}" data-features="{esc(attr)}">
                  <h2>{esc(og)}</h2>
                  <p class="note">{note}</p>
                  {legend}
                  <div class="aln">{alignment_blocks(records, domains_for=lookup, info=info, seq_ids=seq_ids)}</div>
                </section>'''
            )
            table_rows[-1] = table_rows[-1].replace("<tr>", f'<tr data-features="{esc(attr)}">', 1)
        elif og:
            blocks.append(
                f'''<section class="panel aln-missing" id="og-{esc(og)}" data-features="">
                  <h2>{esc(og)}</h2>
                  <p class="note">{esc(label)}. No codon alignment was written for this orthogroup.</p>
                </section>'''
            )
            table_rows[-1] = table_rows[-1].replace("<tr>", '<tr data-features="">', 1)
    table = f'''<section class="panel">
      <h2>Codon alignment report</h2>
      <p class="note">Each alignment is the CDS projected onto the OrthoFinder protein alignment. A gap in the protein becomes three gaps in the codon alignment.</p>
      <div class="legend-pills">
        <span><i class="bA"></i>A</span>
        <span><i class="bC"></i>C</span>
        <span><i class="bG"></i>G</span>
        <span><i class="bT"></i>T</span>
        <span><i class="bg" style="background:#f4ecdc"></i>gap</span>
        <span><i style="background:#f4e4bc"></i>Candidate gene</span>
      </div>
      <div class="scroller">
        <table>
          <thead><tr>
            <th>Orthogroup</th><th>In protein MSA</th><th>Codon sequences</th>
            <th>Missing CDS</th><th>Projection failed</th><th>Status</th>
          </tr></thead>
          <tbody>{"".join(table_rows) if table_rows else '<tr><td colspan="6">No codon alignment report was recorded for this run.</td></tr>'}</tbody>
        </table>
      </div>
    </section>'''
    toggle = domain_toggle(present, kind_counts, codon_shown)
    return page(
        "Codon alignments",
        "Codon alignments",
        "CDS sequences projected onto the protein alignments for the selected orthogroups.",
        "codons",
        card_html + toggle + table + "".join(blocks),
        "An unassigned orthogroup has no protein alignment, so there is no codon alignment to show.",
    )


AA_CLASS = {
    "A": "aaH",
    "V": "aaH",
    "I": "aaH",
    "L": "aaH",
    "M": "aaH",
    "F": "aaH",
    "W": "aaH",
    "P": "aaH",
    "S": "aaP",
    "T": "aaP",
    "N": "aaP",
    "Q": "aaP",
    "Y": "aaP",
    "C": "aaP",
    "K": "aaPos",
    "R": "aaPos",
    "H": "aaPos",
    "D": "aaNeg",
    "E": "aaNeg",
    "G": "aaG",
}


def residue_group(chunk: str) -> str:
    letters = []
    for aa in chunk:
        if aa == "-":
            letters.append('<span class="bg">-</span>')
        else:
            letters.append(f'<span class="{AA_CLASS.get(aa, "bN")}">{esc(aa)}</span>')
    return '<span class="tick">' + "".join(letters) + "</span>"


def protein_blocks(
    records: list[tuple[str, str]],
    width: int = 60,
    domains_for=None,
    info: dict | None = None,
    seq_ids: dict[str, str] | None = None,
) -> str:
    if not records:
        return ""
    ordered = order_candidates(records, info, seq_ids)
    length = max(len(seq) for _name, seq, _hit, _gene in ordered)
    padded = [(name, seq.ljust(length, "-"), hit, gene) for name, seq, hit, gene in ordered]
    blocks = []
    for start in range(0, length, width):
        rows = [f'<div class="pos"><span class="lab"></span>{start + 1}</div>']
        for name, seq, hit, gene in padded:
            chunk = seq[start : start + width]
            groups = [residue_group(chunk[i : i + 10]) for i in range(0, len(chunk), 10)]
            rows.append(sequence_row(name, "".join(groups), hit, gene))
            if domains_for is not None:
                rows.append(domain_rows_html(seq, start, width, 10, domains_for(name), length))
        blocks.append('<div class="block">' + "".join(rows) + "</div>")
    return "".join(blocks)


@dataclass(frozen=True)
class Domain:
    accession: str
    label: str
    start: int
    end: int
    kind: str = "interpro"


TRACKS = (
    ("interpro", "InterPro domains"),
    ("signal", "Signal peptides"),
    ("transmembrane", "Transmembrane helices"),
    ("glycan", "N-glycosylation"),
)
_GLYCAN = re.compile(r"N[^P][ST]")


DOMAIN_COLORS = (
    "#2d6a4f",
    "#1d4e89",
    "#9b2226",
    "#bc6c25",
    "#6d597a",
    "#0077b6",
    "#606c38",
    "#9c6644",
    "#3d405b",
    "#c44536",
)


def domain_color(accession: str) -> str:
    total = sum(ord(char) for char in accession)
    return DOMAIN_COLORS[total % len(DOMAIN_COLORS)]


def id_keys(seq_id: str) -> list[str]:
    """Forms of one sequence id. OrthoFinder may rewrite '|' as '_'."""
    seq_id = seq_id.strip()
    if not seq_id:
        return []
    keys = [seq_id, seq_id.replace("|", "_")]
    tail = seq_id.split("|")[-1]
    if tail and tail not in keys:
        keys.append(tail)
    underscored = seq_id.replace("|", "_")
    if underscored not in keys:
        keys.append(underscored)
    parts = underscored.split("_")
    for index in range(1, len(parts)):
        suffix = "_".join(parts[index:])
        if len(suffix) >= 4 and suffix not in keys:
            keys.append(suffix)
    return keys


def parse_interpro(path: str | Path | None) -> dict[str, list[Domain]]:
    """Map every id form of a protein to its InterPro domains.

    Coordinates are 1-based positions on the ungapped protein. Rows that share
    an InterPro accession and overlap are one domain. A signature with no
    InterPro accession is kept under its own accession.
    """
    file = Path(path) if path else None
    if file is None or not file.is_file() or file.stat().st_size == 0:
        return {}
    grouped: dict[str, dict[str, list[Domain]]] = {}
    for line in file.read_text(errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 8 or parts[0] in {"Protein Accession", "protein_id"}:
            continue
        try:
            start, end = int(parts[6]), int(parts[7])
        except ValueError:
            continue
        if start < 1 or end < start:
            continue
        protein = parts[0].strip()
        signature = parts[4].strip() if len(parts) > 4 else ""
        signature_desc = parts[5].strip() if len(parts) > 5 else ""
        interpro = parts[11].strip() if len(parts) > 11 else ""
        interpro_desc = parts[12].strip() if len(parts) > 12 else ""
        if interpro in {"", "-"}:
            accession = signature or signature_desc
            label = signature_desc or signature
        else:
            accession = interpro
            label = interpro_desc or signature_desc or interpro
        if not protein or not accession or not label:
            continue
        grouped.setdefault(protein, {}).setdefault(accession, []).append(
            Domain(accession, label, start, end, "interpro")
        )
    index: dict[str, list[Domain]] = {}
    for protein, by_acc in grouped.items():
        domains: list[Domain] = []
        for accession, hits in by_acc.items():
            hits.sort(key=lambda item: (item.start, item.end))
            current = hits[0]
            for nxt in hits[1:]:
                if nxt.start <= current.end + 1:
                    label = current.label if len(current.label) >= len(nxt.label) else nxt.label
                    current = Domain(accession, label, current.start, max(current.end, nxt.end))
                else:
                    domains.append(current)
                    current = nxt
            domains.append(current)
        domains.sort(key=lambda item: (item.start, item.end, item.label))
        for key in id_keys(protein):
            index.setdefault(key, domains)
    return index


def _index_domains(by_protein: dict[str, list[Domain]]) -> dict[str, list[Domain]]:
    index: dict[str, list[Domain]] = {}
    for protein, domains in by_protein.items():
        cleaned = _merge_domains(domains)
        for key in id_keys(protein):
            index.setdefault(key, cleaned)
    return index


def _merge_domains(domains: list[Domain]) -> list[Domain]:
    groups: dict[tuple[str, str], list[Domain]] = {}
    for domain in domains:
        key = (domain.kind, domain.accession) if domain.kind == "interpro" else (domain.kind, domain.label)
        groups.setdefault(key, []).append(domain)
    merged: list[Domain] = []
    for hits in groups.values():
        hits.sort(key=lambda item: (item.start, item.end))
        current = hits[0]
        for nxt in hits[1:]:
            if nxt.start <= current.end + 1:
                label = current.label if len(current.label) >= len(nxt.label) else nxt.label
                current = Domain(current.accession, label, current.start, max(current.end, nxt.end), current.kind)
            else:
                merged.append(current)
                current = nxt
        merged.append(current)
    merged.sort(key=lambda item: (item.start, item.end, item.kind, item.label))
    return merged


def combine_indexes(*indexes: dict[str, list[Domain]]) -> dict[str, list[Domain]]:
    merged: dict[str, list[Domain]] = {}
    for index in indexes:
        for key, domains in index.items():
            merged[key] = _merge_domains(merged.get(key, []) + list(domains))
    return merged


def _cs_end(text: str) -> int | None:
    match = re.search(r"(\d+)\s*[-–]\s*(\d+)", text)
    if not match:
        return None
    end = int(match.group(1))
    return end if end >= 1 else None


def parse_signalp(path: str | Path | None) -> dict[str, list[Domain]]:
    """Signal peptides from SignalP's table or GFF. The bar covers residues 1 through the cleavage site."""
    file = Path(path) if path else None
    if file is None or not file.is_file() or file.stat().st_size == 0:
        return {}
    lines = [line for line in file.read_text(errors="replace").splitlines() if line.strip() and not line.startswith("##")]
    data = [line for line in lines if not line.startswith("#")]
    if data and _looks_like_gff(data[0]):
        return _signal_gff(data)
    return _signal_table(lines)


def _looks_like_gff(line: str) -> bool:
    parts = line.split("\t")
    if len(parts) < 5:
        return False
    try:
        start, end = int(parts[3]), int(parts[4])
    except ValueError:
        return False
    return end >= start and "signal" in parts[2].lower()


def _signal_gff(lines: list[str]) -> dict[str, list[Domain]]:
    by_protein: dict[str, list[Domain]] = {}
    for line in lines:
        parts = line.split("\t")
        if len(parts) < 5 or "signal" not in parts[2].lower():
            continue
        try:
            start, end = int(parts[3]), int(parts[4])
        except ValueError:
            continue
        if start < 1 or end < start:
            continue
        protein = parts[0].split()[0]
        by_protein.setdefault(protein, []).append(Domain("SignalP", "Signal peptide", start, end, "signal"))
    return _index_domains(by_protein)


def _signal_table(lines: list[str]) -> dict[str, list[Domain]]:
    header: list[str] | None = None
    rows: list[list[str]] = []
    for line in lines:
        raw = line[1:].strip() if line.startswith("#") else line
        if "\t" not in raw:
            continue
        parts = raw.split("\t")
        names = [part.strip().lstrip("#").strip().lower() for part in parts]
        if header is None and ({"id", "prediction", "cs position"} & set(names)):
            header = names
            continue
        rows.append(parts)
    by_protein: dict[str, list[Domain]] = {}
    for parts in rows:
        if header:
            values = {name: (parts[i] if i < len(parts) else "") for i, name in enumerate(header)}
            protein = (values.get("id") or parts[0]).split()[0]
            prediction = (values.get("prediction") or "").strip().lower()
            cleavage = values.get("cs position") or ""
        else:
            protein = parts[0].split()[0]
            prediction = parts[1].strip().lower() if len(parts) > 1 else ""
            cleavage = ""
        if not protein or protein.lower() in {"id", "protein"}:
            continue
        if prediction.startswith("other"):
            continue
        end = _cs_end(cleavage) or _cs_end("\t".join(parts))
        if end is None:
            continue
        if prediction and not (prediction.startswith("sp") or "signal" in prediction) and not cleavage:
            continue
        by_protein.setdefault(protein, []).append(Domain("SignalP", "Signal peptide", 1, end, "signal"))
    return _index_domains(by_protein)


def parse_deeptmhmm(path: str | Path | None) -> dict[str, list[Domain]]:
    """Transmembrane helices, and signal stretches, from a DeepTMHMM topology string."""
    file = Path(path) if path else None
    if file is None or not file.is_file() or file.stat().st_size == 0:
        return {}
    by_protein: dict[str, list[Domain]] = {}
    for line in file.read_text(errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        protein = parts[0].split()[0]
        if protein.lower() in {"id", "protein", "protein_id"}:
            continue
        topology = parts[1].strip() if len(parts) > 1 else ""
        domains = _topology_domains(topology)
        if domains:
            by_protein.setdefault(protein, []).extend(domains)
    return _index_domains(by_protein)


def _topology_domains(topology: str) -> list[Domain]:
    compact = re.sub(r"\s+", "", topology)
    if re.fullmatch(r"[SIOMBPsiombp]+", compact or "") and len(compact) >= 4:
        domains = []
        for match in re.finditer(r"S+", compact, re.IGNORECASE):
            domains.append(Domain("SignalP", "Signal peptide", match.start() + 1, match.end(), "signal"))
        for match in re.finditer(r"M+", compact, re.IGNORECASE):
            domains.append(Domain("TM", "Transmembrane helix", match.start() + 1, match.end(), "transmembrane"))
        return domains
    domains = []
    for match in re.finditer(
        r"(signal(?:\s*peptide)?|tm(?:helix)?|transmembrane)[^\d]{0,16}(\d+)\s*[-:]\s*(\d+)",
        topology,
        re.IGNORECASE,
    ):
        start, end = int(match.group(2)), int(match.group(3))
        if start < 1 or end < start:
            continue
        if match.group(1).lower().startswith("s"):
            domains.append(Domain("SignalP", "Signal peptide", start, end, "signal"))
        else:
            domains.append(Domain("TM", "Transmembrane helix", start, end, "transmembrane"))
    return domains


def glycan_domains(seq: str) -> list[Domain]:
    """N-X-S/T sequons on the ungapped protein. X is any residue except proline."""
    residues = [char for char in seq if char not in "-."]
    return [
        Domain("NXS/T", "N-glycosylation", match.start() + 1, match.end(), "glycan")
        for match in _GLYCAN.finditer("".join(residues).upper())
    ]


def load_sequence_ids(align_dir: Path | None) -> dict[str, str]:
    """OrthoFinder internal id (0_42) to the FASTA accession."""
    mapping: dict[str, str] = {}
    if align_dir is None:
        return mapping
    candidates = [align_dir / "SequenceIDs.txt", align_dir.parent / "SequenceIDs.txt"]
    for path in candidates:
        if not path.is_file():
            continue
        for line in path.read_text(errors="replace").splitlines():
            if ":" not in line:
                continue
            internal, original = line.split(":", 1)
            original = original.strip().split()[0].rstrip(",")
            if internal.strip() and original:
                mapping[internal.strip()] = original
    return mapping


def domains_for(seq_id: str, index: dict[str, list[Domain]], seq_ids: dict[str, str]) -> list[Domain]:
    names = [seq_id]
    translated = seq_ids.get(seq_id)
    if translated:
        names.append(translated)
    seen: set[int] = set()
    for name in names:
        for key in id_keys(name):
            found = index.get(key)
            if found is None or id(found) in seen:
                continue
            seen.add(id(found))
            return found
    return []


def _gap(char: str) -> bool:
    return char in "-."


def column_spans(seq: str, domains: list[Domain], codon: bool) -> list[tuple[int, int, Domain]]:
    """Alignment columns covered by each domain. Columns are 0-based and inclusive."""
    if codon:
        residue_at = []
        for index in range(0, len(seq) - len(seq) % 3, 3):
            if not all(_gap(base) for base in seq[index : index + 3]):
                residue_at.append(index)
    else:
        residue_at = [index for index, aa in enumerate(seq) if not _gap(aa)]
    spans = []
    for domain in domains:
        if domain.start < 1 or domain.start > len(residue_at):
            continue
        last = min(domain.end, len(residue_at))
        start_col = residue_at[domain.start - 1]
        end_col = residue_at[last - 1]
        if codon:
            end_col += 2
        spans.append((start_col, end_col, domain))
    return spans


def _pack_lanes(spans: list[tuple[int, int, Domain]]) -> list[list[tuple[int, int, Domain]]]:
    lanes: list[list[tuple[int, int, Domain]]] = []
    for span in sorted(spans, key=lambda item: (item[0], item[1])):
        placed = False
        for lane in lanes:
            if span[0] > lane[-1][1]:
                lane.append(span)
                placed = True
                break
        if not placed:
            lanes.append([span])
    return lanes


def domain_rows_html(
    seq: str,
    start: int,
    width: int,
    group: int,
    domains: list[Domain],
    aln_len: int,
) -> str:
    spans = column_spans(seq, domains, codon=(group == 3))
    by_kind: dict[str, list[tuple[int, int, Domain]]] = {}
    for span in spans:
        by_kind.setdefault(span[2].kind, []).append(span)
    order = [kind for kind, _label in TRACKS if kind in by_kind]
    order.extend(kind for kind in by_kind if kind not in order)
    rows = []
    wrapper = "codon" if group == 3 else "tick"
    window_end = start + width
    for kind in order:
        rows.extend(_domain_lane_rows(by_kind[kind], start, width, group, aln_len, window_end, wrapper))
    return "".join(rows)


def _domain_lane_rows(spans, start, width, group, aln_len, window_end, wrapper) -> list[str]:
    rows = []
    for lane in _pack_lanes(spans):
        visible = [span for span in lane if span[1] >= start and span[0] < window_end]
        if not visible:
            continue
        labels: list[str] = []
        for _c0, _c1, domain in visible:
            if domain.label not in labels:
                labels.append(domain.label)
        cells_html = []
        for tick in range(0, width, group):
            cells = []
            for offset in range(group):
                col = start + tick + offset
                if col >= aln_len:
                    break
                hit = next((span for span in lane if span[0] <= col <= span[1]), None)
                if hit is None:
                    cells.append('<i class="dom"></i>')
                else:
                    domain = hit[2]
                    title = f"{domain.label} ({domain.accession}) {domain.start}–{domain.end}"
                    cells.append(
                        f'<i class="dom on" style="background:{domain_color(domain.accession)}" title="{esc(title)}"></i>'
                    )
            cells_html.append(f'<span class="{wrapper}">' + "".join(cells) + "</span>")
        label = " · ".join(labels)
        kind = visible[0][2].kind
        rows.append(
            f'<div class="domrow kind-{esc(kind)}" title="{esc(label)}"><span class="lab">{esc(label)}</span>{"".join(cells_html)}</div>'
        )
    return rows


def domain_legend(records: list[tuple[str, str]], domains_for_name) -> str:
    seen: list[Domain] = []
    accessions: set[tuple[str, str]] = set()
    for name, _seq in records:
        for domain in domains_for_name(name):
            key = (domain.kind, domain.accession)
            if key in accessions:
                continue
            accessions.add(key)
            seen.append(domain)
    if not seen:
        return ""
    pills = []
    for domain in seen:
        pills.append(
            f'<span class="kind-{esc(domain.kind)}"><i style="background:{domain_color(domain.accession)}"></i>{esc(domain.label)}</span>'
        )
    return '<div class="legend-pills domain-legend">' + "".join(pills) + "</div>"


_TRACK_SCRIPT = """<script>
(function () {
  var wrap = document.querySelector(".track-toggles");
  if (!wrap) return;
  var boxes = Array.prototype.slice.call(wrap.querySelectorAll('input[data-track]'));
  var note = document.getElementById("track-count");
  var initialTotal = note ? parseInt(note.getAttribute("data-total") || "0", 10) : 0;
  var cached = null;
  var domReady = document.readyState !== "loading";
  var touched = false;

  function selected() {
    var out = [];
    for (var i = 0; i < boxes.length; i += 1) {
      if (boxes[i].checked) out.push(boxes[i].getAttribute("data-track"));
    }
    return out;
  }

  function items() {
    if (domReady && cached) return cached;
    var found = [];
    var rows = document.querySelectorAll("tbody tr[data-features]");
    var blocks = document.querySelectorAll("section.aln-block, section.aln-missing");
    var i, el, raw;
    for (i = 0; i < rows.length; i += 1) {
      el = rows[i];
      raw = (el.getAttribute("data-features") || "").trim();
      found.push({ el: el, has: raw ? raw.split(/\\s+/) : [], isBlock: false });
    }
    for (i = 0; i < blocks.length; i += 1) {
      el = blocks[i];
      raw = (el.getAttribute("data-features") || "").trim();
      found.push({ el: el, has: raw ? raw.split(/\\s+/) : [], isBlock: el.classList.contains("aln-block") });
    }
    if (domReady) cached = found;
    return found;
  }

  function apply() {
    var want = selected();
    var filtering = want.length > 0;
    for (var i = 0; i < boxes.length; i += 1) {
      var box = boxes[i];
      var kind = box.getAttribute("data-track");
      document.body.classList.toggle("hide-" + kind, filtering && want.indexOf(kind) === -1);
      if (box.parentElement) box.parentElement.classList.toggle("is-on", box.checked);
      if (touched || domReady) {
        try { localStorage.setItem("graft-select-" + kind, box.checked ? "1" : "0"); } catch (err) {}
      }
    }
    var list = items();
    var shown = 0;
    var total = 0;
    for (var j = 0; j < list.length; j += 1) {
      var item = list[j];
      var keep = true;
      if (filtering) {
        for (var k = 0; k < want.length; k += 1) {
          if (item.has.indexOf(want[k]) === -1) { keep = false; break; }
        }
      }
      item.el.hidden = !keep;
      item.el.style.display = keep ? "" : "none";
      if (item.isBlock) {
        total += 1;
        if (keep) shown += 1;
      }
    }
    if (!note) return;
    if (!domReady) {
      note.textContent = filtering
        ? "Loading alignments… will filter to " + want.join(" + ") + " once ready."
        : "Showing " + (initialTotal || total) + " of " + (initialTotal || total) + " alignments. Check a feature to keep only the alignments that have it.";
      return;
    }
    if (!filtering) {
      note.textContent = "Showing " + total + " of " + total + " alignments. Check a feature to keep only the alignments that have it.";
    } else if (shown === total) {
      note.textContent = shown + " of " + total + " alignments have the selected features (all alignments match).";
    } else {
      note.textContent = shown + " of " + total + " alignments have the selected features.";
    }
  }

  // Restore saved state immediately (before large alignment blocks finish parsing).
  for (var b = 0; b < boxes.length; b += 1) {
    (function (box) {
      var saved = null;
      try { saved = localStorage.getItem("graft-select-" + box.getAttribute("data-track")); } catch (err) {}
      if (saved === "1") box.checked = true;
      box.addEventListener("change", function () {
        touched = true;
        apply();
      });
    })(boxes[b]);
  }
  apply();

  if (!domReady) {
    document.addEventListener("DOMContentLoaded", function () {
      domReady = true;
      cached = null;
      apply();
    });
  }
})();
</script>"""


def domain_toggle(
    kinds: set[str],
    counts: dict[str, int] | None = None,
    total: int | None = None,
) -> str:
    """Check a feature to keep alignments that have it and to draw that bar."""
    boxes = []
    for kind, label in TRACKS:
        if kind not in kinds:
            continue
        suffix = ""
        if counts is not None and total is not None:
            suffix = f' <span class="track-num">({counts.get(kind, 0)}/{total})</span>'
        boxes.append(
            f'<label class="domain-toggle"><input type="checkbox" data-track="{esc(kind)}"> {esc(label)}{suffix}</label>'
        )
    if not boxes:
        return ""
    if total is not None:
        initial = f"Showing {total} of {total} alignments. Check a feature to keep only the alignments that have it."
        total_attr = f' data-total="{total}"'
    else:
        initial = "Check a feature to keep only the alignments that have it."
        total_attr = ""
    return (
        '<div class="track-toggles">'
        + "".join(boxes)
        + f'<p class="note" id="track-count"{total_attr}>{esc(initial)}</p>'
        + _TRACK_SCRIPT
        + "</div>"
    )


def feature_attr(kinds: set[str]) -> str:
    return " ".join(kind for kind, _label in TRACKS if kind in kinds)


def feature_sentence(kinds: set[str]) -> str:
    labels = [label for kind, label in TRACKS if kind in kinds]
    if not labels:
        return ""
    return " Colored bars are " + ", ".join(labels) + ". Check a feature above to keep only alignments that have it."


def kinds_on(records: list[tuple[str, str]], lookup) -> set[str]:
    found: set[str] = set()
    if lookup is None:
        return found
    for name, _seq in records:
        for domain in lookup(name):
            found.add(domain.kind)
    return found


def find_protein_alignment(align_dir: Path | None, og: str) -> Path | None:
    if align_dir is None or not align_dir.is_dir():
        return None
    preferred = [
        align_dir / f"{og}.fa",
        align_dir / f"{og}.faa",
        align_dir / f"{og}.fasta",
        align_dir / f"{og}.aln",
        align_dir / "MultipleSequenceAlignments" / f"{og}.fa",
    ]
    for candidate in preferred:
        if candidate.is_file() and candidate.stat().st_size and ".codon" not in candidate.name:
            return candidate
    hits = [hit for hit in align_dir.rglob(f"{og}.*") if ".codon" not in hit.name]
    msa_hits = [hit for hit in hits if "MultipleSequenceAlignments" in hit.parts]
    for hit in msa_hits or hits:
        if hit.suffix.lower() in {".fa", ".faa", ".fasta", ".aln"} and hit.stat().st_size:
            return hit
    return None


def glycans_from_alignments(align_dir: Path | None, ogs: list[str]) -> dict[str, list[Domain]]:
    """N-glycosylation sequons read from the protein alignments."""
    by_protein: dict[str, list[Domain]] = {}
    if align_dir is None:
        return {}
    for og in ogs:
        path = find_protein_alignment(align_dir, og)
        if path is None:
            continue
        for name, seq in read_fasta(path, nucleotide=False):
            hits = glycan_domains(seq)
            if hits:
                by_protein.setdefault(name, []).extend(hits)
    return _index_domains(by_protein)


def selected_orthogroups(families_path: str, codon_report: list[dict]) -> list[str]:
    ogs: list[str] = []
    for row in read_tsv(families_path):
        og = (row.get("Orthogroup") or "").strip()
        if og and og not in ogs:
            ogs.append(og)
    for row in codon_report:
        og = (row.get("Orthogroup") or "").strip()
        if og and og not in ogs:
            ogs.append(og)
    return ogs


def render_proteins(
    ogs: list[str],
    align_dir: Path | None,
    domain_index: dict[str, list[Domain]] | None = None,
    seq_ids: dict[str, str] | None = None,
    candidates: dict[str, dict] | None = None,
) -> str:
    shown = 0
    n_seq = 0
    missing = 0
    present: set[str] = set()
    kind_counts: dict[str, int] = {}
    table_rows = []
    blocks = []
    for og in ogs:
        path = find_protein_alignment(align_dir, og)
        if not path:
            missing += 1
            note = "Unassigned genes have no OrthoFinder alignment." if og.startswith("UNASSIGNED_") else "No protein alignment was found."
            table_rows.append(
                f"<tr data-features=\"\"><td><a href=\"#aa-{esc(og)}\">{esc(og)}</a></td><td>—</td><td>—</td><td>{esc(note)}</td></tr>"
            )
            blocks.append(
                f'''<section class="panel aln-missing" id="aa-{esc(og)}" data-features="">
                  <h2>{esc(og)}</h2>
                  <p class="note">{esc(note)}</p>
                </section>'''
            )
            continue
        records = read_fasta(path, nucleotide=False)
        length = max((len(seq) for _name, seq in records), default=0)
        shown += 1
        n_seq += len(records)
        lookup = None
        legend = ""
        if domain_index:
            lookup = lambda name, index=domain_index, ids=seq_ids or {}: domains_for(name, index, ids)
            legend = domain_legend(records, lookup)
        table_rows.append(
            "<tr><td><a href=\"#aa-"
            + esc(og)
            + "\">"
            + esc(og)
            + "</a></td><td>"
            + comma(len(records))
            + "</td><td>"
            + comma(length)
            + "</td><td>Shown</td></tr>"
        )
        info = (candidates or {}).get(og)
        note = (
            f"{len(records)} sequences, {comma(length)} columns. Residues are grouped in tens. "
            "Hydrophobic residues are green, polar residues gold, positive blue, negative rust, and glycine gray."
        )
        if info and (info.get("reference") or info.get("matched")):
            note += " The candidate gene is highlighted and listed first."
        found = kinds_on(records, lookup)
        present |= found
        for kind in found:
            kind_counts[kind] = kind_counts.get(kind, 0) + 1
        if found:
            note += feature_sentence(found)
        attr = feature_attr(found)
        table_rows[-1] = table_rows[-1].replace("<tr>", f'<tr data-features="{esc(attr)}">', 1)
        blocks.append(
            f'''<section class="panel aln-block" id="aa-{esc(og)}" data-features="{esc(attr)}">
              <h2>{esc(og)}</h2>
              <p class="note">{note}</p>
              {legend}
              <div class="aln">{protein_blocks(records, domains_for=lookup, info=info, seq_ids=seq_ids)}</div>
            </section>'''
        )
    card_html = cards(
        [
            (comma(shown), "Alignments shown"),
            (comma(len(ogs)), "Orthogroups"),
            (comma(n_seq), "Sequences"),
            (comma(missing), "Missing alignment"),
        ]
    )
    table = f'''<section class="panel">
      <h2>Protein alignments</h2>
      <p class="note">These are the OrthoFinder amino-acid alignments for the selected orthogroups. The codon page is the same alignment with each residue expanded to nucleotides.</p>
      <div class="legend-pills">
        <span><i class="aaH"></i>Hydrophobic</span>
        <span><i class="aaP"></i>Polar</span>
        <span><i class="aaPos"></i>Positive</span>
        <span><i class="aaNeg"></i>Negative</span>
        <span><i class="aaG"></i>Glycine</span>
        <span><i class="bg" style="background:#f4ecdc"></i>gap</span>
        <span><i style="background:#f4e4bc"></i>Candidate gene</span>
      </div>
      <div class="scroller">
        <table>
          <thead><tr><th>Orthogroup</th><th>Sequences</th><th>Columns</th><th>Status</th></tr></thead>
          <tbody>{"".join(table_rows) if table_rows else '<tr><td colspan="4">No selected orthogroups were available for this page.</td></tr>'}</tbody>
        </table>
      </div>
    </section>'''
    toggle = domain_toggle(present, kind_counts, shown)
    return page(
        "Protein alignments",
        "Protein alignments",
        "Amino-acid alignments of the selected orthogroups.",
        "proteins",
        card_html + toggle + table + "".join(blocks),
        "An unassigned orthogroup has no protein alignment.",
    )


def orthogroup_titles(families_path: str) -> dict[str, str]:
    titles: dict[str, str] = {}
    for row in read_tsv(families_path):
        og = (row.get("Orthogroup") or "").strip()
        title = (row.get("genes_of_interest") or "").strip()
        if og and title and og not in titles:
            titles[og] = title
    return titles


def _gap_identity(seq_a: str, seq_b: str) -> float:
    """Identity over columns where neither sequence is a gap."""
    matches = 0
    compared = 0
    for left, right in zip(seq_a, seq_b):
        if left == "-" or right == "-":
            continue
        compared += 1
        if left.upper() == right.upper():
            matches += 1
    if compared == 0:
        return -1.0
    return 100.0 * matches / compared


def viewer_sequence_ids(
    records: list[tuple[str, str]],
    info: dict,
    seq_ids: dict[str, str],
) -> list[str]:
    """Characterized protein, plus its closest sequence in each other species."""
    from species_ids import canonical_species

    if not records:
        return []
    characterized = ""
    for name, _seq in records:
        if _is_characterized(name, info, seq_ids):
            characterized = name
            break
    if not characterized:
        characterized = records[0][0]
    by_name = dict(records)
    home = canonical_species(characterized)
    best: dict[str, tuple[float, str]] = {}
    for name, seq in records:
        if name == characterized:
            continue
        species = canonical_species(name)
        if not species or species == home:
            continue
        score = _gap_identity(by_name[characterized], seq)
        current = best.get(species)
        if current is None or score > current[0]:
            best[species] = (score, name)
    return [characterized, *[best[species][1] for species in sorted(best)]]


def _is_characterized(name: str, info: dict, seq_ids: dict[str, str]) -> bool:
    reference = (info.get("reference") or "").strip()
    if not reference:
        return False
    names = [name]
    translated = seq_ids.get(name)
    if translated:
        names.append(translated)
    return any(same_sequence(seq_name, reference) for seq_name in names)


def structure_catalog(
    ogs: list[str],
    align_dir: Path | None,
    domain_index: dict[str, list[Domain]],
    seq_ids: dict[str, str],
    titles: dict[str, str],
    candidates: dict | None = None,
) -> dict:
    """Orthogroups, members, and domain ranges for the Mol* page."""
    families = []
    for og in ogs:
        path = find_protein_alignment(align_dir, og)
        info = (candidates or {}).get(og) or {}
        members = []
        if path is not None:
            records = read_fasta(path, nucleotide=False)
            kept = set(viewer_sequence_ids(records, info, seq_ids))
            for name, seq in records:
                if name not in kept:
                    continue
                domains = []
                for domain in domains_for(name, domain_index, seq_ids):
                    domains.append(
                        {
                            "kind": domain.kind,
                            "accession": domain.accession,
                            "label": domain.label,
                            "start": domain.start,
                            "end": domain.end,
                            "color": domain_color(domain.accession),
                        }
                    )
                _hit, gene = candidate_mark(name, info, seq_ids)
                members.append(
                    {
                        "id": name,
                        "label": short_label(name),
                        "gene": gene,
                        "characterized": _is_characterized(name, info, seq_ids),
                        "length": len(seq.replace("-", "").replace(".", "")),
                        "domains": domains,
                    }
                )
        members.sort(key=lambda member: (not member["characterized"], member["label"]))
        families.append({"og": og, "title": titles.get(og, ""), "members": members})
    return {
        "families": families,
        "tracks": [{"kind": kind, "label": label} for kind, label in TRACKS],
    }


_VIEWER_SCRIPT = r"""
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/molstar@5.13.1/build/viewer/molstar.css">
<style>
  .viewer-layout { display: grid; grid-template-columns: 18rem 1fr; gap: 1rem; align-items: start; }
  .viewer-controls label { display: block; margin: 0.35rem 0; font-size: 0.86rem; }
  .viewer-controls select, .viewer-controls input[type="file"] { width: 100%; }
  #molstar { position: relative; height: 72vh; min-height: 520px; background: white; border-radius: 12px; overflow: hidden; }
  .plddt i { display: inline-block; width: 0.7rem; height: 0.7rem; border-radius: 2px; margin-right: 0.25rem; vertical-align: -1px; }
  .member-list { max-height: 16rem; overflow: auto; margin: 0.4rem 0 0.8rem; }
  .viewer-controls label.missing { color: #8a8175; }
  @media (max-width: 800px) { .viewer-layout { grid-template-columns: 1fr; } }
</style>
<section class="panel">
  <div class="viewer-layout">
    <div class="viewer-controls">
      <label>Orthogroup
        <select id="og"></select>
      </label>
      <p class="note" id="member-note">The characterized protein and its closest match in each other species. Check a species to show that model.</p>
      <div class="member-list" id="members"></div>
      <label>Color
        <select id="color-mode">
          <option value="species" selected>Species</option>
          <option value="plddt">pLDDT confidence</option>
          <option value="domains">Functional domains</option>
          <option value="differences">Amino-acid differences</option>
        </select>
      </label>
      <div id="track-boxes"></div>
      <label>Model files
        <input id="model-files" type="file" accept=".pdb,.cif,.ent,.mmcif" multiple>
      </label>
      <label>Or a folder of models
        <input id="model-folder" type="file" webkitdirectory multiple>
      </label>
      <label>Differences table
        <input id="subs-file" type="file" accept=".tsv,.txt">
      </label>
      <p class="note" id="structure-status">Choose the structures folder next to this page, or any AlphaFold PDBs for this orthogroup.</p>
    </div>
    <div>
      <div id="molstar"></div>
      <div class="legend-pills plddt">
        <span><i style="background:#0053d6"></i>Very high (≥90)</span>
        <span><i style="background:#65cbf3"></i>Confident (70–90)</span>
        <span><i style="background:#ffdb13"></i>Low (50–70)</span>
        <span><i style="background:#ff7d45"></i>Very low (&lt;50)</span>
      </div>
      <div class="legend-pills" id="domain-legend"></div>
    </div>
  </div>
</section>
<script type="application/json" id="structure-catalog">__CATALOG__</script>
<script src="https://cdn.jsdelivr.net/npm/molstar@5.13.1/build/viewer/molstar.js"></script>
<script>
const CATALOG = JSON.parse(document.getElementById("structure-catalog").textContent);
const statusEl = document.getElementById("structure-status");
let viewer = null;
let files = [];
let substitutions = [];
let liveUrls = [];

function safeName(value) {
  return String(value || "").replace(/[^A-Za-z0-9._-]+/g, "_");
}
function setStatus(text) { statusEl.textContent = text; }
function hasWebGL() {
  try {
    const canvas = document.createElement("canvas");
    return !!(canvas.getContext("webgl2") || canvas.getContext("webgl"));
  } catch (err) {
    return false;
  }
}
function plddtColor(value) {
  if (value >= 90) return "#0053d6";
  if (value >= 70) return "#65cbf3";
  if (value >= 50) return "#ffdb13";
  return "#ff7d45";
}
function pdbResidueScores(text) {
  const scores = [];
  let last = null;
  for (const line of text.split(/\r?\n/)) {
    if (!line.startsWith("ATOM") && !line.startsWith("HETATM")) continue;
    const atom = line.slice(12, 16).trim();
    if (atom !== "CA") continue;
    const resSeq = parseInt(line.slice(22, 26), 10);
    const bfactor = parseFloat(line.slice(60, 66));
    if (!resSeq || Number.isNaN(bfactor) || resSeq === last) continue;
    last = resSeq;
    scores.push({ pos: resSeq, color: plddtColor(bfactor) });
  }
  return scores;
}
function runsOf(scores) {
  const runs = [];
  for (const item of scores) {
    const prev = runs[runs.length - 1];
    if (prev && prev.color === item.color && item.pos === prev.end + 1) prev.end = item.pos;
    else runs.push({ start: item.pos, end: item.pos, color: item.color });
  }
  return runs;
}
function fileLabel(file) {
  return String((file && (file.webkitRelativePath || file.name)) || "");
}
function containsToken(haystack, token) {
  if (!token) return false;
  const text = String(haystack || "").toLowerCase();
  const needle = String(token).toLowerCase();
  let from = 0;
  while (from <= text.length) {
    const at = text.indexOf(needle, from);
    if (at < 0) return false;
    const next = text.charAt(at + needle.length);
    if (!next || !/[a-z0-9]/i.test(next)) return true;
    from = at + 1;
  }
  return false;
}
function matchTokens(member) {
  const id = String(member.id || "");
  const tokens = [];
  const safe = safeName(id);
  if (safe) tokens.push(safe);
  const parts = id.split("|");
  if (parts.length >= 2) {
    const species = parts[0];
    const rest = safeName(parts.slice(1).join("|"));
    tokens.push(safeName(species + "_clean_" + species + "_" + rest));
    const tail = parts[parts.length - 1];
    if (tail && tail.length >= 6) tokens.push(safeName(tail));
  }
  return tokens;
}
function matchScore(fileName, member) {
  const lower = String(fileName || "").toLowerCase();
  const on = lower.indexOf("__on__");
  const region = on >= 0 ? lower.slice(0, on) : lower;
  let best = 0;
  for (const token of matchTokens(member)) {
    if (token.length < 4 || !containsToken(region, token)) continue;
    if (token.length > best) best = token.length;
  }
  return best;
}
function fileQuality(file) {
  const name = fileLabel(file).toLowerCase();
  const match = name.match(/rank[_-]?0*(\d+)/);
  const rank = match ? parseInt(match[1], 10) : 1;
  const relaxed = name.includes("unrelaxed") ? 1 : 0;
  return rank * 10 + relaxed;
}
function assignFiles(chosen, members) {
  const pending = [];
  for (const member of members) {
    for (const file of chosen) {
      const score = matchScore(fileLabel(file), member);
      if (!score) continue;
      pending.push({ member, file, score, quality: fileQuality(file) });
    }
  }
  pending.sort((a, b) => b.score - a.score || a.quality - b.quality || fileLabel(a.file).localeCompare(fileLabel(b.file)));
  const takenMembers = new Set();
  const takenFiles = new Set();
  const pairs = [];
  for (const item of pending) {
    if (takenMembers.has(item.member.id) || takenFiles.has(item.file)) continue;
    takenMembers.add(item.member.id);
    takenFiles.add(item.file);
    pairs.push(item);
  }
  pairs.sort((a, b) => Number(!!b.member.characterized) - Number(!!a.member.characterized) || a.member.label.localeCompare(b.member.label));
  return pairs;
}
function selectedMembers(family) {
  const boxes = document.querySelectorAll("#members input:checked");
  const ids = new Set(Array.from(boxes).map(box => box.value));
  return family.members.filter(member => ids.has(member.id));
}
function activeTracks() {
  return new Set(Array.from(document.querySelectorAll("[data-structure-track]:checked")).map(box => box.getAttribute("data-structure-track")));
}
function currentFamily() {
  return CATALOG.families.find(family => family.og === document.getElementById("og").value) || null;
}
const SPECIES_COLORS = ["#1b4f72", "#c0392b", "#1e8449", "#b9770e", "#6c3483", "#117a65", "#922b21", "#1a5276"];
let showToken = 0;
function familySubstitutions() {
  const family = currentFamily();
  if (!family) return [];
  return substitutions.filter(row => !row.og || row.og === family.og);
}
function modelFor(member) {
  return files.some(file => matchScore(fileLabel(file), member) > 0);
}
function colorNodes(text, member, mode) {
  if (mode === "species") {
    return [{ kind: "color", params: { color: member.color || SPECIES_COLORS[0], selector: "all" } }];
  }
  if (mode === "domains") {
    const tracks = activeTracks();
    return member.domains.filter(domain => tracks.has(domain.kind)).map(domain => ({
      kind: "color",
      params: {
        color: domain.color,
        selector: { beg_auth_seq_id: domain.start, end_auth_seq_id: domain.end }
      }
    }));
  }
  if (mode === "differences") {
    const positions = new Set();
    for (const row of familySubstitutions()) {
      if (row.reference === member.id && row.ref_pos) positions.add(row.ref_pos);
      if (row.ortholog === member.id && row.orth_pos) positions.add(row.orth_pos);
    }
    return Array.from(positions).sort((a, b) => a - b).map(pos => ({
      kind: "color",
      params: { color: "#9b2226", selector: { auth_seq_id: pos } }
    }));
  }
  return runsOf(pdbResidueScores(text)).map(run => ({
    kind: "color",
    params: {
      color: run.color,
      selector: { beg_auth_seq_id: run.start, end_auth_seq_id: run.end }
    }
  }));
}
function tooltipNodes(member, mode) {
  if (mode !== "domains") return [];
  const tracks = activeTracks();
  return member.domains.filter(domain => tracks.has(domain.kind)).map(domain => ({
    kind: "component",
    params: { selector: { beg_auth_seq_id: domain.start, end_auth_seq_id: domain.end } },
    children: [
      { kind: "tooltip", params: { text: domain.label + " " + domain.accession + " (" + domain.start + "-" + domain.end + ")" } }
    ]
  }));
}
function structureNode(url, fileName, text, member, mode) {
  const lower = fileName.toLowerCase();
  const format = lower.endsWith(".cif") || lower.endsWith(".mmcif") ? "mmcif" : "pdb";
  const colors = colorNodes(text, member, mode);
  if (!colors.length) colors.push({ kind: "color", params: { color: "#c5bfb4", selector: "all" } });
  return {
    kind: "download",
    params: { url },
    children: [{
      kind: "parse",
      params: { format },
      children: [{
        kind: "structure",
        params: { type: "model" },
        children: [
          {
            kind: "component",
            params: { selector: "polymer" },
            children: [{
              kind: "representation",
              params: { type: "cartoon" },
              children: colors
            }]
          },
          ...tooltipNodes(member, mode)
        ]
      }]
    }]
  };
}
async function clearViewer() {
  if (!viewer) return;
  const empty = {
    metadata: { version: "1", timestamp: new Date().toISOString() },
    root: { kind: "root", children: [{ kind: "canvas", params: { background_color: "#f7f4ee" } }] }
  };
  try { await viewer.loadMvsData(JSON.stringify(empty), "mvsj"); } catch (err) { /* keep the status text */ }
}
async function showFamily() {
  const token = ++showToken;
  const family = currentFamily();
  if (!viewer || !family) return;
  const members = selectedMembers(family);
  const pairs = assignFiles(files, members);
  const mode = document.getElementById("color-mode").value;
  const legend = document.getElementById("domain-legend");
  legend.replaceChildren();
  if (!pairs.length) {
    await clearViewer();
    if (token !== showToken) return;
    const checked = members.length;
    setStatus(files.length
      ? (checked
        ? "None of the checked sequences have a model in this folder."
        : "Check the characterized protein and the homologs to draw.")
      : "Choose the structures folder next to this page. It holds the reference models and the fitted orthologs.");
    return;
  }
  pairs.forEach((pair, index) => {
    const color = pair.member.characterized ? SPECIES_COLORS[0] : SPECIES_COLORS[(index % (SPECIES_COLORS.length - 1)) + 1];
    pair.member = Object.assign({}, pair.member, { color });
  });
  const children = [{ kind: "canvas", params: { background_color: "#f7f4ee" } }];
  const urls = [];
  for (const pair of pairs) {
    const text = await pair.file.text();
    if (token !== showToken) return;
    const url = URL.createObjectURL(new Blob([text], { type: "chemical/x-pdb" }));
    urls.push(url);
    children.push(structureNode(url, fileLabel(pair.file), text, pair.member, mode));
  }
  const state = {
    metadata: { version: "1", timestamp: new Date().toISOString(), title: family.og },
    root: { kind: "root", children }
  };
  try {
    await viewer.loadMvsData(JSON.stringify(state), "mvsj");
    if (token !== showToken) {
      for (const url of urls) URL.revokeObjectURL(url);
      return;
    }
    for (const url of liveUrls) URL.revokeObjectURL(url);
    liveUrls = urls;
    const shown = pairs.map(pair => {
      const name = pair.member.label + (pair.member.gene ? " " + pair.member.gene : "");
      return pair.member.characterized ? name + " (characterized)" : name;
    });
    const missing = family.members.filter(member => !modelFor(member)).map(member => member.label);
    const fitted = pairs.some(pair => fileLabel(pair.file).toLowerCase().includes("__on__"));
    let message = "Showing " + shown.join(", ") + ".";
    if (missing.length) message += " No model loaded for " + missing.join(", ") + ".";
    message += fitted
      ? " Fitted models share the characterized protein's frame. Uncheck a species to hide it."
      : " These coordinates are shown as stored. Uncheck a species to hide it.";
    setStatus(message);
  } catch (err) {
    for (const url of urls) URL.revokeObjectURL(url);
    setStatus("Mol* could not draw these models. " + (err && err.message ? err.message : err));
  }
  if (token !== showToken) return;
  if (mode === "species") {
    for (const pair of pairs) {
      const span = document.createElement("span");
      const swatch = document.createElement("i");
      swatch.style.background = pair.member.color;
      const name = pair.member.label + (pair.member.characterized ? " characterized" : "");
      span.append(swatch, document.createTextNode(name));
      legend.append(span);
    }
  } else if (mode === "domains") {
    const seen = new Set();
    for (const pair of pairs) {
      for (const domain of pair.member.domains) {
        const key = domain.accession + domain.label;
        if (seen.has(key)) continue;
        seen.add(key);
        const span = document.createElement("span");
        const swatch = document.createElement("i");
        swatch.style.background = domain.color;
        span.append(swatch, document.createTextNode(domain.label));
        legend.append(span);
      }
    }
  }
}
function fillMembers() {
  const family = currentFamily();
  const box = document.getElementById("members");
  const note = document.getElementById("member-note");
  box.replaceChildren();
  if (!family) return;
  let extras = 0;
  family.members.forEach(member => {
    if (files.length && !modelFor(member)) return;
    const label = document.createElement("label");
    const input = document.createElement("input");
    input.type = "checkbox";
    input.value = member.id;
    if (member.characterized || extras < 7) {
      input.checked = true;
      if (!member.characterized) extras += 1;
    }
    input.addEventListener("change", () => { showFamily(); });
    let text = member.label;
    if (member.gene) text += " " + member.gene;
    if (member.characterized) text += " — characterized";
    label.append(input, document.createTextNode(" " + text));
    box.append(label);
  });
  if (note) {
    note.textContent = files.length
      ? "Only sequences with a model in this folder are listed. Uncheck one to hide it."
      : "The characterized protein and its closest match in each other species. Check a species to show that model.";
  }
}
function readFiles(list) {
  const all = Array.from(list || []);
  files = all.filter(file => /\.(pdb|cif|ent|mmcif)$/i.test(file.name));
  const subs = all.find(file => /substitutions\.tsv$/i.test(fileLabel(file).split("/").pop()));
  fillMembers();
  showFamily();
  if (!subs) return;
  subs.text().then(text => {
    substitutions = parseSubstitutions(text);
    if (document.getElementById("color-mode").value === "differences") showFamily();
  });
}
function parseSubstitutions(text) {
  const lines = text.split(/\r?\n/).filter(line => line.trim());
  if (!lines.length) return [];
  const header = lines[0].split("\t");
  const col = name => header.indexOf(name);
  const rows = [];
  for (const line of lines.slice(1)) {
    const cells = line.split("\t");
    const refPos = parseInt(cells[col("ref_seq_pos")], 10);
    const orthPos = parseInt(cells[col("orth_seq_pos")], 10);
    rows.push({
      og: cells[col("Orthogroup")] || "",
      reference: cells[col("reference_id")] || "",
      ortholog: cells[col("ortholog_id")] || "",
      ref_pos: Number.isNaN(refPos) ? null : refPos,
      orth_pos: Number.isNaN(orthPos) ? null : orthPos
    });
  }
  return rows;
}
function fillTracks() {
  const box = document.getElementById("track-boxes");
  for (const track of CATALOG.tracks) {
    const label = document.createElement("label");
    const input = document.createElement("input");
    input.type = "checkbox";
    input.checked = true;
    input.setAttribute("data-structure-track", track.kind);
    input.addEventListener("change", () => { if (document.getElementById("color-mode").value === "domains") showFamily(); });
    label.append(input, " " + track.label);
    box.append(label);
  }
}
async function boot() {
  const select = document.getElementById("og");
  for (const family of CATALOG.families) {
    const option = document.createElement("option");
    option.value = family.og;
    option.textContent = family.title ? family.og + " — " + family.title : family.og;
    select.append(option);
  }
  fillTracks();
  fillMembers();
  select.addEventListener("change", () => { fillMembers(); showFamily(); });
  document.getElementById("color-mode").addEventListener("change", () => { showFamily(); });
  document.getElementById("model-files").addEventListener("change", event => readFiles(event.target.files));
  document.getElementById("model-folder").addEventListener("change", event => readFiles(event.target.files));
  document.getElementById("subs-file").addEventListener("change", async event => {
    const file = event.target.files && event.target.files[0];
    if (!file) return;
    substitutions = parseSubstitutions(await file.text());
    if (document.getElementById("color-mode").value === "differences") showFamily();
    else setStatus("Loaded " + substitutions.length + " amino-acid differences. Choose that color mode to draw them.");
  });
  if (!hasWebGL()) {
    setStatus("This browser has no WebGL, so Mol* cannot draw structures.");
    return;
  }
  if (!window.molstar || !molstar.Viewer) {
    setStatus("Mol* did not load. Open this page with network access so the viewer script can be fetched.");
    return;
  }
  viewer = await molstar.Viewer.create("molstar", {
    layoutIsExpanded: false,
    layoutShowControls: false,
    layoutShowSequence: true,
    layoutShowLog: false,
    viewportShowExpand: true
  });
  window.showStructureFamily = showFamily;
  window.loadStructureText = async function (name, text) {
    files = [{ name: name, text: async () => text }];
    await showFamily();
    return statusEl.textContent;
  };
}
boot();
</script>
"""


def render_structures(
    ogs: list[str],
    align_dir: Path | None,
    domain_index: dict[str, list[Domain]],
    seq_ids: dict[str, str],
    titles: dict[str, str],
    candidates: dict | None = None,
) -> str:
    catalog = structure_catalog(ogs, align_dir, domain_index, seq_ids, titles, candidates)
    payload = json.dumps(catalog).replace("<", "\\u003c")
    n_members = sum(len(family["members"]) for family in catalog["families"])
    n_domains = sum(len(member["domains"]) for family in catalog["families"] for member in family["members"])
    body = _VIEWER_SCRIPT.replace("__CATALOG__", payload)
    return page(
        "Structures",
        "Structures",
        "AlphaFold models for each orthogroup, drawn with Mol*. pLDDT uses the B-factor written by AlphaFold. Domain ranges are the same InterPro, signal-peptide, transmembrane, and N-glycosylation tracks as the alignment pages.",
        "structures",
        cards(
            [
                (comma(len(catalog["families"])), "Orthogroups"),
                (comma(n_members), "Sequences"),
                (comma(n_domains), "Domain ranges"),
            ]
        )
        + body,
        "The structures folder next to this page holds the characterized protein and the fitted homologs. Check a species to show or hide its model. Mol* is fetched from jsDelivr when the page opens.",
    )


def copy_table(src: str, dest: Path) -> None:
    rows = read_tsv(src)
    if not rows:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dest)


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    provenance = load_provenance(args.provenance)
    busco = read_tsv(args.busco)
    report = read_tsv(args.codon_report)
    codon_dir = Path(args.codon_dir) if args.codon_dir else None
    if codon_dir is not None and not codon_dir.is_dir():
        codon_dir = None
    protein_dir = Path(args.protein_alignments) if args.protein_alignments else None
    if protein_dir is not None and not protein_dir.is_dir():
        protein_dir = None
    ogs = selected_orthogroups(args.families, report)
    rows = genome_rows(provenance, busco)
    domain_index = combine_indexes(
        parse_interpro(args.interproscan),
        parse_signalp(args.signalp),
        parse_deeptmhmm(args.deeptmhmm),
        glycans_from_alignments(protein_dir, ogs),
    )
    seq_ids = load_sequence_ids(protein_dir)
    titles = orthogroup_titles(args.families)
    candidates = candidate_index(args.families)
    (outdir / "genomes.html").write_text(render_genomes(rows))
    (outdir / "protein_alignments.html").write_text(render_proteins(ogs, protein_dir, domain_index, seq_ids, candidates))
    (outdir / "codon_alignments.html").write_text(render_codons(report, codon_dir, domain_index, seq_ids, candidates))
    (outdir / "structures.html").write_text(render_structures(ogs, protein_dir, domain_index, seq_ids, titles, candidates))
    copy_table(args.busco, outdir / "tables" / "busco_summary.tsv")
    copy_table(args.codon_report, outdir / "tables" / "codon_alignment_report.tsv")
    print(f"[write_summary_pages] {len(rows)} genomes, {len(ogs)} protein alignments, {len(report)} codon rows, structures.html → {outdir}")


if __name__ == "__main__":
    main()
