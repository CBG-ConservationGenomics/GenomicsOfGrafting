#!/usr/bin/env python3
"""De novo promoter motifs with MEME, drawn as sequence logos.

prepare: builds promoter FASTA sets, like the co-expression clusters in a
  MEME figure:
    * candidates_<species>: the characterized genes of one species;
    * WGCNA modules that hold a characterized gene: the top-kME genes of
      that module (the candidates are always kept).
  Each promoter is the --upstream window on the transcribed strand, taken
  from the assembly that produced the GFF3. A background of random promoters
  per species is written for fasta-get-markov, so MEME scores motifs
  against promoter composition rather than the set's own composition.

render: reads each set's meme.txt (and optional Tomtom matches against a
  motif database), writes promoter_meme_motifs.tsv and
  promoter_meme_sites.tsv, and draws promoter_motifs.html with one
  information-content logo per motif.

Expression code here avoids numpy, pandas, scipy, and Biopython.
"""

from __future__ import annotations

import argparse
import math
import random
import re
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv
from expression_promoters import (
    MOTIFS,
    assembly_pairs,
    gff_genes,
    read_fasta,
    upstream_sequence,
)
from write_summary_pages import esc, page, refresh_report_nav


UNASSIGNED_MODULES = {"grey", "gray"}
MIN_PROMOTER_BP = 100
MAX_N_FRACTION = 0.5
BACKGROUND_PROMOTERS = 2000
LOGO_COLORS = {"A": "#109648", "C": "#255C99", "G": "#F7B32B", "T": "#D62839"}
SET_FIELDS = (
    "set_id", "label", "kind", "species_id", "study_id", "module", "n_promoters",
    "candidates", "fasta", "background",
)
MOTIF_FIELDS = (
    "set_id", "label", "motif", "alt_id", "width", "sites", "n_promoters", "evalue",
    "consensus", "best_match", "match_name", "match_qvalue", "candidate_genes_with_site",
)
SITE_FIELDS = ("set_id", "motif", "sequence", "gene", "is_candidate", "strand", "start", "pvalue", "site")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    prep = commands.add_parser("prepare")
    prep.add_argument("--targets", required=True)
    prep.add_argument("--genome", nargs="+", required=True)
    prep.add_argument("--gff", nargs="+", required=True)
    prep.add_argument("--modules", default="", help="wgcna_modules.tsv (optional)")
    prep.add_argument("--plan", default="")
    prep.add_argument("--upstream", type=int, default=1500)
    prep.add_argument("--max-seqs", type=int, default=50)
    prep.add_argument("--min-seqs", type=int, default=6)
    prep.add_argument("--max-sets", type=int, default=12)
    prep.add_argument("--out-dir", required=True)

    rend = commands.add_parser("render")
    rend.add_argument("--dir", required=True, help="Directory with sets.tsv and meme_out/<set_id>/meme.txt")
    rend.add_argument("--known", default="", help="promoter_motifs.tsv from SCAN_PROMOTERS (optional)")
    rend.add_argument("--motif-db", default="", help="MEME-format motif database used for Tomtom (names only)")
    rend.add_argument("--out", default="promoter_motifs.html")
    rend.add_argument("--report-dir", default="")
    return parser.parse_args()


# ----------------------------------------------------------------------------
# prepare
# ----------------------------------------------------------------------------


def _usable(sequence: str) -> bool:
    if len(sequence) < MIN_PROMOTER_BP:
        return False
    return sequence.count("N") / len(sequence) <= MAX_N_FRACTION


def _safe(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_") or "set"


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    lines = []
    for name, sequence in records:
        lines.append(f">{name}")
        lines.extend(sequence[i : i + 80] for i in range(0, len(sequence), 80))
    path.write_text("\n".join(lines) + "\n")


def gene_sets(targets: list[dict], modules: list[dict], plan: list[dict], max_seqs: int) -> list[dict]:
    """Candidate sets per species, then WGCNA modules that contain a candidate."""
    cite = {(r.get("study_id") or ""): (r.get("citation") or r.get("study_id") or "") for r in plan}
    names: dict[str, dict[str, str]] = {}
    for row in targets:
        species = (row.get("species_id") or "").strip()
        key = locus_key(row.get("locus_id") or "")
        if species and key:
            names.setdefault(species, {})[key] = (row.get("gene") or row.get("locus_id") or "").strip()
    sets: list[dict] = []
    for species in sorted(names):
        genes = sorted(names[species])
        sets.append(
            {
                "set_id": _safe(f"candidates_{species}"),
                "label": f"Characterized genes · {species}",
                "kind": "candidates",
                "species_id": species,
                "study_id": "",
                "module": "",
                "genes": genes,
                "candidates": {key: names[species][key] for key in genes},
            }
        )
    grouped: dict[tuple[str, str, str], list[dict]] = {}
    for row in modules:
        module = (row.get("module") or "").strip()
        if not module or module in UNASSIGNED_MODULES:
            continue
        key = ((row.get("study_id") or "").strip(), (row.get("species_id") or "").strip(), module)
        grouped.setdefault(key, []).append(row)
    module_sets = []
    for (study, species, module), rows in grouped.items():
        cand_names = names.get(species, {})
        cands = [r for r in rows if locus_key(r.get("gene_id") or "") in cand_names or r.get("is_target") == "yes"]
        if not cands:
            continue

        def kme(row: dict) -> float:
            try:
                return abs(float(row.get("kME") or 0))
            except ValueError:
                return 0.0

        chosen = [locus_key(r.get("gene_id") or "") for r in sorted(cands, key=kme, reverse=True)]
        for row in sorted(rows, key=kme, reverse=True):
            key = locus_key(row.get("gene_id") or "")
            if key and key not in chosen:
                chosen.append(key)
            if len(chosen) >= max_seqs:
                break
        cand_map = {locus_key(r.get("gene_id") or ""): cand_names.get(locus_key(r.get("gene_id") or ""), r.get("gene_id") or "") for r in cands}
        module_sets.append(
            {
                "set_id": _safe(f"{study}_{species}_{module}"),
                "label": f"{cite.get(study, study)} · {species} · WGCNA module {module} (top {len(chosen)} by kME)",
                "kind": "wgcna_module",
                "species_id": species,
                "study_id": study,
                "module": module,
                "genes": chosen[:max_seqs],
                "candidates": cand_map,
            }
        )
    module_sets.sort(key=lambda s: (-len(s["candidates"]), s["set_id"]))
    return sets + module_sets


def prepare(args: argparse.Namespace) -> list[dict]:
    out = Path(args.out_dir)
    (out / "sets").mkdir(parents=True, exist_ok=True)
    targets = read_tsv(args.targets)
    modules = read_tsv(args.modules) if args.modules else []
    plan = read_tsv(args.plan) if args.plan else []
    pairs = {species: (genome, gff) for species, genome, gff in assembly_pairs(args.genome, args.gff) if species}
    candidate_sets = gene_sets(targets, modules, plan, args.max_seqs)
    rows: list[dict] = []
    by_species: dict[str, list[dict]] = {}
    for item in candidate_sets:
        by_species.setdefault(item["species_id"], []).append(item)
    for species, items in sorted(by_species.items()):
        if species not in pairs:
            print(f"[meme] no genome + GFF3 for {species}; its {len(items)} set(s) are skipped", flush=True)
            continue
        genome_path, gff_path = pairs[species]
        genome = read_fasta(genome_path)
        locations = gff_genes(gff_path)
        background_name = f"background_{_safe(species)}.fa"
        unique = sorted(set(locations.values()))
        rng = random.Random(1)
        rng.shuffle(unique)
        bg_records = []
        for loc in unique:
            seq = upstream_sequence(genome, loc, args.upstream)
            if _usable(seq):
                bg_records.append((f"bg{len(bg_records) + 1}", seq))
            if len(bg_records) >= BACKGROUND_PROMOTERS:
                break
        _write_fasta(out / "sets" / background_name, bg_records)
        for item in items:
            records = []
            for key in item["genes"]:
                loc = locations.get(key)
                if loc is None:
                    continue
                seq = upstream_sequence(genome, loc, args.upstream)
                if _usable(seq):
                    records.append((key, seq))
            if len(records) < args.min_seqs:
                print(f"[meme] skip {item['set_id']}: {len(records)} usable promoters (needs {args.min_seqs})", flush=True)
                continue
            fasta = f"{item['set_id']}.fa"
            _write_fasta(out / "sets" / fasta, records)
            rows.append(
                {
                    "set_id": item["set_id"],
                    "label": item["label"],
                    "kind": item["kind"],
                    "species_id": species,
                    "study_id": item["study_id"],
                    "module": item["module"],
                    "n_promoters": str(len(records)),
                    "candidates": ";".join(f"{k}={v}" for k, v in sorted(item["candidates"].items())),
                    "fasta": f"sets/{fasta}",
                    "background": f"sets/{background_name}",
                }
            )
    # Candidate sets always run; module sets fill the remaining slots, most candidates first.
    order = {item["set_id"]: index for index, item in enumerate(candidate_sets)}
    rows.sort(key=lambda row: (row["kind"] != "candidates", order.get(row["set_id"], 0)))
    rows = [row for row in rows if row["kind"] == "candidates"] + [
        row for row in rows if row["kind"] != "candidates"
    ][: max(0, args.max_sets - sum(1 for row in rows if row["kind"] == "candidates"))]
    write_tsv(out / "sets.tsv", rows, SET_FIELDS)
    print(f"[meme] {len(rows)} promoter sets -> {out / 'sets.tsv'}", flush=True)
    return rows


# ----------------------------------------------------------------------------
# MEME / Tomtom parsing
# ----------------------------------------------------------------------------

_MOTIF_HEAD = re.compile(
    r"^MOTIF\s+(\S+)\s+(MEME-\d+)\s+width\s*=\s*(\d+)\s+sites\s*=\s*(\d+).*?E-value\s*=\s*(\S+)", re.I
)


def parse_meme(path: Path) -> list[dict]:
    """Motifs from meme.txt: id, alt id, width, sites, E-value, probability matrix, and sites."""
    if not path.is_file():
        return []
    lines = path.read_text(errors="replace").splitlines()
    motifs: list[dict] = []
    by_alt: dict[str, dict] = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        head = _MOTIF_HEAD.match(line.strip())
        if head:
            motif = {
                "motif": head.group(1),
                "alt_id": head.group(2),
                "width": int(head.group(3)),
                "sites": int(head.group(4)),
                "evalue": head.group(5),
                "matrix": [],
                "site_rows": [],
            }
            motifs.append(motif)
            by_alt[motif["alt_id"]] = motif
            i += 1
            continue
        if "sites sorted by position p-value" in line:
            alt = next((a for a in by_alt if a in line), "")
            motif = by_alt.get(alt)
            i += 1
            while i < len(lines) and not lines[i].startswith("Sequence name"):
                i += 1
            i += 2
            while i < len(lines) and not lines[i].startswith("---"):
                tokens = lines[i].split()
                if motif is not None and len(tokens) >= 4:
                    if tokens[1] in {"+", "-"}:
                        name, strand, start, pvalue, rest = tokens[0], tokens[1], tokens[2], tokens[3], tokens[4:]
                    else:
                        name, strand, start, pvalue, rest = tokens[0], "+", tokens[1], tokens[2], tokens[3:]
                    width = motif["width"]
                    if len(rest) >= 3:
                        site = rest[1]
                    else:
                        site = next((t for t in rest if len(t) == width), rest[-1] if rest else "")
                    motif["site_rows"].append(
                        {"sequence": name, "strand": strand, "start": start, "pvalue": pvalue, "site": site}
                    )
                i += 1
            continue
        if "position-specific probability matrix" in line:
            alt = next((a for a in by_alt if a in line), "")
            motif = by_alt.get(alt)
            while i < len(lines) and not lines[i].startswith("letter-probability matrix"):
                i += 1
            i += 1
            rows = []
            while i < len(lines):
                tokens = lines[i].split()
                if len(tokens) != 4:
                    break
                try:
                    rows.append([float(t) for t in tokens])
                except ValueError:
                    break
                i += 1
            if motif is not None:
                motif["matrix"] = rows
            continue
        i += 1
    return [m for m in motifs if m["matrix"]]


def parse_tomtom(path: Path) -> dict[str, tuple[str, str]]:
    """Best Tomtom target (lowest q-value) per query motif id."""
    best: dict[str, tuple[float, str, str]] = {}
    if not path.is_file():
        return {}
    for row in read_tsv(path):
        query = (row.get("Query_ID") or row.get("#Query_ID") or "").strip()
        target = (row.get("Target_ID") or "").strip()
        if not query or not target:
            continue
        try:
            q = float(row.get("q-value") or 1)
        except ValueError:
            continue
        if query not in best or q < best[query][0]:
            best[query] = (q, target, row.get("q-value") or "")
    return {query: (target, qtext) for query, (_q, target, qtext) in best.items()}


def motif_db_names(path: str) -> dict[str, str]:
    names: dict[str, str] = {}
    if not path or not Path(path).is_file():
        return names
    for line in Path(path).read_text(errors="replace").splitlines():
        if line.startswith("MOTIF"):
            parts = line.split()
            if len(parts) >= 2:
                names[parts[1]] = " ".join(parts[2:]) if len(parts) > 2 else ""
    return names


# ----------------------------------------------------------------------------
# Logo drawing
# ----------------------------------------------------------------------------


def information(matrix: list[list[float]], nsites: int) -> list[list[tuple[str, float]]]:
    """Per position: (letter, height in bits), smallest first, with the small-sample correction."""
    correction = 3.0 / (2.0 * math.log(2) * max(1, nsites))
    columns = []
    for probs in matrix:
        entropy = -sum(p * math.log2(p) for p in probs if p > 0)
        ic = max(0.0, 2.0 - (entropy + correction))
        stack = sorted(zip("ACGT", probs), key=lambda item: item[1])
        columns.append([(letter, p * ic) for letter, p in stack if p * ic > 0.002])
    return columns


def logo_svg(matrix: list[list[float]], nsites: int, title: str = "") -> str:
    """Sequence logo: letter height = probability × information content (bits, 0-2)."""
    columns = information(matrix, nsites)
    col_w, plot_h, left, top, bottom = 26, 120, 34, 8, 22
    width = left + col_w * len(columns) + 8
    height = top + plot_h + bottom
    cap = 0.716  # cap height of a bold sans-serif glyph relative to its font size
    out = [
        f'<svg class="meme-logo" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" '
        f'aria-label="{esc(title or "Sequence logo")}">'
    ]
    for bits in (0, 1, 2):
        y = top + plot_h - bits / 2 * plot_h
        out.append(
            f'<line x1="{left - 4}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="#5e584e"/>'
            f'<text x="{left - 6}" y="{y + 3.5:.1f}" text-anchor="end" font-size="10" fill="#5e584e">{bits}</text>'
        )
    out.append(
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#5e584e"/>'
        f'<text transform="translate(10 {top + plot_h / 2:.0f}) rotate(-90)" text-anchor="middle" font-size="10" '
        'fill="#5e584e">bits</text>'
    )
    for index, stack in enumerate(columns):
        x = left + index * col_w + 1
        base = top + plot_h
        for letter, bits in stack:
            glyph_h = bits / 2.0 * plot_h
            if glyph_h < 0.3:
                continue
            font = 100.0
            sy = glyph_h / (font * cap)
            out.append(
                f'<text x="0" y="0" font-size="{font:.0f}" font-weight="700" fill="{LOGO_COLORS[letter]}" '
                f'textLength="{(col_w - 2):.1f}" lengthAdjust="spacingAndGlyphs" '
                f'transform="translate({x:.1f} {base:.2f}) scale(1 {sy:.4f})">{letter}</text>'
            )
            base -= glyph_h
        out.append(
            f'<text x="{x + (col_w - 2) / 2:.1f}" y="{top + plot_h + 14}" text-anchor="middle" font-size="9" '
            f'fill="#5e584e">{index + 1}</text>'
        )
    out.append("</svg>")
    return "".join(out)


# ----------------------------------------------------------------------------
# render
# ----------------------------------------------------------------------------

_STYLE = """
<style>
  .meme-logo { display: block; max-width: 100%; height: auto; }
  .meme-logo text { font-family: "Helvetica Neue", Arial, sans-serif; }
  .meme-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 0.8rem; }
  .meme-card { background: #fffdf8; border: 1px solid var(--line); border-radius: 10px; padding: 0.6rem 0.75rem; }
  .meme-card h4 { margin: 0 0 0.2rem; font-size: 0.95rem; }
  .meme-card .meta { color: var(--muted); font-size: 0.8rem; margin: 0 0 0.3rem; }
  .meme-card .genes { font-size: 0.8rem; margin: 0.3rem 0 0; }
  .meme-tag { display: inline-block; padding: 0.05rem 0.4rem; border-radius: 999px; background: #f4ecdc; font-size: 0.75rem; margin-right: 0.25rem; }
  .meme-tag.cand { background: #fbe3d3; color: #8a3e2b; font-weight: 600; }
</style>
"""


def _float(value: str, default: float = float("inf")) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def render(directory: Path, known: list[dict], db_names: dict[str, str]) -> tuple[str, list[dict], list[dict]]:
    sets = read_tsv(directory / "sets.tsv")
    motif_rows: list[dict] = []
    site_rows: list[dict] = []
    sections = []
    n_motifs = 0
    for item in sets:
        set_id = item["set_id"]
        cand = dict(part.split("=", 1) for part in (item.get("candidates") or "").split(";") if "=" in part)
        motifs = parse_meme(directory / "meme_out" / set_id / "meme.txt")
        matches = parse_tomtom(directory / "tomtom" / set_id / "tomtom.tsv")
        cards = []
        for motif in motifs:
            seqs = {row["sequence"] for row in motif["site_rows"]}
            cand_hits = sorted({cand[s] for s in seqs if s in cand})
            target, qvalue = matches.get(motif["motif"], ("", ""))
            name = db_names.get(target, "")
            consensus = "".join("ACGT"[max(range(4), key=lambda k: row[k])] for row in motif["matrix"])
            motif_rows.append(
                {
                    "set_id": set_id,
                    "label": item["label"],
                    "motif": motif["motif"],
                    "alt_id": motif["alt_id"],
                    "width": str(motif["width"]),
                    "sites": str(motif["sites"]),
                    "n_promoters": item["n_promoters"],
                    "evalue": motif["evalue"],
                    "consensus": consensus,
                    "best_match": target,
                    "match_name": name,
                    "match_qvalue": qvalue,
                    "candidate_genes_with_site": ";".join(cand_hits),
                }
            )
            for row in motif["site_rows"]:
                site_rows.append(
                    {
                        "set_id": set_id,
                        "motif": motif["motif"],
                        "sequence": row["sequence"],
                        "gene": cand.get(row["sequence"], ""),
                        "is_candidate": "yes" if row["sequence"] in cand else "no",
                        "strand": row["strand"],
                        "start": row["start"],
                        "pvalue": row["pvalue"],
                        "site": row["site"],
                    }
                )
            significant = _float(motif["evalue"]) <= 0.05
            match_html = (
                f'<p class="meta">Best database match: <b>{esc(name or target)}</b>'
                f'{" (" + esc(target) + ")" if name else ""}, q = {esc(qvalue)}</p>'
                if target
                else ""
            )
            genes_html = (
                '<p class="genes">Characterized genes with a site: '
                + "".join(f'<span class="meme-tag cand">{esc(g)}</span>' for g in cand_hits)
                + "</p>"
                if cand_hits
                else '<p class="genes meta">No characterized gene carries a site of this motif.</p>'
            )
            cards.append(
                '<div class="meme-card">'
                f'<h4>{esc(motif["alt_id"])} · {esc(consensus)}</h4>'
                f'<p class="meta">E-value {esc(motif["evalue"])}{"" if significant else " (not significant at 0.05)"} · '
                f'{len(seqs)} of {esc(item["n_promoters"])} promoters · width {motif["width"]}</p>'
                + logo_svg(motif["matrix"], motif["sites"], f"{motif['alt_id']} {consensus}")
                + match_html
                + genes_html
                + "</div>"
            )
            n_motifs += 1
        cand_list = ", ".join(sorted(set(cand.values())))
        body = (
            f'<div class="meme-grid">{"".join(cards)}</div>'
            if cards
            else '<p class="note">MEME found no motif in this set (or the run did not finish).</p>'
        )
        sections.append(
            f'<h3 id="{esc(set_id)}">{esc(item["label"])}</h3>'
            f'<p class="note">{esc(item["n_promoters"])} promoters · {esc(item["species_id"])} · '
            f"characterized genes: {esc(cand_list or '—')}</p>{body}"
        )
    known_html = ""
    if known:
        counts: dict[tuple[str, str], int] = {}
        genes: dict[str, set[str]] = {}
        for row in known:
            key = (row.get("species_id") or "", row.get("motif") or "")
            counts[key] = counts.get(key, 0) + 1
            genes.setdefault(f"{key[0]}|{key[1]}", set()).add(row.get("gene") or row.get("locus_id") or "")
        rows = "".join(
            f"<tr><td>{esc(sp)}</td><td>{esc(m)}</td><td>{esc(dict(MOTIFS).get(m, ''))}</td>"
            f'<td class="num">{n}</td><td>{esc(", ".join(sorted(genes[f"{sp}|{m}"])))}</td></tr>'
            for (sp, m), n in sorted(counts.items())
        )
        known_html = (
            '<section class="panel"><h2>Known plant promoter elements</h2>'
            '<p class="note">Exact matches on both strands of the same upstream window (promoter_motifs.tsv).</p>'
            '<div class="scroller"><table><thead><tr><th>Species</th><th>Element</th><th>Sequence</th>'
            f'<th class="num">Promoters</th><th>Characterized genes</th></tr></thead><tbody>{rows}</tbody></table></div></section>'
        )
    stats = (
        '<section class="stats">'
        f'<article class="stat"><b>{len(sets)}</b><span>Promoter sets</span></article>'
        f'<article class="stat"><b>{n_motifs}</b><span>MEME motifs</span></article>'
        f'<article class="stat"><b>{sum(1 for r in motif_rows if _float(r["evalue"]) <= 0.05)}</b><span>E-value ≤ 0.05</span></article>'
        f'<article class="stat"><b>{sum(1 for r in motif_rows if r["best_match"])}</b><span>With a database match</span></article>'
        "</section>"
    )
    intro = (
        '<section class="panel"><h2>De novo promoter motifs (MEME)</h2>'
        '<p class="note">Each set is the upstream promoter window of a group of genes: the characterized genes of one '
        "species, or the highest-kME genes of a WGCNA module that contains a characterized gene. MEME searches both "
        "strands (zoops: zero or one site per promoter) against a second-order background built from random promoters "
        "of the same species. Letter height is probability × information content (bits, maximum 2). "
        "Tables: promoter_meme_motifs.tsv and promoter_meme_sites.tsv.</p>"
        + ("".join(sections) if sections else '<p class="note">No promoter set had enough usable promoters for MEME.</p>')
        + "</section>"
    )
    html = page(
        "Promoter motifs",
        "Promoter motifs",
        "De novo motifs from MEME in the promoters of the characterized genes and their co-expression modules, "
        "with the known plant promoter elements.",
        "promoters",
        _STYLE + stats + intro + known_html,
        "A motif shared by co-expressed promoters suggests, but does not prove, a common regulator.",
    )
    return html, motif_rows, site_rows


def main() -> None:
    args = parse_args()
    if args.command == "prepare":
        prepare(args)
        return
    directory = Path(args.dir)
    known = read_tsv(args.known) if args.known else []
    html, motif_rows, site_rows = render(directory, known, motif_db_names(args.motif_db))
    write_tsv(directory / "promoter_meme_motifs.tsv", motif_rows, MOTIF_FIELDS)
    write_tsv(directory / "promoter_meme_sites.tsv", site_rows, SITE_FIELDS)
    dest = directory / args.out
    dest.write_text(html)
    if args.report_dir:
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / args.out).write_text(html)
        refresh_report_nav(report)
    print(f"[meme] {len(motif_rows)} motifs -> {dest}", flush=True)


if __name__ == "__main__":
    main()
