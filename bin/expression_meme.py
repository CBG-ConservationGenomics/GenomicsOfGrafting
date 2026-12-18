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
KNOWN_FIELDS = (
    "set_id", "element", "family", "sequence", "targets_with", "n_targets",
    "background_with", "n_background", "fold", "pvalue",
)
# Transcription-factor family that binds each named element, shown like HOMER's "Name(family)".
ELEMENT_FAMILY = {"AuxRE": "ARF", "W-box": "WRKY", "G-box": "bZIP/bHLH", "GCC-box": "AP2/ERF"}
MAX_DB_MATCHES = 3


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


def parse_tomtom_all(path: Path, limit: int = MAX_DB_MATCHES) -> dict[str, list[dict]]:
    """Top Tomtom targets per query motif, lowest q-value first."""
    found: dict[str, list[dict]] = {}
    if not path.is_file():
        return {}
    for row in read_tsv(path):
        query = (row.get("Query_ID") or row.get("#Query_ID") or "").strip()
        target = (row.get("Target_ID") or "").strip()
        if not query or not target:
            continue
        q = _float(row.get("q-value") or "", 1.0)
        found.setdefault(query, []).append(
            {"target": target, "q": q, "qtext": row.get("q-value") or "", "orientation": (row.get("Orientation") or "+").strip()}
        )
    return {query: sorted(rows, key=lambda r: r["q"])[:limit] for query, rows in found.items()}


def motif_db(path: str) -> dict[str, dict]:
    """MEME-format motif database: id -> name, letter-probability matrix, nsites."""
    motifs: dict[str, dict] = {}
    if not path or not Path(path).is_file():
        return motifs
    current = None
    reading = 0
    for line in Path(path).read_text(errors="replace").splitlines():
        if line.startswith("MOTIF"):
            parts = line.split()
            current = {"name": " ".join(parts[2:]), "matrix": [], "nsites": 20} if len(parts) >= 2 else None
            if current is not None:
                motifs[parts[1]] = current
            reading = 0
            continue
        if current is None:
            continue
        if line.startswith("letter-probability matrix"):
            width = re.search(r"w=\s*(\d+)", line)
            nsites = re.search(r"nsites=\s*([\d.]+)", line)
            reading = int(width.group(1)) if width else 0
            if nsites:
                current["nsites"] = max(1, int(float(nsites.group(1))))
            continue
        if reading:
            values = line.split()
            try:
                probs = [float(v) for v in values[:4]]
            except ValueError:
                reading = 0
                continue
            if len(probs) == 4:
                current["matrix"].append(probs)
                reading -= 1
    return motifs


def reverse_complement_matrix(matrix: list[list[float]]) -> list[list[float]]:
    return [row[::-1] for row in reversed(matrix)]


def consensus_matrix(sequence: str) -> list[list[float]]:
    return [[1.0 if base == letter else 0.0 for letter in "ACGT"] for base in sequence.upper()]


def _log_choose(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_greater(a: int, b: int, c: int, d: int) -> float:
    """One-sided Fisher exact p that targets (a with, b without) are enriched over background (c, d)."""
    row1, col1, total = a + b, a + c, a + b + c + d
    if total == 0 or row1 == 0 or col1 == 0:
        return 1.0
    denom = _log_choose(total, row1)
    terms = [
        _log_choose(col1, k) + _log_choose(total - col1, row1 - k) - denom
        for k in range(a, min(row1, col1) + 1)
    ]
    peak = max(terms)
    return min(1.0, math.exp(peak) * sum(math.exp(t - peak) for t in terms))


def element_enrichment(targets: dict[str, str], background: dict[str, str]) -> list[dict]:
    """Promoters that carry each named element on either strand, targets against background."""
    rows = []
    for name, motif in MOTIFS:
        rc = motif.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        hit = lambda seq: motif in seq or rc in seq  # noqa: E731
        a = sum(1 for seq in targets.values() if hit(seq))
        c = sum(1 for seq in background.values() if hit(seq))
        n_t, n_b = len(targets), len(background)
        frac_t = a / n_t if n_t else 0.0
        frac_b = c / n_b if n_b else 0.0
        rows.append(
            {
                "element": name,
                "family": ELEMENT_FAMILY.get(name, ""),
                "sequence": motif,
                "targets_with": a,
                "n_targets": n_t,
                "background_with": c,
                "n_background": n_b,
                "fold": f"{frac_t / frac_b:.2f}" if frac_b else "",
                "pvalue": f"{fisher_greater(a, n_t - a, c, n_b - c):.3g}" if n_t and n_b else "",
            }
        )
    return rows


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


def logo_svg(matrix: list[list[float]], nsites: int, title: str = "", compact: bool = False) -> str:
    """Sequence logo: letter height = probability × information content (bits, 0-2).

    compact draws only the letters, for named known-motif figures.
    """
    columns = information(matrix, nsites)
    if compact:
        col_w, plot_h, left, top, bottom = 16, 44, 1, 1, 1
    else:
        col_w, plot_h, left, top, bottom = 26, 120, 34, 8, 22
    width = left + col_w * len(columns) + (1 if compact else 8)
    height = top + plot_h + bottom
    cap = 0.716  # cap height of a bold sans-serif glyph relative to its font size
    out = [
        f'<svg class="{"mini-logo" if compact else "meme-logo"}" viewBox="0 0 {width} {height}" width="{width}" '
        f'height="{height}" role="img" aria-label="{esc(title or "Sequence logo")}">'
    ]
    for bits in (() if compact else (0, 1, 2)):
        y = top + plot_h - bits / 2 * plot_h
        out.append(
            f'<line x1="{left - 4}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="#5e584e"/>'
            f'<text x="{left - 6}" y="{y + 3.5:.1f}" text-anchor="end" font-size="10" fill="#5e584e">{bits}</text>'
        )
    if not compact:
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
        if not compact:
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
  .mini-logo { display: block; height: 46px; width: auto; }
  .mini-logo text { font-family: "Helvetica Neue", Arial, sans-serif; }
  .db-matches { display: flex; flex-wrap: wrap; gap: 0.6rem 1rem; margin: 0.45rem 0 0.2rem; }
  .db-logo { margin: 0; }
  .db-logo figcaption { font-size: 0.82rem; border-bottom: 1px solid #8f887c; padding-bottom: 0.15rem; margin-bottom: 0.25rem; white-space: nowrap; }
  .db-logo small { display: block; color: var(--muted); font-size: 0.7rem; border-top: 1px solid #8f887c; margin-top: 0.2rem; padding-top: 0.1rem; }
  table.homer { border-collapse: collapse; margin: 0.4rem 0 0.9rem; }
  table.homer th, table.homer td { padding: 0.3rem 0.6rem; border-bottom: 1px solid var(--line); vertical-align: middle; }
  table.homer td.name { white-space: nowrap; }
  table.homer td.name small { display: block; color: var(--muted); font-family: ui-monospace, Menlo, monospace; }
  table.homer td.num { text-align: right; font-variant-numeric: tabular-nums; }
  table.homer tr.enriched td { background: #f3f8f2; }
  h4.subhead { margin: 0.8rem 0 0.2rem; font-size: 0.9rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }
</style>
"""


def _float(value: str, default: float = float("inf")) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _db_figure(match: dict, db: dict[str, dict], db_names: dict[str, str]) -> str:
    """HOMER-style known motif: name over a compact logo, oriented like the MEME motif."""
    target = match["target"]
    entry = db.get(target) or {}
    name = entry.get("name") or db_names.get(target, "")
    caption = f"{name}/{target}" if name else target
    matrix = entry.get("matrix") or []
    if matrix and match["orientation"] == "-":
        matrix = reverse_complement_matrix(matrix)
    logo = logo_svg(matrix, entry.get("nsites", 20), caption, compact=True) if matrix else ""
    strand = "reverse complement" if match["orientation"] == "-" else "same strand"
    return (
        f'<figure class="db-logo"><figcaption>{esc(caption)}</figcaption>{logo}'
        f'<small>Tomtom q = {esc(match["qtext"])} · {strand}</small></figure>'
    )


def _known_table(rows: list[dict]) -> str:
    body = []
    for row in sorted(rows, key=lambda r: _float(r["pvalue"], 1.0)):
        pvalue = _float(row["pvalue"], 1.0)
        n_t, n_b = row["n_targets"], row["n_background"]
        pct_t = 100.0 * row["targets_with"] / n_t if n_t else 0.0
        pct_b = 100.0 * row["background_with"] / n_b if n_b else 0.0
        name = f'{row["element"]}({row["family"]})' if row["family"] else row["element"]
        cls = ' class="enriched"' if pvalue < 0.05 else ""
        body.append(
            f"<tr{cls}>"
            f'<td class="name">{esc(name)}<small>{esc(row["sequence"])}</small></td>'
            f'<td>{logo_svg(consensus_matrix(row["sequence"]), 1000, name, compact=True)}</td>'
            f'<td class="num">{esc(row["pvalue"])}</td>'
            f'<td class="num">{row["targets_with"]}/{n_t} ({pct_t:.1f}%)</td>'
            f'<td class="num">{pct_b:.1f}%</td>'
            f'<td class="num">{esc(row["fold"] or "—")}</td></tr>'
        )
    return (
        '<table class="homer"><thead><tr><th>Element (family)</th><th>Logo</th><th class="num">P-value</th>'
        '<th class="num">Promoters with element</th><th class="num">Background</th><th class="num">Fold</th></tr></thead>'
        f'<tbody>{"".join(body)}</tbody></table>'
    )


def render(
    directory: Path,
    known: list[dict],
    db_names: dict[str, str],
    db: dict[str, dict] | None = None,
) -> tuple[str, list[dict], list[dict], list[dict]]:
    db = db or {}
    sets = read_tsv(directory / "sets.tsv")
    motif_rows: list[dict] = []
    site_rows: list[dict] = []
    known_rows: list[dict] = []
    sections = []
    n_motifs = 0
    for item in sets:
        set_id = item["set_id"]
        cand = dict(part.split("=", 1) for part in (item.get("candidates") or "").split(";") if "=" in part)
        motifs = parse_meme(directory / "meme_out" / set_id / "meme.txt")
        matches = parse_tomtom(directory / "tomtom" / set_id / "tomtom.tsv")
        all_matches = parse_tomtom_all(directory / "tomtom" / set_id / "tomtom.tsv")
        enrichment_html = ""
        fasta = directory / (item.get("fasta") or "")
        background = directory / (item.get("background") or "")
        if item.get("fasta") and item.get("background") and fasta.is_file() and background.is_file():
            enrichment = element_enrichment(read_fasta(fasta), read_fasta(background))
            for row in enrichment:
                known_rows.append({"set_id": set_id, **row})
            enrichment_html = (
                '<h4 class="subhead">Known elements</h4>'
                "<p class=\"note\">Share of this set's promoters with an exact match on either strand, against "
                f"random promoters of {esc(item['species_id'])}. One-sided Fisher exact test.</p>"
                + _known_table(enrichment)
            )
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
            figures = [_db_figure(m, db, db_names) for m in all_matches.get(motif["motif"], [])]
            match_html = (
                '<p class="meta">Closest known motifs</p><div class="db-matches">' + "".join(figures) + "</div>"
                if figures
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
        body = enrichment_html + '<h4 class="subhead">De novo motifs (MEME)</h4>' + (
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
            f"<tr><td>{esc(sp)}</td><td>{esc(m)}({esc(ELEMENT_FAMILY.get(m, ''))})</td>"
            f"<td>{logo_svg(consensus_matrix(dict(MOTIFS).get(m, '')), 1000, m, compact=True) if dict(MOTIFS).get(m) else ''}</td>"
            f'<td class="num">{n}</td><td>{esc(", ".join(sorted(genes[f"{sp}|{m}"])))}</td></tr>'
            for (sp, m), n in sorted(counts.items())
        )
        known_html = (
            '<section class="panel"><h2>Known plant promoter elements in characterized genes</h2>'
            '<p class="note">Exact matches on both strands of the same upstream window (promoter_motifs.tsv).</p>'
            '<div class="scroller"><table class="homer"><thead><tr><th>Species</th><th>Element (family)</th><th>Logo</th>'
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
    return html, motif_rows, site_rows, known_rows


def main() -> None:
    args = parse_args()
    if args.command == "prepare":
        prepare(args)
        return
    directory = Path(args.dir)
    known = read_tsv(args.known) if args.known else []
    html, motif_rows, site_rows, known_rows = render(
        directory, known, motif_db_names(args.motif_db), motif_db(args.motif_db)
    )
    write_tsv(directory / "promoter_meme_motifs.tsv", motif_rows, MOTIF_FIELDS)
    write_tsv(directory / "promoter_meme_known.tsv", known_rows, KNOWN_FIELDS)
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
