#!/usr/bin/env python3
"""Join graft outcomes with substitution sites and write a filterable candidate page.

pair_site_differences.tsv has one row per structure substitution. pair_control
is yes when the scion and rootstock differ in a failed graft and a successful
graft that shares one of those species has the same amino acid on both sides.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from derive_graft_traits import (
    binomial_index,
    load_matrix,
    load_species_catalog,
    pipeline_species_id,
)
from make_family_table import has_transmembrane, is_signal_prediction
from species_ids import canonical_species
from write_summary_pages import viewer_sequence_ids

JUNCTION_WORDS = ("lipase", "esterase", "pectin", "subtilase", "lrr", "receptor kinase", "gds")

PAIR_FIELDS = [
    "Orthogroup",
    "msa_column",
    "substitution",
    "reference_id",
    "ortholog_id",
    "low_confidence",
    "residues",
    "failed_pairs_differ",
    "successful_pairs_differ",
    "successful_pairs_same",
    "pair_control",
]


def read_tsv(path: Path | None) -> list[dict]:
    if path is None or not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if rows:
        return rows
    text = path.read_text(errors="replace")
    if "\t" not in text.splitlines()[0] if text.splitlines() else "":
        return []
    return rows


def read_alignment(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    chunks: list[str] = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                records.append((name, "".join(chunks).upper()))
            name = line[1:].split()[0]
            chunks = []
        elif name:
            chunks.append(line.strip())
    if name:
        records.append((name, "".join(chunks).upper()))
    return records


def find_alignment(directory: Path | None, og: str) -> Path | None:
    if directory is None or not directory.is_dir():
        return None
    for name in (f"{og}.fa", f"{og}.faa", f"{og}.fasta", f"{og}.aln"):
        path = directory / name
        if path.is_file():
            return path
    for path in directory.rglob(f"{og}.*"):
        if path.suffix.lower() in {".fa", ".faa", ".fasta", ".aln"}:
            return path
    return None


def graft_pairs(matrix: Path, species_yaml: Path) -> list[dict]:
    """Directed scion→rootstock pairs with pipeline species ids and success yes/no."""
    catalog = load_species_catalog(str(species_yaml))
    ids = {row["id"] for row in catalog}
    binomials = binomial_index(catalog)
    pairs = []
    for row in load_matrix(str(matrix)):
        scion = pipeline_species_id(row["scion"], ids, binomials)
        stock = pipeline_species_id(row["rootstock"], ids, binomials)
        if not scion or not stock or scion == stock:
            continue
        if scion not in ids or stock not in ids:
            continue
        pairs.append(
            {
                "scion": scion,
                "rootstock": stock,
                "success": "yes" if row["outcome"] == "compatible" else "no",
            }
        )
    return pairs


def representatives(records: list[tuple[str, str]], reference: str) -> dict[str, str]:
    info = {"reference": reference, "gene": "", "matched": []}
    chosen = viewer_sequence_ids(records, info, {})
    by_name = dict(records)
    reps: dict[str, str] = {}
    for name in chosen:
        reps[canonical_species(name)] = by_name[name]
    return reps


def residues_at(reps: dict[str, str], column: int) -> dict[str, str]:
    index = column - 1
    residues = {}
    for species, seq in reps.items():
        if index < 0 or index >= len(seq):
            continue
        amino = seq[index]
        if amino in "-.":
            continue
        residues[species] = amino
    return residues


def _label(pair: dict) -> str:
    return f"{pair['scion']}>{pair['rootstock']}"


def classify_site(residues: dict[str, str], pairs: list[dict]) -> dict:
    """yes when a failed pair differs and every successful pair sharing a species matches."""
    failed_differ = []
    failed_species: set[str] = set()
    for pair in pairs:
        scion, stock = pair["scion"], pair["rootstock"]
        if scion not in residues or stock not in residues:
            continue
        if pair["success"] == "yes" or residues[scion] == residues[stock]:
            continue
        failed_differ.append(_label(pair))
        failed_species.update((scion, stock))

    success_differ = []
    success_same = []
    for pair in pairs:
        if pair["success"] != "yes":
            continue
        scion, stock = pair["scion"], pair["rootstock"]
        if scion not in failed_species and stock not in failed_species:
            continue
        if scion not in residues or stock not in residues:
            continue
        bucket = success_differ if residues[scion] != residues[stock] else success_same
        bucket.append(_label(pair))

    if not failed_differ:
        control = "no"
    elif success_differ:
        control = "no"
    elif success_same:
        control = "yes"
    else:
        control = "untested"
    return {
        "failed_pairs_differ": ";".join(failed_differ),
        "successful_pairs_differ": ";".join(success_differ),
        "successful_pairs_same": ";".join(success_same),
        "pair_control": control,
    }


def junction_call(row: dict) -> tuple[bool, str]:
    notes = []
    if is_signal_prediction(row.get("signalp") or ""):
        notes.append("signal peptide")
    if has_transmembrane(row.get("deeptmhmm") or ""):
        notes.append("transmembrane")
    text = " ".join(
        row.get(key) or ""
        for key in ("interpro_domains", "eggnog_description", "eggnog_preferred_name", "genes_of_interest")
    ).lower()
    if any(word in text for word in JUNCTION_WORDS):
        notes.append("junction domain")
    return bool(notes), ", ".join(notes)


def _number(value) -> float | None:
    try:
        if value is None or value == "":
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def pair_site_rows(
    substitutions: list[dict],
    alignments: Path | None,
    families: dict[str, dict],
    pairs: list[dict],
) -> list[dict]:
    cache: dict[str, dict[str, str]] = {}

    def reps_for(og: str) -> dict[str, str]:
        if og in cache:
            return cache[og]
        path = find_alignment(alignments, og)
        info = families.get(og) or {}
        records = read_alignment(path) if path else []
        cache[og] = representatives(records, info.get("reference_id") or info.get("reference") or "")
        return cache[og]

    rows = []
    for sub in substitutions:
        og = (sub.get("Orthogroup") or "").strip()
        if not og:
            continue
        try:
            column = int(sub.get("msa_column") or 0)
        except ValueError:
            column = 0
        residues = residues_at(reps_for(og), column)
        verdict = classify_site(residues, pairs)
        rows.append(
            {
                "Orthogroup": og,
                "msa_column": sub.get("msa_column") or "",
                "substitution": sub.get("substitution") or "",
                "reference_id": sub.get("reference_id") or "",
                "ortholog_id": sub.get("ortholog_id") or "",
                "low_confidence": sub.get("low_confidence") or "",
                "residues": ";".join(f"{species}={amino}" for species, amino in sorted(residues.items())),
                **verdict,
            }
        )
    return rows


def structure_by_og(summaries: list[dict]) -> dict[str, dict]:
    grouped: dict[str, dict] = {}
    for row in summaries:
        og = (row.get("Orthogroup") or "").strip()
        if not og:
            continue
        slot = grouped.setdefault(og, {"tm": [], "rmsd": []})
        tm = _number(row.get("tm_score_ref"))
        rmsd = _number(row.get("ca_rmsd"))
        if tm is not None:
            slot["tm"].append(tm)
        if rmsd is not None:
            slot["rmsd"].append(rmsd)
    return grouped


def expression_by_og(rows: list[dict]) -> dict[str, list[dict]]:
    """Characterized genes on each family, strongest contrast first."""
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        og = (row.get("Orthogroup") or "").strip()
        if not og:
            continue
        grouped[og].append(
            {
                "gene": row.get("gene") or "",
                "species": row.get("species_id") or "",
                "locus": row.get("locus_id") or "",
                "ready": int(_number(row.get("n_ready_studies")) or 0),
                "contrast": row.get("de_contrast") or "",
                "lfc": _number(row.get("de_log2_fold_change")),
                "padj": _number(row.get("de_padj")),
                "module": row.get("network_module") or "",
                "degree": row.get("network_degree") or "",
                "motifs": row.get("promoter_motifs") or "",
            }
        )
    for genes in grouped.values():
        genes.sort(key=lambda gene: (gene["padj"] is None, gene["padj"] if gene["padj"] is not None else 1, gene["gene"]))
    return grouped


def _motif_list(genes: list[dict]) -> str:
    motifs: list[str] = []
    for gene in genes:
        for part in (gene.get("motifs") or "").split(";"):
            part = part.strip()
            if part and part not in motifs:
                motifs.append(part)
    return "; ".join(motifs)


def candidate_records(
    families: dict[str, dict],
    sites: list[dict],
    summaries: list[dict],
    divergence: dict[str, dict],
    ranking: dict[str, dict],
    expression: dict[str, list[dict]] | None = None,
) -> list[dict]:
    by_og: dict[str, list[dict]] = defaultdict(list)
    for site in sites:
        by_og[site["Orthogroup"]].append(site)
    structures = structure_by_og(summaries)
    expressed = expression or {}
    ogs = list(dict.fromkeys([*families.keys(), *by_og.keys(), *structures.keys()]))
    records = []
    for og in ogs:
        info = families.get(og) or {}
        group = by_og.get(og) or []
        yes_sites = [site for site in group if site["pair_control"] == "yes"]
        confident = sum(1 for site in group if (site.get("low_confidence") or "").lower() != "yes")
        junction, junction_note = junction_call(info)
        shape = structures.get(og) or {}
        tm_values = shape.get("tm") or []
        rmsd_values = shape.get("rmsd") or []
        rank = ranking.get(og) or {}
        genes = expressed.get(og) or []
        with_padj = [gene for gene in genes if gene["padj"] is not None]
        best = min(with_padj, key=lambda gene: (gene["padj"], gene["gene"])) if with_padj else None
        records.append(
            {
                "og": og,
                "gene": info.get("genes_of_interest") or info.get("reference_gene") or "",
                "junction": junction,
                "junction_note": junction_note,
                "beyond": (
                    (divergence.get(og) or {}).get("candidate_beyond_relatedness")
                    or rank.get("divergence_candidate")
                    or ""
                ),
                "tm_min": min(tm_values) if tm_values else None,
                "rmsd_max": max(rmsd_values) if rmsd_values else None,
                "n_subs": len(group),
                "n_confident": confident,
                "n_pair_yes": len(yes_sites),
                "pair_control": "yes" if yes_sites else ("untested" if any(site["pair_control"] == "untested" for site in group) else "no"),
                "n_shift": int(_number(rank.get("n_asr_subs_on_shift_branches")) or 0),
                "de_contrast": best["contrast"] if best else "",
                "de_lfc": best["lfc"] if best else None,
                "de_padj": best["padj"] if best else None,
                "network_module": "; ".join(dict.fromkeys(gene["module"] for gene in genes if gene["module"])),
                "promoter_motifs": _motif_list(genes),
                "expression": genes,
                "sites": [
                    {
                        "column": site["msa_column"],
                        "substitution": site["substitution"],
                        "residues": site["residues"],
                        "failed": site["failed_pairs_differ"],
                        "success_same": site["successful_pairs_same"],
                        "control": site["pair_control"],
                    }
                    for site in sorted(group, key=lambda item: {"yes": 0, "untested": 1, "no": 2}.get(item["pair_control"], 3))[:8]
                ],
            }
        )
    return records


def render_candidates(records: list[dict]) -> str:
    payload = json.dumps(records).replace("<", "\\u003c")
    return _PAGE.replace("__ROWS__", payload)


def write_outputs(dest: Path, sites: list[dict], records: list[dict]) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / "pair_site_differences.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PAIR_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(sites)
    (dest / "candidates.html").write_text(render_candidates(records))


def index_by_og(rows: list[dict]) -> dict[str, dict]:
    found = {}
    for row in rows:
        og = (row.get("Orthogroup") or "").strip()
        if og and og not in found and og != "POOLED":
            found[og] = row
    return found


def build(args: argparse.Namespace) -> int:
    families = index_by_og(read_tsv(args.families))
    pairs = graft_pairs(args.graft_matrix, args.species_yaml) if args.graft_matrix and args.species_yaml else []
    supplied = read_tsv(args.sites)
    if supplied and "pair_control" in supplied[0]:
        sites = supplied
    else:
        sites = pair_site_rows(read_tsv(args.substitutions), args.alignments, families, pairs)
    records = candidate_records(
        families,
        sites,
        read_tsv(args.summary),
        index_by_og(read_tsv(args.divergence)),
        index_by_og(read_tsv(args.ranking)),
        expression_by_og(read_tsv(args.expression)),
    )
    write_outputs(args.out_dir, sites, records)
    if args.nav_dir:
        from write_summary_pages import refresh_report_nav

        refresh_report_nav(args.nav_dir)
    n_yes = sum(1 for site in sites if site["pair_control"] == "yes")
    print(
        f"[write_candidate_page] sites={len(sites)} pair_specific={n_yes} "
        f"families={len(records)} → {args.out_dir}"
    )
    return 0


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--substitutions", type=Path)
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--alignments", type=Path)
    parser.add_argument("--families", type=Path)
    parser.add_argument("--divergence", type=Path)
    parser.add_argument("--ranking", type=Path)
    parser.add_argument("--graft-matrix", type=Path)
    parser.add_argument("--species-yaml", type=Path)
    parser.add_argument("--expression", type=Path, help="expression_summary.tsv from the expression workflow")
    parser.add_argument(
        "--sites",
        type=Path,
        help="Existing pair_site_differences.tsv. Used as-is so a later expression refresh does not recompute sites.",
    )
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument(
        "--nav-dir",
        type=Path,
        help="Curated report directory whose existing pages should gain Comparisons and Candidates links",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    return build(parse_args(argv))


_PAGE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Graft candidates</title>
<style>
  :root { --ink:#1c1915; --muted:#5e584e; --line:#e4dccf; --paper:#f7f4ee; --card:#fffdf8; --green:#1b4332; }
  * { box-sizing: border-box; }
  body { margin:0; background:var(--paper); color:var(--ink); font: 15px/1.45 "Avenir Next","Segoe UI",sans-serif; }
  .hero { background:#1b4332; color:#f6f1e6; padding:1.6rem 0 1.2rem; }
  .wrap { width:min(1180px, calc(100% - 2rem)); margin:0 auto; }
  h1 { margin:0; font-family:Palatino,Georgia,serif; font-weight:500; font-size:2rem; }
  .lede { max-width:48rem; color:#e4efe8; }
  .nav { display:flex; flex-wrap:wrap; gap:1.1rem; margin-top:1rem; }
  .nav a { color:#f6f1e6; text-decoration:none; }
  .nav a[aria-current="page"] { border-bottom:1px solid #f6f1e6; }
  .panel { background:var(--card); border:1px solid var(--line); border-radius:12px; padding:1rem; margin-top:1rem; }
  .filters label { display:block; margin:0.35rem 0; }
  input[type="search"] { width:min(24rem, 100%); padding:0.35rem 0.5rem; }
  .ranges { display:flex; flex-wrap:wrap; gap:0.8rem 1.2rem; margin-top:0.8rem; }
  .ranges label { margin:0; font-size:0.75rem; letter-spacing:0.03em; text-transform:uppercase; color:var(--muted); }
  .ranges span { display:flex; gap:0.35rem; margin-top:0.25rem; }
  .ranges input { width:6.2rem; font:15px/1.3 "Avenir Next","Segoe UI",sans-serif; text-transform:none; letter-spacing:0; color:var(--ink); padding:0.3rem 0.4rem; border:1px solid var(--line); border-radius:6px; background:#fff; }
  .note { color:var(--muted); font-size:0.9rem; }
  .scroller { overflow-x:auto; }
  table { width:100%; border-collapse:collapse; }
  th, td { text-align:left; padding:0.5rem 0.6rem; vertical-align:top; }
  th { font-size:0.75rem; letter-spacing:0.03em; text-transform:uppercase; color:var(--muted); border-bottom:1px solid var(--line); white-space:nowrap; }
  td { border-top:1px solid var(--line); }
  button { background:none; border:0; padding:0; font:inherit; color:inherit; letter-spacing:inherit; text-transform:inherit; cursor:pointer; }
  .sites { color:var(--muted); font-size:0.82rem; margin-top:0.25rem; }
</style>
</head>
<body>
<header class="hero">
  <div class="wrap">
    <h1>Graft candidates</h1>
    <p class="lede">Families that differ between a failed scion and rootstock, and that do not show the same difference in a successful graft sharing one of those species. Sequence differences, structure, and expression for a family are on this page.</p>
    <nav class="nav" aria-label="Summary pages">
      <a href="index.html">Families</a>
      <a href="genomes.html">Genomes</a>
      <a href="protein_alignments.html">Protein alignments</a>
      <a href="codon_alignments.html">Codon alignments</a>
      <a href="structures.html">Structures</a>
      <a href="structure_comparisons.html">Comparisons</a>
      <a href="candidates.html" aria-current="page">Candidates</a>
      <a href="expression_qc.html">Read QC</a>
      <a href="expression.html">Expression</a>
      <a href="timecourse.html">Time courses</a>
      <a href="network.html">Spearman</a>
      <a href="wgcna.html">WGCNA</a>
      <a href="wgcna_compare.html">WGCNA compare</a>
      <a href="de_heatmap.html">DE heatmap</a>
      <a href="promoter_motifs.html">Promoter motifs</a>
      <a href="regulation.html">Regulation</a>
    </nav>
  </div>
</header>
<main class="wrap">
  <section class="panel filters">
    <label>Search <input id="q" type="search" placeholder="Orthogroup or gene"></label>
    <label><input id="f-junction" type="checkbox"> Junction-localized (signal peptide, transmembrane helix, or a cell-wall / receptor domain)</label>
    <label><input id="f-beyond" type="checkbox"> Protein divergence follows graft failure beyond relatedness</label>
    <label><input id="f-confident" type="checkbox"> Has a confident substitution (pLDDT at least 50 on both sides)</label>
    <label><input id="f-fold" type="checkbox"> Same fold with a local difference (lowest TM-score 0.5–0.8)</label>
    <label><input id="f-pair" type="checkbox"> Differs in a failed graft and matches in a successful graft that shares a species</label>
    <label><input id="f-expression" type="checkbox"> Has an expression result (a contrast, a coexpression module, or a promoter motif)</label>
    <div class="ranges" id="ranges"></div>
    <p class="note" id="count"></p>
  </section>
  <section class="panel">
    <div class="scroller">
      <table>
        <thead id="head"></thead>
        <tbody id="body"></tbody>
      </table>
    </div>
  </section>
  <p class="note">pair_site_differences.tsv lists every substitution. A row there is pair_control yes only when a failed pair differs and a successful pair that includes one of those species does not. Untested means no successful graft shares a species with the failed pair, so the control could not be applied. Expression is the strongest contrast, the Spearman neighborhood, and the promoter counts from expression_summary.tsv. Those cells stay empty until the expression workflow has written that file. Heatmaps are on the Expression page, Spearman neighborhoods are on the Spearman page, and WGCNA modules are on the WGCNA page.</p>
</main>
<script type="application/json" id="candidate-rows">__ROWS__</script>
<script>
const ROWS = JSON.parse(document.getElementById("candidate-rows").textContent);
const COLS = [
  { key: "og", label: "Orthogroup", type: "text" },
  { key: "gene", label: "Gene", type: "text" },
  { key: "junction_note", label: "Junction", type: "text" },
  { key: "beyond", label: "Beyond relatedness", type: "text" },
  { key: "tm_min", label: "Lowest TM-score", type: "num" },
  { key: "n_confident", label: "Confident substitutions", type: "num" },
  { key: "n_pair_yes", label: "Pair-specific sites", type: "num" },
  { key: "pair_control", label: "Pair control", type: "text" },
  { key: "de_contrast", label: "Strongest contrast", type: "text" },
  { key: "de_lfc", label: "log2 fold change", type: "num" },
  { key: "de_padj", label: "Adjusted p", type: "num" },
  { key: "network_module", label: "Module", type: "text" },
  { key: "promoter_motifs", label: "Promoter motifs", type: "text" }
];
const state = { key: "n_pair_yes", dir: "desc" };
const ranges = document.getElementById("ranges");
for (const col of COLS) {
  if (col.type !== "num") continue;
  const label = document.createElement("label");
  label.append(col.label);
  const pair = document.createElement("span");
  for (const side of ["min", "max"]) {
    const input = document.createElement("input");
    input.type = "number";
    input.step = "any";
    input.id = "f-" + col.key + "-" + side;
    input.placeholder = side === "min" ? "at least" : "at most";
    input.addEventListener("input", render);
    pair.append(input);
  }
  label.append(pair);
  ranges.append(label);
}
function limit(key, side) {
  const input = document.getElementById("f-" + key + "-" + side);
  if (!input || input.value.trim() === "") return null;
  const value = Number(input.value);
  return Number.isFinite(value) ? value : null;
}
function show(value, key) {
  if (value === null || value === undefined || value === "") {
    if (key === "beyond") return "not tested";
    if (key === "tm_min") return "not computed";
    if (key === "de_lfc" || key === "de_padj") return "not measured";
    return "";
  }
  if (key === "tm_min") return Number(value).toFixed(3);
  if (key === "de_lfc") return Number(value).toFixed(2);
  if (key === "de_padj") return Number(value) < 0.001 ? Number(value).toExponential(1) : Number(value).toFixed(3);
  if (value === true) return "yes";
  if (value === false) return "";
  return String(value);
}
function compare(a, b) {
  const col = COLS.find(item => item.key === state.key);
  const va = a[state.key];
  const vb = b[state.key];
  const emptyA = va === null || va === undefined || va === "";
  const emptyB = vb === null || vb === undefined || vb === "";
  if (emptyA || emptyB) {
    if (emptyA && emptyB) return a.og.localeCompare(b.og);
    return emptyA ? 1 : -1;
  }
  let order = col.type === "num" ? Number(va) - Number(vb) : String(va).localeCompare(String(vb));
  if (!order) order = a.og.localeCompare(b.og);
  return state.dir === "asc" ? order : -order;
}
function expressionText(row) {
  return (row.expression || []).map(function (gene) {
    return [gene.gene, gene.locus, gene.species, gene.contrast, gene.module, gene.motifs].join(" ");
  }).join(" ");
}
function measured(row) {
  return (row.expression || []).some(function (gene) {
    return gene.contrast || gene.module || gene.motifs;
  });
}
function expressionLine(gene) {
  const who = gene.gene || gene.locus || gene.species;
  const bits = [];
  if (gene.contrast) {
    const lfc = gene.lfc === null || gene.lfc === undefined ? "" : " log2FC " + Number(gene.lfc).toFixed(2);
    const padj = gene.padj === null || gene.padj === undefined ? "" : ", padj " + (Number(gene.padj) < 0.001 ? Number(gene.padj).toExponential(1) : Number(gene.padj).toFixed(3));
    bits.push(gene.contrast + lfc + padj);
  }
  if (gene.module) bits.push("module " + gene.module + (gene.degree !== "" && gene.degree !== undefined ? ", degree " + gene.degree : ""));
  if (gene.motifs) bits.push(gene.motifs);
  return who + (bits.length ? ": " + bits.join("; ") : "");
}
function selected(row) {
  const query = document.getElementById("q").value.trim().toLowerCase();
  const haystack = [row.og, row.gene, row.de_contrast, row.network_module, row.promoter_motifs, expressionText(row)].join(" ").toLowerCase();
  if (query && !haystack.includes(query)) return false;
  if (document.getElementById("f-junction").checked && !row.junction) return false;
  if (document.getElementById("f-beyond").checked && row.beyond !== "yes") return false;
  if (document.getElementById("f-confident").checked && !(row.n_confident > 0)) return false;
  if (document.getElementById("f-fold").checked && !(row.tm_min !== null && row.tm_min >= 0.5 && row.tm_min <= 0.8)) return false;
  if (document.getElementById("f-pair").checked && row.pair_control !== "yes") return false;
  if (document.getElementById("f-expression").checked && !measured(row)) return false;
  for (const col of COLS) {
    if (col.type !== "num") continue;
    const low = limit(col.key, "min");
    const high = limit(col.key, "max");
    if (low === null && high === null) continue;
    const value = row[col.key];
    if (value === null || value === undefined || value === "") return false;
    if (low !== null && Number(value) < low) return false;
    if (high !== null && Number(value) > high) return false;
  }
  return true;
}
function render() {
  const head = document.getElementById("head");
  head.replaceChildren();
  const tr = document.createElement("tr");
  for (const col of COLS) {
    const th = document.createElement("th");
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = col.label + (state.key === col.key ? (state.dir === "asc" ? " ↑" : " ↓") : "");
    button.addEventListener("click", () => {
      if (state.key === col.key) state.dir = state.dir === "asc" ? "desc" : "asc";
      else { state.key = col.key; state.dir = col.type === "num" ? "desc" : "asc"; }
      render();
    });
    th.append(button);
    tr.append(th);
  }
  head.append(tr);
  const shown = ROWS.filter(selected).sort(compare);
  const body = document.getElementById("body");
  body.replaceChildren();
  for (const row of shown) {
    const line = document.createElement("tr");
    for (const col of COLS) {
      const td = document.createElement("td");
      td.textContent = show(row[col.key], col.key);
      if (col.key === "og" && row.sites && row.sites.length) {
        const detail = document.createElement("div");
        detail.className = "sites";
        detail.textContent = row.sites.map(site => {
          const where = site.control === "yes"
            ? "failed " + site.failed + "; same in " + site.success_same
            : site.control;
          return "col " + site.column + " " + site.substitution + " (" + where + ")";
        }).join(" · ");
        td.append(detail);
      }
      if (col.key === "og") {
        (row.expression || []).forEach(function (gene) {
          const line = expressionLine(gene);
          if (!line) return;
          const detail = document.createElement("div");
          detail.className = "sites";
          detail.textContent = line;
          td.append(detail);
        });
      }
      line.append(td);
    }
    body.append(line);
  }
  document.getElementById("count").textContent = shown.length + " of " + ROWS.length + " families";
}
for (const id of ["q", "f-junction", "f-beyond", "f-confident", "f-fold", "f-pair", "f-expression"]) {
  document.getElementById(id).addEventListener("input", render);
  document.getElementById(id).addEventListener("change", render);
}
render();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    raise SystemExit(main())
