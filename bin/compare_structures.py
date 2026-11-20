#!/usr/bin/env python3
"""Compare AlphaFold models for reference↔ortholog pairs (CPU stage).

Inputs
------
- alphafold_inputs/pairs.tsv (+ manifest.tsv optional)
- alphafold model directory tree (ColabFold/AF outputs)
- OrthoFinder MultipleSequenceAlignments/ (for substitution mapping)

Outputs
-------
- structure_comparison_summary.tsv  per pair: RMSD, n_subs, optional TM-score
- substitutions.tsv                 per AA difference with structure residue #s + pLDDT
- superimposed/                     ortholog PDBs fitted onto reference (optional)
- curated_structures/               copies for 11_curated/structures (report folder)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
from pathlib import Path

from Bio import AlignIO
from Bio.PDB import PDBIO, PDBParser, MMCIFParser, Superimposer
from Bio.PDB.Polypeptide import is_aa


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pairs", required=True, help="alphafold_inputs/pairs.tsv")
    p.add_argument("--models-dir", required=True, help="Directory with ColabFold/AF model outputs")
    p.add_argument(
        "--alignments-dir",
        required=True,
        help="OrthoFinder MultipleSequenceAlignments directory",
    )
    p.add_argument("--outdir", required=True)
    p.add_argument(
        "--curated-dir",
        default="",
        help="Copy the summary into 11_curated and write a sortable HTML table there",
    )
    p.add_argument(
        "--manifest",
        default=None,
        help="alphafold_inputs/manifest.tsv, used when pairs.tsv has no data rows",
    )
    p.add_argument("--min-plddt", type=float, default=50.0, help="Flag subs below this pLDDT")
    p.add_argument("--write-superimposed", action="store_true", default=True)
    p.add_argument("--no-write-superimposed", action="store_false", dest="write_superimposed")
    p.add_argument(
        "--usalign-bin",
        default="USalign",
        help="Optional USalign/TMalign binary on PATH for TM-score (empty to skip)",
    )
    return p.parse_args()


def safe_name(seq_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", seq_id)


def load_pairs(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="") as fh:
        return [
            row
            for row in csv.DictReader(fh, delimiter="\t")
            if any((value or "").strip() for value in row.values())
        ]


def pairs_from_manifest(path: Path) -> list[dict]:
    """Build reference–ortholog pairs from the models that were actually staged."""
    rows = load_pairs(path)
    by_og: dict[str, list[dict]] = {}
    for row in rows:
        og = (row.get("Orthogroup") or "").strip()
        seq_id = (row.get("sequence_id") or "").strip()
        if og and seq_id:
            by_og.setdefault(og, []).append(row)
    pairs = []
    for og, members in by_og.items():
        ids = [(row.get("sequence_id") or "").strip() for row in members]
        ref = ""
        for row in members:
            candidate = (row.get("reference_id") or "").strip()
            if candidate and candidate in ids:
                ref = candidate
                break
        if not ref:
            for row in members:
                if (row.get("role") or "") in {"goi_or_reference", "goi"}:
                    ref = (row.get("sequence_id") or "").strip()
                    break
        if not ref:
            ref = ids[0]
        for seq_id in ids:
            if seq_id == ref:
                continue
            pairs.append(
                {
                    "Orthogroup": og,
                    "reference_id": ref,
                    "ortholog_id": seq_id,
                }
            )
    return pairs


def _number(value) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def tm_score(distances: list[float], length: int) -> float | None:
    """Zhang TM-score for one chain length. Unpaired residues lower the score."""
    if length <= 0 or not distances:
        return None
    if length > 21:
        d0 = 1.24 * ((length - 15) ** (1.0 / 3.0)) - 1.8
    else:
        d0 = 0.5
    if d0 < 0.5:
        d0 = 0.5
    total = sum(1.0 / (1.0 + (dist / d0) ** 2) for dist in distances)
    return total / length


def ca_distances(ref_atoms, orth_atoms, rotran) -> list[float]:
    """CA–CA distances after the superposition, without moving the stored atoms."""
    rot, tran = rotran
    distances = []
    for fixed, moving in zip(ref_atoms, orth_atoms):
        coord = moving.get_coord()
        x, y, z = (float(coord[0]), float(coord[1]), float(coord[2]))
        moved = (
            x * float(rot[0][0]) + y * float(rot[1][0]) + z * float(rot[2][0]) + float(tran[0]),
            x * float(rot[0][1]) + y * float(rot[1][1]) + z * float(rot[2][1]) + float(tran[1]),
            x * float(rot[0][2]) + y * float(rot[1][2]) + z * float(rot[2][2]) + float(tran[2]),
        )
        target = fixed.get_coord()
        distances.append(
            math.sqrt(sum((moved[i] - float(target[i])) ** 2 for i in range(3)))
        )
    return distances


def comparison_label(seq_id: str) -> str:
    from species_ids import canonical_species

    text = seq_id or ""
    if "|" in text:
        head, *rest = text.split("|")
        species = canonical_species(head) or head
        tail = rest[-1] if rest else ""
        return f"{species} {tail}".strip()
    return canonical_species(text) or text


def comparison_rows(summaries: list[dict]) -> list[dict]:
    """One sortable row per characterized protein and homolog."""
    rows = []
    for row in summaries:
        substitutions = _number(row.get("n_substitutions"))
        low = _number(row.get("n_low_confidence_subs"))
        confident = None
        if substitutions is not None and low is not None:
            confident = substitutions - low
        atoms = _number(row.get("n_ca_atoms_superposed"))
        rows.append(
            {
                "og": row.get("Orthogroup") or "",
                "reference": comparison_label(row.get("reference_id") or ""),
                "ortholog": comparison_label(row.get("ortholog_id") or ""),
                "identity": _number(row.get("msa_pct_identity")),
                "subs": None if substitutions is None else int(substitutions),
                "confident": None if confident is None else int(confident),
                "rmsd": _number(row.get("ca_rmsd")),
                "atoms": None if atoms is None else int(atoms),
                "tm": _number(row.get("tm_score_ref")),
                "status": row.get("status") or "",
            }
        )
    return rows


def render_comparison_page(summaries: list[dict]) -> str:
    """Sortable table of homologs against the characterized protein."""
    payload = json.dumps(comparison_rows(summaries)).replace("<", "\\u003c")
    return _COMPARISON_PAGE.replace("__ROWS__", payload)


def publish_curated_comparison(dest: Path, summaries: list[dict], summary_tsv: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copy2(summary_tsv, dest / "structure_comparison_summary.tsv")
    (dest / "structure_comparisons.html").write_text(render_comparison_page(summaries))
    from write_summary_pages import refresh_report_nav

    refresh_report_nav(dest)
    print(f"[compare_structures] sortable comparison → {dest / 'structure_comparisons.html'}")


_COMPARISON_PAGE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Structure comparisons</title>
<style>
  :root { --ink:#1c1915; --muted:#5e584e; --line:#e4dccf; --paper:#f7f4ee; --card:#fffdf8; --green:#1b4332; }
  * { box-sizing: border-box; }
  body { margin:0; background:var(--paper); color:var(--ink); font: 15px/1.45 "Avenir Next","Segoe UI",sans-serif; }
  .hero { background:#1b4332; color:#f6f1e6; padding:1.6rem 0 1.2rem; }
  .wrap { width:min(1180px, calc(100% - 2rem)); margin:0 auto; }
  h1 { margin:0; font-family:Palatino,Georgia,serif; font-weight:500; font-size:2rem; }
  .lede { max-width:46rem; color:#e4efe8; }
  .nav { display:flex; flex-wrap:wrap; gap:1.1rem; margin-top:1rem; }
  .nav a { color:#f6f1e6; text-decoration:none; }
  .nav a[aria-current="page"] { border-bottom:1px solid #f6f1e6; }
  .panel { background:var(--card); border:1px solid var(--line); border-radius:12px; padding:1rem; margin-top:1rem; }
  .note { color:var(--muted); font-size:0.9rem; }
  .filters { display:flex; flex-wrap:wrap; gap:0.8rem 1.2rem; }
  .filters label { display:flex; flex-direction:column; gap:0.25rem; font-size:0.75rem; letter-spacing:0.03em; text-transform:uppercase; color:var(--muted); }
  .filters span { display:flex; gap:0.35rem; }
  .filters input { width:6.2rem; font:15px/1.3 "Avenir Next","Segoe UI",sans-serif; text-transform:none; letter-spacing:0; color:var(--ink); padding:0.3rem 0.4rem; border:1px solid var(--line); border-radius:6px; background:#fff; }
  .scroller { overflow-x:auto; }
  table { width:100%; border-collapse:collapse; }
  th, td { text-align:left; padding:0.5rem 0.6rem; white-space:nowrap; }
  th { font-size:0.75rem; letter-spacing:0.03em; text-transform:uppercase; color:var(--muted); border-bottom:1px solid var(--line); }
  td { border-top:1px solid var(--line); font-variant-numeric:tabular-nums; }
  button { background:none; border:0; padding:0; font:inherit; color:inherit; letter-spacing:inherit; text-transform:inherit; cursor:pointer; }
  tr.bad td { background:#f8efe8; }
</style>
</head>
<body>
<header class="hero">
  <div class="wrap">
    <h1>Structure comparisons</h1>
    <p class="lede">Each row is a homolog fitted to the characterized protein. Sort by TM-score or CA RMSD to bring the most different proteins to the top.</p>
    <nav class="nav" aria-label="Summary pages">
      <a href="index.html">Families</a>
      <a href="genomes.html">Genomes</a>
      <a href="protein_alignments.html">Protein alignments</a>
      <a href="codon_alignments.html">Codon alignments</a>
      <a href="structures.html">Structures</a>
      <a href="structure_comparisons.html" aria-current="page">Comparisons</a>
      <a href="candidates.html">Candidates</a>
    </nav>
  </div>
</header>
<main class="wrap">
  <section class="panel">
    <div class="filters" id="filters"></div>
    <p class="note" id="comparison-note"></p>
    <div class="scroller">
      <table>
        <thead id="comparison-head"></thead>
        <tbody id="comparison-body"></tbody>
      </table>
    </div>
  </section>
  <p class="note">The same rows are in structure_comparison_summary.tsv. A TM-score below about 0.5, or a CA RMSD above about 4 Å on a long overlap, is the set to open in the structure viewer. Confident substitutions are the amino-acid changes outside the low-confidence parts of either model.</p>
</main>
<script type="application/json" id="comparison-rows">__ROWS__</script>
<script>
const ROWS = JSON.parse(document.getElementById("comparison-rows").textContent);
const COLS = [
  { key: "og", label: "Orthogroup", type: "text" },
  { key: "reference", label: "Characterized", type: "text" },
  { key: "ortholog", label: "Homolog", type: "text" },
  { key: "identity", label: "% identity", type: "num" },
  { key: "subs", label: "Substitutions", type: "num" },
  { key: "confident", label: "Confident substitutions", type: "num" },
  { key: "rmsd", label: "CA RMSD", type: "num" },
  { key: "atoms", label: "Residues fitted", type: "num" },
  { key: "tm", label: "TM-score", type: "num" },
  { key: "status", label: "Status", type: "text" }
];
const hasTm = ROWS.some(row => row.tm !== null && row.tm !== undefined);
const state = { key: hasTm ? "tm" : "rmsd", dir: hasTm ? "asc" : "desc" };
const filters = document.getElementById("filters");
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
  filters.append(label);
}
function limit(key, side) {
  const input = document.getElementById("f-" + key + "-" + side);
  if (!input || input.value.trim() === "") return null;
  const value = Number(input.value);
  return Number.isFinite(value) ? value : null;
}
function selected(row) {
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
function show(value, key) {
  if (value === null || value === undefined || value === "") return "";
  if (key === "identity") return Number(value).toFixed(1);
  if (key === "rmsd") return Number(value).toFixed(2);
  if (key === "tm") return Number(value).toFixed(3);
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
  let order = 0;
  if (col.type === "num") order = Number(va) - Number(vb);
  else order = String(va).localeCompare(String(vb));
  if (!order) order = a.og.localeCompare(b.og) || String(a.ortholog).localeCompare(String(b.ortholog));
  return state.dir === "asc" ? order : -order;
}
function render() {
  const head = document.getElementById("comparison-head");
  head.replaceChildren();
  const tr = document.createElement("tr");
  for (const col of COLS) {
    const th = document.createElement("th");
    const button = document.createElement("button");
    button.type = "button";
    const mark = state.key === col.key ? (state.dir === "asc" ? " ↑" : " ↓") : "";
    button.textContent = col.label + mark;
    button.addEventListener("click", () => {
      if (state.key === col.key) state.dir = state.dir === "asc" ? "desc" : "asc";
      else {
        state.key = col.key;
        state.dir = col.type === "text" ? "asc" : (col.key === "tm" || col.key === "identity" ? "asc" : "desc");
      }
      render();
    });
    th.append(button);
    tr.append(th);
  }
  head.append(tr);
  const body = document.getElementById("comparison-body");
  body.replaceChildren();
  const shown = ROWS.filter(selected).sort(compare);
  for (const row of shown) {
    const line = document.createElement("tr");
    const different = (row.tm !== null && row.tm < 0.5) || (row.rmsd !== null && row.rmsd >= 4 && row.atoms >= 50);
    if (different) line.className = "bad";
    for (const col of COLS) {
      const td = document.createElement("td");
      td.textContent = show(row[col.key], col.key);
      line.append(td);
    }
    body.append(line);
  }
  const note = document.getElementById("comparison-note");
  note.textContent = ROWS.length
    ? "Showing " + shown.length + " of " + ROWS.length + " comparisons. Type a minimum, a maximum, or both. Click a column heading to sort."
    : "No comparison rows were written.";
}
render();
</script>
</body>
</html>
"""


def stage_report_structures(
    dest: Path,
    super_dir: Path,
    summaries: list[dict],
    substitutions: Path,
) -> None:
    """Copy viewer files into one directory for the curated report.

    The copies are real files. A symlink back to 09_structure_comparison
    would be left behind when 11_curated is copied to Google Drive.
    """
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    if super_dir.is_dir():
        for pdb in sorted(super_dir.glob("*.pdb")):
            shutil.copy2(pdb, dest / pdb.name)
    seen: set[str] = set()
    for summary in summaries:
        if summary.get("status") != "ok":
            continue
        src = Path(str(summary.get("reference_structure") or ""))
        if not src.is_file():
            continue
        name = f"{summary['Orthogroup']}__{safe_name(summary['reference_id'])}{src.suffix.lower()}"
        if name in seen:
            continue
        seen.add(name)
        shutil.copy2(src, dest / name)
    if substitutions.is_file():
        shutil.copy2(substitutions, dest / "substitutions.tsv")
    (dest / "README.txt").write_text(
        "\n".join(
            [
                "Structures for 11_curated/structures.html",
                "",
                "Open structures.html and choose this folder with \"Or a folder of models\".",
                "Then choose substitutions.tsv with the differences table to color amino-acid changes.",
                "Files named Orthogroup__ortholog__on__reference.pdb are orthologs fitted onto the reference.",
                "Files named Orthogroup__reference.pdb are the reference models, in their original frame.",
                "",
            ]
        )
    )


def find_alignment(align_dir: Path, og: str) -> Path | None:
    for name in (f"{og}.fa", f"{og}.faa", f"{og}.fasta", f"{og}.aln"):
        p = align_dir / name
        if p.exists():
            return p
    hits = list(align_dir.rglob(f"{og}.*"))
    for h in hits:
        if h.suffix.lower() in {".fa", ".faa", ".fasta", ".aln"}:
            return h
    return None


def find_structure(models_dir: Path, og: str, seq_id: str) -> Path | None:
    """Locate best-ranked PDB/CIF for a staged sequence."""
    stem = f"{og}__{safe_name(seq_id)}"
    candidates: list[Path] = []

    # Preferred layout from workflows/alphafold.nf
    for base in [
        models_dir / f"{stem}_out",
        models_dir / "models" / f"{stem}_out",
        models_dir / stem,
        models_dir / "models" / stem,
    ]:
        if base.is_dir():
            candidates.extend(base.rglob("*.pdb"))
            candidates.extend(base.rglob("*.cif"))

    # Fallback: search by safe name fragment
    if not candidates:
        frag = safe_name(seq_id)
        candidates.extend(models_dir.rglob(f"*{frag}*.pdb"))
        candidates.extend(models_dir.rglob(f"*{frag}*.cif"))

    if not candidates:
        return None

    def rank_key(p: Path) -> tuple:
        name = p.name.lower()
        # prefer rank_001 / rank1, then unrelaxed/relaxed
        m = re.search(r"rank[_-]?0*(\d+)", name)
        rank = int(m.group(1)) if m else 999
        relaxed = 0 if "relaxed" in name and "unrelaxed" not in name else 1
        return (rank, relaxed, len(name), str(p))

    return sorted(candidates, key=rank_key)[0]


def load_structure(path: Path):
    parser = PDBParser(QUIET=True) if path.suffix.lower() == ".pdb" else MMCIFParser(QUIET=True)
    return parser.get_structure(path.stem, str(path))


def protein_residues(structure):
    """Ordered polymer residues (AA only) from first model, all chains concatenated."""
    model = next(structure.get_models())
    residues = []
    for chain in model:
        for res in chain:
            if is_aa(res, standard=False) and res.id[0] == " ":
                residues.append(res)
    return residues


def res_plddt(res) -> float | None:
    """AlphaFold stores pLDDT in the B-factor column of CA (or atoms)."""
    if "CA" in res:
        return float(res["CA"].get_bfactor())
    atoms = list(res.get_atoms())
    if not atoms:
        return None
    return float(sum(a.get_bfactor() for a in atoms) / len(atoms))


def msa_sequences(aln_path: Path) -> dict[str, str]:
    aln = AlignIO.read(str(aln_path), "fasta")
    return {r.id: str(r.seq).upper() for r in aln}


def ungapped_index_map(aligned: str) -> dict[int, int]:
    """Map 0-based ungapped sequence index → 0-based alignment column."""
    out = {}
    seq_i = 0
    for col_i, aa in enumerate(aligned):
        if aa != "-":
            out[seq_i] = col_i
            seq_i += 1
    return out


def column_to_seq_index(aligned: str) -> dict[int, int]:
    """Map alignment column → 0-based ungapped index (gaps omitted)."""
    out = {}
    seq_i = 0
    for col_i, aa in enumerate(aligned):
        if aa != "-":
            out[col_i] = seq_i
            seq_i += 1
    return out


def compare_pair(
    og: str,
    ref_id: str,
    orth_id: str,
    ref_struct_path: Path,
    orth_struct_path: Path,
    aln_path: Path,
    min_plddt: float,
) -> tuple[dict, list[dict], object | None]:
    """Return summary row, substitution rows, and superimposed orth structure (or None)."""
    seqs = msa_sequences(aln_path)
    if ref_id not in seqs or orth_id not in seqs:
        # try matching by trailing original id
        def resolve(wanted: str) -> str | None:
            if wanted in seqs:
                return wanted
            tail = wanted.split("|")[-1]
            for k in seqs:
                if k == wanted or k.endswith(tail) or k.split("|")[-1] == tail:
                    return k
            return None

        rkey, okey = resolve(ref_id), resolve(orth_id)
        if not rkey or not okey:
            raise ValueError(f"MSA missing {ref_id} and/or {orth_id} in {aln_path}")
        ref_id, orth_id = rkey, okey

    ref_aln = seqs[ref_id]
    orth_aln = seqs[orth_id]
    if len(ref_aln) != len(orth_aln):
        raise ValueError(f"MSA length mismatch for {og}")

    ref_struct = load_structure(ref_struct_path)
    orth_struct = load_structure(orth_struct_path)
    ref_res = protein_residues(ref_struct)
    orth_res = protein_residues(orth_struct)

    ref_col = column_to_seq_index(ref_aln)
    orth_col = column_to_seq_index(orth_aln)

    # Build paired CA atoms for columns with AA in both sequences
    ref_atoms = []
    orth_atoms = []
    subs = []
    n_aligned = 0
    n_ident = 0

    for col in range(len(ref_aln)):
        a = ref_aln[col]
        b = orth_aln[col]
        if a == "-" or b == "-":
            continue
        if col not in ref_col or col not in orth_col:
            continue
        ri = ref_col[col]
        oi = orth_col[col]
        if ri >= len(ref_res) or oi >= len(orth_res):
            # Structure/sequence length mismatch (truncated model etc.)
            continue
        r_res = ref_res[ri]
        o_res = orth_res[oi]
        n_aligned += 1
        if a == b:
            n_ident += 1
        else:
            r_pld = res_plddt(r_res)
            o_pld = res_plddt(o_res)
            low = False
            if r_pld is not None and r_pld < min_plddt:
                low = True
            if o_pld is not None and o_pld < min_plddt:
                low = True
            subs.append(
                {
                    "Orthogroup": og,
                    "reference_id": ref_id,
                    "ortholog_id": orth_id,
                    "msa_column": col + 1,
                    "ref_seq_pos": ri + 1,
                    "orth_seq_pos": oi + 1,
                    "ref_resnum": r_res.id[1],
                    "orth_resnum": o_res.id[1],
                    "ref_aa": a,
                    "orth_aa": b,
                    "substitution": f"{a}{ri + 1}{b}",
                    "ref_plddt": f"{r_pld:.1f}" if r_pld is not None else "",
                    "orth_plddt": f"{o_pld:.1f}" if o_pld is not None else "",
                    "low_confidence": "yes" if low else "no",
                }
            )

        if "CA" in r_res and "CA" in o_res:
            ref_atoms.append(r_res["CA"])
            orth_atoms.append(o_res["CA"])

    rmsd = ""
    n_atoms = len(ref_atoms)
    tm_ref = None
    tm_orth = None
    superimposed = None
    if n_atoms >= 3:
        sup = Superimposer()
        sup.set_atoms(ref_atoms, orth_atoms)
        rmsd = f"{sup.rms:.3f}"
        distances = ca_distances(ref_atoms, orth_atoms, sup.rotran)
        tm_ref = tm_score(distances, sum(1 for res in ref_res if "CA" in res))
        tm_orth = tm_score(distances, sum(1 for res in orth_res if "CA" in res))
        # Apply the same rotation/translation to all ortholog atoms for writing
        orth_copy = load_structure(orth_struct_path)
        rot, tran = sup.rotran
        for atom in orth_copy.get_atoms():
            atom.transform(rot, tran)
        superimposed = orth_copy

    pct_id = f"{(100.0 * n_ident / n_aligned):.2f}" if n_aligned else ""

    summary = {
        "Orthogroup": og,
        "reference_id": ref_id,
        "ortholog_id": orth_id,
        "reference_structure": str(ref_struct_path),
        "ortholog_structure": str(orth_struct_path),
        "alignment_file": aln_path.name,
        "n_aligned_positions": n_aligned,
        "n_identical": n_ident,
        "msa_pct_identity": pct_id,
        "n_substitutions": len(subs),
        "n_low_confidence_subs": sum(1 for s in subs if s["low_confidence"] == "yes"),
        "ca_rmsd": rmsd,
        "n_ca_atoms_superposed": n_atoms,
        "tm_score_ref": f"{tm_ref:.4f}" if tm_ref is not None else "",
        "tm_score_orth": f"{tm_orth:.4f}" if tm_orth is not None else "",
        "usalign_status": "computed" if tm_ref is not None else "not_run",
        "status": "ok",
    }
    return summary, subs, superimposed


def run_usalign(usalign_bin: str, ref_pdb: Path, orth_pdb: Path) -> tuple[str, str, str]:
    """Return (tm_score_ref, tm_score_orth, status)."""
    if not usalign_bin:
        return "", "", "skipped"
    exe = shutil.which(usalign_bin) or shutil.which("TMalign")
    if not exe:
        return "", "", "binary_not_found"
    try:
        proc = subprocess.run(
            [exe, str(orth_pdb), str(ref_pdb)],
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        out = proc.stdout + "\n" + proc.stderr
        # USalign/TMalign: "TM-score= 0.xxxx (if normalized by length of Chain_1)"
        scores = re.findall(r"TM-score\s*=\s*([0-9.]+)", out)
        if len(scores) >= 2:
            return scores[0], scores[1], "ok"
        if len(scores) == 1:
            return scores[0], "", "ok_partial"
        return "", "", "parse_failed"
    except Exception as exc:  # noqa: BLE001
        return "", "", f"error:{exc}"


def main() -> None:
    args = parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    super_dir = out / "superimposed"
    if args.write_superimposed:
        super_dir.mkdir(parents=True, exist_ok=True)

    models_dir = Path(args.models_dir)
    align_dir = Path(args.alignments_dir)

    summaries = []
    all_subs = []

    pairs = load_pairs(Path(args.pairs))
    if not pairs and args.manifest:
        pairs = pairs_from_manifest(Path(args.manifest))
        if pairs:
            print(
                f"[compare_structures] pairs.tsv has no rows; "
                f"using {len(pairs)} pairs from the handoff manifest"
            )
    if not pairs:
        print(
            "[compare_structures] WARNING: no reference–ortholog pairs to compare. "
            "pairs.tsv has no data rows, and the manifest does not list a second model "
            "in any orthogroup."
        )

    io = PDBIO()

    for pair in pairs:
        og = pair["Orthogroup"]
        ref_id = pair["reference_id"]
        orth_id = pair["ortholog_id"]

        aln_path = find_alignment(align_dir, og)
        ref_pdb = find_structure(models_dir, og, ref_id)
        orth_pdb = find_structure(models_dir, og, orth_id)

        if not aln_path or not ref_pdb or not orth_pdb:
            summaries.append(
                {
                    "Orthogroup": og,
                    "reference_id": ref_id,
                    "ortholog_id": orth_id,
                    "reference_structure": str(ref_pdb or ""),
                    "ortholog_structure": str(orth_pdb or ""),
                    "alignment_file": str(aln_path.name if aln_path else ""),
                    "n_aligned_positions": "",
                    "n_identical": "",
                    "msa_pct_identity": "",
                    "n_substitutions": "",
                    "n_low_confidence_subs": "",
                    "ca_rmsd": "",
                    "n_ca_atoms_superposed": "",
                    "tm_score_ref": "",
                    "tm_score_orth": "",
                    "usalign_status": "",
                    "status": "missing_"
                    + "+".join(
                        [
                            x
                            for x, ok in [
                                ("alignment", aln_path),
                                ("ref_structure", ref_pdb),
                                ("orth_structure", orth_pdb),
                            ]
                            if not ok
                        ]
                    ),
                }
            )
            continue

        try:
            summary, subs, superimposed = compare_pair(
                og, ref_id, orth_id, ref_pdb, orth_pdb, aln_path, args.min_plddt
            )
        except Exception as exc:  # noqa: BLE001
            summaries.append(
                {
                    "Orthogroup": og,
                    "reference_id": ref_id,
                    "ortholog_id": orth_id,
                    "reference_structure": str(ref_pdb),
                    "ortholog_structure": str(orth_pdb),
                    "alignment_file": aln_path.name,
                    "n_aligned_positions": "",
                    "n_identical": "",
                    "msa_pct_identity": "",
                    "n_substitutions": "",
                    "n_low_confidence_subs": "",
                    "ca_rmsd": "",
                    "n_ca_atoms_superposed": "",
                    "tm_score_ref": "",
                    "tm_score_orth": "",
                    "usalign_status": "",
                    "status": f"error:{exc}",
                }
            )
            continue

        tm1, tm2, tm_status = run_usalign(args.usalign_bin, ref_pdb, orth_pdb)
        if tm1:
            summary["tm_score_ref"] = tm1
            summary["tm_score_orth"] = tm2
            summary["usalign_status"] = tm_status
        elif summary.get("tm_score_ref"):
            summary["usalign_status"] = "computed"

        if args.write_superimposed and superimposed is not None:
            out_pdb = super_dir / f"{og}__{safe_name(orth_id)}__on__{safe_name(ref_id)}.pdb"
            io.set_structure(superimposed)
            io.save(str(out_pdb))
            summary["superimposed_pdb"] = str(out_pdb.name)
        else:
            summary["superimposed_pdb"] = ""

        summaries.append(summary)
        all_subs.extend(subs)

    sum_fields = [
        "Orthogroup",
        "reference_id",
        "ortholog_id",
        "reference_structure",
        "ortholog_structure",
        "alignment_file",
        "n_aligned_positions",
        "n_identical",
        "msa_pct_identity",
        "n_substitutions",
        "n_low_confidence_subs",
        "ca_rmsd",
        "n_ca_atoms_superposed",
        "tm_score_ref",
        "tm_score_orth",
        "usalign_status",
        "superimposed_pdb",
        "status",
    ]
    with open(out / "structure_comparison_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(
            fh, fieldnames=sum_fields, delimiter="\t", extrasaction="ignore", restval=""
        )
        w.writeheader()
        w.writerows(summaries)

    sub_fields = [
        "Orthogroup",
        "reference_id",
        "ortholog_id",
        "msa_column",
        "ref_seq_pos",
        "orth_seq_pos",
        "ref_resnum",
        "orth_resnum",
        "ref_aa",
        "orth_aa",
        "substitution",
        "ref_plddt",
        "orth_plddt",
        "low_confidence",
    ]
    with open(out / "substitutions.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sub_fields, delimiter="\t")
        w.writeheader()
        w.writerows(all_subs)

    stage_report_structures(out / "curated_structures", super_dir, summaries, out / "substitutions.tsv")
    if args.curated_dir:
        publish_curated_comparison(Path(args.curated_dir), summaries, out / "structure_comparison_summary.tsv")

    n_ok = sum(1 for s in summaries if s.get("status") == "ok")
    print(
        f"[compare_structures] pairs={len(pairs)} ok={n_ok} "
        f"substitutions={len(all_subs)} → {out}"
    )


if __name__ == "__main__":
    main()
