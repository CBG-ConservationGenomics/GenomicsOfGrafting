#!/usr/bin/env python3
"""Write a browsable HTML report and a small folder of curated tables."""

from __future__ import annotations

import argparse
import csv
import html as html_lib
import json
import math
import re
import shutil
import sys
from datetime import date
from pathlib import Path

import gene_names
import make_family_table as family_table


SPECIES_LABELS = {
    "Sly": "S. lycopersicum",
    "Nbe": "N. benthamiana",
    "Ath": "A. thaliana",
    "Cpe": "C. pepo",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--families", required=True, help="gene_families_of_interest.tsv")
    p.add_argument("--wide-identity", required=True, help="gene_families_pctid_by_species.tsv")
    p.add_argument("--ranking", default=None, help="graft_candidate_ranking.tsv")
    p.add_argument("--alphafold-dir", default=None, help="Directory containing og_priority.tsv")
    p.add_argument("--provenance", nargs="*", default=[], help="Per-species download provenance TSVs")
    p.add_argument("--identity-matrix-pairs", default=None)
    p.add_argument("--identity-matrix-labels", default=None)
    p.add_argument(
        "--species-tree",
        default=None,
        help="OrthoFinder SpeciesTree_rooted.txt (Newick), drawn above the species columns",
    )
    p.add_argument(
        "--gene-trees",
        default=None,
        help="OrthoFinder Gene_Trees directory, or a Results directory that contains it",
    )
    p.add_argument(
        "--resolved-gene-trees",
        default=None,
        help="OrthoFinder Resolved_Gene_Trees directory. Used when that rooted tree exists",
    )
    p.add_argument(
        "--sequence-ids",
        default=None,
        help="OrthoFinder WorkingDirectory/SequenceIDs.txt, used to translate internal tip ids",
    )
    p.add_argument("--candidate-check", default=None, help="candidate_cds_check.tsv")
    p.add_argument(
        "--genes-of-interest",
        default=None,
        help="Gene list. A symbol written after the species is the Name column",
    )
    p.add_argument("--signalp", default=None, help="SignalP prediction table used by the Signal peptide filter")
    p.add_argument("--deeptmhmm", default=None, help="DeepTMHMM table used by the Transmembrane filter")
    p.add_argument(
        "--runtime-seconds",
        type=float,
        default=None,
        help="Seconds from job start until this report is written",
    )
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def load_matrices(pairs_path: str | None, labels_path: str | None) -> dict[str, dict]:
    """Square identity matrix for each orthogroup, keyed by sequence id."""
    if not pairs_path or not labels_path:
        return {}
    pairs_file = Path(pairs_path)
    labels_file = Path(labels_path)
    if not pairs_file.is_file() or not labels_file.is_file():
        return {}
    labels_by_og: dict[str, list[dict]] = {}
    with labels_file.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            labels_by_og.setdefault(row["Orthogroup"], []).append(row)
    values: dict[tuple[str, str, str], float] = {}
    with pairs_file.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pid = num(row.get("pct_identity"))
            if pid is None:
                continue
            og = row["Orthogroup"]
            values[(og, row["seq_a"], row["seq_b"])] = pid
            values[(og, row["seq_b"], row["seq_a"])] = pid
    matrices: dict[str, dict] = {}
    for og, rows in labels_by_og.items():
        ids = [row["sequence_id"] for row in rows]
        species = []
        for row, seq_id in zip(rows, ids):
            sid = (row.get("species_id") or "").strip()
            if not sid and "|" in seq_id:
                sid = seq_id.split("|", 1)[0]
            species.append(sid)
        grid = []
        for left in ids:
            grid.append([None if left == right else values.get((og, left, right)) for right in ids])
        matrices[og] = {
            "labels": [row["label"] for row in rows],
            "full": ids,
            "species": species,
            "reference": [row.get("is_reference") == "yes" for row in rows],
            "values": grid,
        }
    return matrices


_TIP_SUFFIX = re.compile(
    r"[._](clean|faa|fasta|fa|fas|pep|proteins|aa|txt)$",
    re.IGNORECASE,
)


def tip_candidates(label: str) -> list[str]:
    """Filename-style OrthoFinder tip names that might be a species id."""
    raw = label.strip().strip("'\"")
    found: list[str] = []

    def add(value: str) -> None:
        value = value.strip()
        if value and value not in found:
            found.append(value)

    add(raw)
    if "|" in raw:
        add(raw.split("|", 1)[0])
    current = raw
    for _ in range(4):
        nxt = _TIP_SUFFIX.sub("", current)
        if nxt == current:
            break
        current = nxt
        add(current)
    return found


def match_tip(label: str, known: set[str]) -> str | None:
    """Map a species-tree tip to a species id used in the identity matrix."""
    if not label or not known:
        return None
    lookup = {sid.lower(): sid for sid in known}
    raw = label.strip().strip("'\"")
    for cand in tip_candidates(label):
        if cand in known:
            return cand
        hit = lookup.get(cand.lower())
        if hit:
            return hit
    # OrthoFinder and Nextflow add prefixes and suffixes around the species id
    # (Sly.clean, 1.Sly.clean, Sly.clean.faa). A whole token still names the species.
    hits = []
    for token in re.split(r"[^A-Za-z0-9]+", raw):
        if not token:
            continue
        if token in known:
            hits.append(token)
            continue
        hit = lookup.get(token.lower())
        if hit:
            hits.append(hit)
    if not hits:
        return None
    return max(set(hits), key=len)


class _Clade:
    def __init__(self) -> None:
        self.name = ""
        self.length = 0.0
        self.children: list[_Clade] = []

    def terminals(self) -> list[_Clade]:
        if not self.children:
            return [self]
        tips: list[_Clade] = []
        for child in self.children:
            tips.extend(child.terminals())
        return tips

    def ladderize(self) -> None:
        """Put the clade with fewer tips first, matching a standard ladderized drawing."""
        self.children.sort(key=lambda child: len(child.terminals()))
        for child in self.children:
            child.ladderize()


_NEWICK_LENGTH = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")


def parse_newick(text: str) -> _Clade:
    """Read one Newick tree. Internal labels are kept and ignored by the heatmap."""
    raw = text.strip()
    if ";" in raw:
        raw = raw[: raw.rfind(";") + 1]
    if not raw:
        raise ValueError("empty Newick")
    pos = 0

    def skip() -> None:
        nonlocal pos
        while pos < len(raw) and raw[pos].isspace():
            pos += 1

    def skip_comment() -> None:
        """Ignore Newick [support] comments. They follow a name or a length."""
        nonlocal pos
        skip()
        while pos < len(raw) and raw[pos] == "[":
            depth = 0
            while pos < len(raw):
                char = raw[pos]
                pos += 1
                if char == "[":
                    depth += 1
                elif char == "]":
                    depth -= 1
                    if depth == 0:
                        break
            skip()

    def parse_name() -> str:
        nonlocal pos
        skip()
        if pos >= len(raw):
            return ""
        if raw[pos] == "'":
            pos += 1
            chars: list[str] = []
            while pos < len(raw):
                char = raw[pos]
                pos += 1
                if char == "'":
                    if pos < len(raw) and raw[pos] == "'":
                        chars.append("'")
                        pos += 1
                        continue
                    break
                chars.append(char)
            return "".join(chars).strip()
        start = pos
        while pos < len(raw) and raw[pos] not in ":,();[":
            pos += 1
        return raw[start:pos].strip()

    def parse_length() -> float:
        nonlocal pos
        skip()
        match = _NEWICK_LENGTH.match(raw, pos)
        if not match:
            return 0.0
        pos = match.end()
        return float(match.group(0))

    def parse_clade() -> _Clade:
        nonlocal pos
        skip()
        node = _Clade()
        if pos < len(raw) and raw[pos] == "(":
            pos += 1
            while True:
                node.children.append(parse_clade())
                skip()
                if pos < len(raw) and raw[pos] == ",":
                    pos += 1
                    continue
                if pos < len(raw) and raw[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"Newick ended inside a clade at position {pos}")
        node.name = parse_name()
        skip_comment()
        if pos < len(raw) and raw[pos] == ":":
            pos += 1
            node.length = parse_length()
        skip_comment()
        return node

    root = parse_clade()
    return root


def clade_payload(clade: _Clade, known: set[str]) -> dict | None:
    """Nested species tree, with tips renamed to species ids."""
    if not clade.children:
        sid = match_tip(clade.name or "", known)
        if not sid:
            return None
        return {"name": sid, "length": round(float(clade.length), 8), "children": []}
    children = []
    for child in clade.children:
        node = clade_payload(child, known)
        if node:
            children.append(node)
    if not children:
        return None
    if len(children) == 1:
        only = children[0]
        return {
            "name": only["name"],
            "length": round(float(clade.length) + float(only["length"]), 8),
            "children": only["children"],
        }
    return {"name": "", "length": round(float(clade.length), 8), "children": children}


def load_species_tree(
    path: str | None,
    known: set[str],
    notes: list[str] | None = None,
) -> dict | None:
    """Ladderized OrthoFinder species tree, or None when it cannot be used."""

    def note(message: str) -> None:
        print(f"[curate_results] {message}", file=sys.stderr)
        if notes is not None:
            notes.append(message)

    if not path:
        note("no species tree file was given to the report")
        return None
    if not known:
        note("no species ids were available to match the species tree")
        return None
    file = Path(path)
    if not file.is_file() or file.stat().st_size == 0:
        note(f"species tree file was missing or empty ({file.name})")
        return None
    try:
        tree = parse_newick(file.read_text())
        tree.ladderize()
    except Exception as exc:
        note(f"could not read species tree {file.name}: {exc}")
        return None
    order: list[str] = []
    seen: set[str] = set()
    unmatched: list[str] = []
    for tip in tree.terminals():
        sid = match_tip(tip.name or "", known)
        if not sid:
            if tip.name:
                unmatched.append(tip.name)
            continue
        if sid not in seen:
            seen.add(sid)
            order.append(sid)
    root = clade_payload(tree, known)
    if not order or root is None:
        tip_list = ", ".join(unmatched) or "none"
        known_list = ", ".join(sorted(known)) or "none"
        note(f"species tree tips did not match species ids (tips: {tip_list}; species ids: {known_list})")
        return None
    if unmatched:
        note("species tree tips not in the identity matrix: " + ", ".join(unmatched))
    return {"order": order, "root": root}


def species_ids_for_tree(species: list[dict], provenance: list[dict]) -> set[str]:
    """Short species ids from the identity table and the download records."""
    known = {sp["id"] for sp in species if sp.get("id")}
    for row in provenance:
        sid = (row.get("species_id") or "").strip()
        if sid:
            known.add(sid)
    return known


def normalize_matrix_species(matrix: dict, known: set[str]) -> None:
    """Store the short species id on each protein, including OrthoFinder filename tips."""
    species = []
    for sid, seq_id in zip(matrix["species"], matrix["full"]):
        hit = match_tip(sid, known) if sid else None
        if not hit and seq_id:
            hit = match_tip(seq_id, known)
        species.append(hit or sid)
    matrix["species"] = species


def reorder_matrix(matrix: dict, species_order: list[str]) -> dict:
    """Put proteins in species-tree order. Paralogs stay together, reference first."""
    species = matrix["species"]
    rank = {sid: i for i, sid in enumerate(species_order)}
    unknown = len(species_order)

    def sort_key(i: int) -> tuple:
        sid = species[i]
        return (
            rank.get(sid, unknown),
            "" if sid in rank else sid,
            0 if matrix["reference"][i] else 1,
            matrix["full"][i],
            i,
        )

    indices = sorted(range(len(species)), key=sort_key)
    return _permute_matrix(matrix, indices)


def reorder_matrix_by_sequence(matrix: dict, sequence_order: list[str]) -> dict:
    """Put proteins in gene-tree order. Sequences missing from the tree stay at the end."""
    rank = {sid: i for i, sid in enumerate(sequence_order)}
    unknown = len(sequence_order)
    indices = sorted(
        range(len(matrix["full"])),
        key=lambda i: (rank.get(matrix["full"][i], unknown), i),
    )
    return _permute_matrix(matrix, indices)


def _permute_matrix(matrix: dict, indices: list[int]) -> dict:
    values = matrix["values"]
    return {
        "labels": [matrix["labels"][i] for i in indices],
        "full": [matrix["full"][i] for i in indices],
        "species": [matrix["species"][i] for i in indices],
        "reference": [matrix["reference"][i] for i in indices],
        "values": [[values[i][j] for j in indices] for i in indices],
    }


def _id_key(value: str) -> str:
    return value.strip().strip("'\"").replace("|", "_")


_ACCESSION = re.compile(
    r"(Solyc\d+g\d+(?:\.\d+){0,2}|AT[1-5MC]G\d+(?:\.\d+)?|Niben\d+Scf\w+g\d+(?:\.\d+)?|(?:XP|NP|WP|YP)_\d+(?:\.\d+)?)",
    re.IGNORECASE,
)
_INTERNAL_ID = re.compile(r"(?:^|_)(\d+_\d+)$")


def _accession(value: str) -> str:
    match = _ACCESSION.search((value or "").replace("|", "_"))
    return match.group(1).upper() if match else ""


def _read_sequence_ids(path: Path, mapping: dict[str, str]) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        return
    for line in path.read_text(errors="replace").splitlines():
        if ":" not in line:
            continue
        internal, original = line.split(":", 1)
        original = original.strip().split()[0].rstrip(",")
        if internal.strip() and original and internal.strip() not in mapping:
            mapping[internal.strip()] = original


def load_sequence_aliases(gene_dir: Path, extra: str | None = None) -> dict[str, str]:
    """OrthoFinder internal id (0_42) to the original sequence id."""
    mapping: dict[str, str] = {}
    if extra:
        _read_sequence_ids(Path(extra), mapping)
    candidates = [
        gene_dir / "SequenceIDs.txt",
        gene_dir / "WorkingDirectory" / "SequenceIDs.txt",
        gene_dir.parent / "SequenceIDs.txt",
        gene_dir.parent / "WorkingDirectory" / "SequenceIDs.txt",
    ]
    for path in candidates:
        before = len(mapping)
        _read_sequence_ids(path, mapping)
        if len(mapping) > before:
            break
    return mapping


def _alias_for(tip: str, aliases: dict[str, str]) -> str | None:
    if tip in aliases:
        return aliases[tip]
    match = _INTERNAL_ID.search(tip)
    if match and match.group(1) in aliases:
        return aliases[match.group(1)]
    return None


def match_gene_tip(tip: str, seq_ids: list[str], aliases: dict[str, str]) -> str | None:
    """Map a gene-tree tip onto a protein id from the identity matrix."""
    raw = tip.strip().strip("'\"")
    if not raw or not seq_ids:
        return None
    options = [raw]
    mapped = _alias_for(raw, aliases)
    if mapped and mapped not in options:
        options.append(mapped)
    exact = set(seq_ids)
    for option in options:
        if option in exact:
            return option
    grouped: dict[str, list[str]] = {}
    tails: dict[str, list[str]] = {}
    accessions: dict[str, list[str]] = {}
    for seq_id in seq_ids:
        grouped.setdefault(_id_key(seq_id), []).append(seq_id)
        tails.setdefault(_id_key(seq_id.split("|")[-1]), []).append(seq_id)
        accession = _accession(seq_id)
        if accession:
            accessions.setdefault(accession, []).append(seq_id)
    for option in options:
        hits = grouped.get(_id_key(option))
        if hits and len(set(hits)) == 1:
            return hits[0]
    for option in options:
        hits = tails.get(_id_key(option.split("|")[-1]))
        if hits and len(set(hits)) == 1:
            return hits[0]
    for option in options:
        hits = accessions.get(_accession(option))
        if hits and len(set(hits)) == 1:
            return hits[0]
    return None


def _tree_file(directory: Path, og: str) -> Path | None:
    for name in (f"{og}_tree.txt", f"{og}.treefile", f"{og}_tree.nwk", f"{og}.nwk", f"{og}.txt"):
        path = directory / name
        if path.is_file() and path.stat().st_size:
            return path
    for path in sorted(directory.glob(f"{og}*tree*")):
        if path.is_file() and path.stat().st_size and path.suffix.lower() not in {".log", ".html"}:
            return path
    return None


def gene_tree_directories(*raw_paths: str | None) -> tuple[list[Path], list[Path]]:
    """Resolved-tree folders first, then the original Gene_Trees folders."""
    resolved: list[Path] = []
    original: list[Path] = []
    seen: set[Path] = set()

    def add(bucket: list[Path], path: Path) -> None:
        resolved_path = path.resolve()
        if resolved_path in seen or not path.is_dir():
            return
        seen.add(resolved_path)
        bucket.append(path)

    for raw in raw_paths:
        if not raw:
            continue
        path = Path(raw)
        if not path.is_dir():
            continue
        nested_resolved = path / "Resolved_Gene_Trees"
        nested_genes = path / "Gene_Trees"
        if nested_resolved.is_dir() or nested_genes.is_dir():
            add(resolved, nested_resolved)
            add(original, nested_genes)
            continue
        if "resolved" in path.name.lower():
            add(resolved, path)
        else:
            add(original, path)
    return resolved, original


def find_gene_tree(directories: list[Path], og: str) -> Path | None:
    for directory in directories:
        found = _tree_file(directory, og)
        if found is not None:
            return found
    return None


def load_gene_tree(path: Path, seq_ids: list[str], aliases: dict[str, str]) -> tuple[dict | None, str]:
    """Ladderized gene tree whose tips are identity-matrix sequence ids."""
    try:
        tree = parse_newick(path.read_text())
        tree.ladderize()
    except Exception as exc:
        return None, f"could not read {path.name}: {exc}"
    assigned: dict[int, str] = {}
    used: set[str] = set()
    unmatched: list[str] = []
    order: list[str] = []
    for tip in tree.terminals():
        hit = match_gene_tip(tip.name or "", seq_ids, aliases)
        if hit and hit not in used:
            used.add(hit)
            assigned[id(tip)] = hit
            order.append(hit)
        elif tip.name:
            unmatched.append(tip.name)

    def payload(clade: _Clade) -> dict | None:
        if not clade.children:
            name = assigned.get(id(clade))
            if not name:
                return None
            return {"name": name, "length": round(float(clade.length), 8), "children": []}
        children = []
        for child in clade.children:
            node = payload(child)
            if node:
                children.append(node)
        if not children:
            return None
        if len(children) == 1:
            only = children[0]
            return {
                "name": only["name"],
                "length": round(float(clade.length) + float(only["length"]), 8),
                "children": only["children"],
            }
        return {"name": "", "length": round(float(clade.length), 8), "children": children}

    root = payload(tree)
    if root is None or len(order) < 2:
        preview = ", ".join(unmatched[:8]) or "none"
        return None, f"gene tree tips did not match proteins in {path.stem} (tips: {preview})"
    return {"order": order, "root": root}, ""


def load_gene_trees(
    directory: str | None,
    matrices: dict[str, dict],
    resolved_directory: str | None = None,
    sequence_ids: str | None = None,
) -> tuple[dict[str, dict], dict[str, str]]:
    """One gene tree per orthogroup that has both a matrix and a Newick file.

    A resolved OrthoFinder tree is preferred. The original Gene_Trees file is
    used when the orthogroup has no resolved tree, which includes families
    with fewer than four sequences.
    """
    trees: dict[str, dict] = {}
    notes: dict[str, str] = {}
    resolved_dirs, gene_dirs = gene_tree_directories(resolved_directory, directory)
    if not resolved_dirs and not gene_dirs:
        return trees, notes
    aliases: dict[str, str] = {}
    for folder in [*resolved_dirs, *gene_dirs]:
        aliases.update(load_sequence_aliases(folder, sequence_ids))
    if sequence_ids:
        _read_sequence_ids(Path(sequence_ids), aliases)
    for og, matrix in matrices.items():
        tree = None
        note = ""
        found_file = False
        for folders in (resolved_dirs, gene_dirs):
            path = find_gene_tree(folders, og)
            if path is None:
                continue
            found_file = True
            tree, note = load_gene_tree(path, matrix.get("full") or [], aliases)
            if tree is not None:
                break
        if tree is not None:
            trees[og] = tree
            continue
        if not found_file:
            notes[og] = f"no OrthoFinder gene tree file for {og}"
        else:
            notes[og] = note
            print(f"[curate_results] {og}: {note}", file=sys.stderr)
    return trees, notes


def load_candidate_check(path: str | None) -> list[dict]:
    if not path:
        return []
    file = Path(path)
    if not file.is_file() or file.stat().st_size == 0:
        return []
    with file.open() as fh:
        header = fh.readline()
    if "query_gene" not in header or "status" not in header:
        return []
    return read_plain_tsv(str(file))


def read_plain_tsv(path: str) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_provenance(paths: list[str]) -> list[dict]:
    rows: list[dict] = []
    for path in paths:
        file = Path(path)
        if file.is_file() and file.stat().st_size:
            rows.extend(read_plain_tsv(str(file)))
    rows.sort(key=lambda row: (row.get("species_id") or "", row.get("proteins_source") or ""))
    return rows


def read_tsv(path: str | None) -> list[dict]:
    if not path:
        return []
    file = Path(path)
    if not file.is_file() or file.stat().st_size == 0:
        return []
    with file.open() as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    if not lines or "Orthogroup" not in lines[0]:
        return []
    import io

    return list(csv.DictReader(io.StringIO("".join(lines)), delimiter="\t"))


def num(value: str | None) -> float | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def split_list(value: str | None, sep: str) -> list[str]:
    if not value:
        return []
    return [part.strip() for part in str(value).split(sep) if part.strip()]


def mined_gene_count(records: list[dict]) -> int:
    """Literature genes that were placed in an orthogroup."""
    seen: set[tuple[str, str]] = set()
    for rec in records:
        genes = split_list(rec.get("genes"), ";")
        species = split_list(rec.get("queries"), ";")
        for i, gene in enumerate(genes):
            sid = species[i] if i < len(species) else ""
            seen.add((gene, sid))
    return len(seen)


def species_run_counts(provenance: list[dict], identity_species: list[dict]) -> tuple[int, int | None]:
    """Species included in the job, and how many of those were remote downloads."""
    if not provenance:
        return len(identity_species), None
    seen: set[str] = set()
    downloaded = 0
    for row in provenance:
        sid = (row.get("species_id") or "").strip()
        if not sid or sid in seen:
            continue
        seen.add(sid)
        if (row.get("source") or "").strip().lower() in {"ncbi", "url"}:
            downloaded += 1
    return len(seen), downloaded


def format_runtime(seconds: float | None) -> str:
    if seconds is None:
        return "—"
    total = max(0, int(round(float(seconds))))
    days, rem = divmod(total, 86400)
    hours, rem = divmod(rem, 3600)
    minutes, _secs = divmod(rem, 60)
    if days:
        return f"{days}d {hours}h" if hours else f"{days}d"
    if hours:
        return f"{hours}h {minutes}m" if minutes else f"{hours}h"
    if minutes:
        return f"{minutes}m"
    return f"{total}s"


_SPECIES_CODES = {"Ath", "Sly", "Nbe", "Cpe"}
_BINOMIALS = {
    "arabidopsis thaliana": "Ath",
    "solanum lycopersicum": "Sly",
    "nicotiana benthamiana": "Nbe",
    "cucurbita pepo": "Cpe",
}


def column_species(column_id: str) -> str:
    """Short species code from a column such as Ath or Ath_clean_Ath."""
    for token in re.split(r"[^A-Za-z]+", column_id or ""):
        if token in _SPECIES_CODES:
            return token
    return column_id


def reference_species_code(row: dict) -> str:
    """Species code of the characterized gene in this family."""
    genes = split_list(row.get("genes_of_interest"), ";")
    queries = split_list(row.get("query_species_ids"), ";")
    ref = (row.get("reference_gene") or "").strip()
    for gene, sid in zip(genes, queries):
        if gene == ref and sid:
            return column_species(sid)
    binomial = (row.get("reference_species") or "").strip().lower()
    for name, sid in _BINOMIALS.items():
        if binomial.startswith(name):
            return sid
    if queries:
        return column_species(queries[0])
    return ""


def drop_same_species_paralogs(matrix: dict) -> dict:
    """Keep the characterized protein and drop its other copies in that species."""
    species = matrix.get("species") or []
    reference = matrix.get("reference") or []
    ref_species = ""
    for sid, is_ref in zip(species, reference):
        if is_ref:
            ref_species = column_species(sid)
            break
    if not ref_species:
        return matrix
    keep = [
        i
        for i, (sid, is_ref) in enumerate(zip(species, reference))
        if is_ref or column_species(sid) != ref_species
    ]
    if len(keep) == len(species):
        return matrix
    return _permute_matrix(matrix, keep)


def identities_to_reference(matrix: dict) -> list[float]:
    reference = matrix.get("reference") or []
    if True not in reference:
        return []
    row = matrix["values"][reference.index(True)]
    return [value for value in row if value is not None]


def best_interspecific(identity: dict[str, float | None], reference_code: str) -> float | None:
    """Highest identity from the characterized protein to a different species."""
    values = []
    for column, value in identity.items():
        if value is None:
            continue
        if reference_code and column_species(column) == reference_code:
            continue
        values.append(value)
    return max(values) if values else None


def load_symbols(path: str | None) -> dict[str, str]:
    """Locus or query name to the symbol written beside its species."""
    if not path or not Path(path).is_file():
        return {}
    found: dict[str, str] = {}
    for query in gene_names.load_queries(path):
        symbol = gene_names.characterized_symbol(query.gene_name, query.taxon)
        if symbol:
            found[gene_names.norm(query.gene_name)] = symbol
    return found


def family_name(row: dict, symbols: dict[str, str]) -> str:
    """Symbol of the characterized gene. A locus or protein id is not used."""
    genes = split_list(row.get("genes_of_interest"), ";")
    ref = (row.get("reference_gene") or "").strip()
    for gene in [ref, *genes]:
        symbol = symbols.get(gene_names.norm(gene)) if gene else ""
        if symbol:
            return symbol
    preferred = (row.get("eggnog_preferred_name") or "").strip()
    if preferred and preferred not in {"-", "NA"} and not gene_names.is_identifier(preferred):
        return preferred
    if ref and not gene_names.is_identifier(ref):
        return ref
    return ""


def count_features(interpro: str, signalp: str, tm: str) -> tuple[int, str]:
    """InterPro domains, one signal peptide, and each transmembrane helix."""
    domains = [
        part.strip()
        for part in (interpro or "").split(";")
        if part.strip() and part.strip() not in {"-", "NA", "."}
    ]
    signal = _is_signal(signalp) or (not _is_signal(signalp) and _is_signal(tm))
    helices = _tm_helices(tm)
    total = len(domains) + (1 if signal else 0) + helices
    bits = []
    if domains:
        bits.append(f"{len(domains)} domain" + ("s" if len(domains) != 1 else ""))
    if signal:
        bits.append("signal peptide")
    if helices:
        bits.append(f"{helices} transmembrane helix" + ("es" if helices != 1 else ""))
    return total, ", ".join(bits)


def _is_signal(text: str) -> bool:
    return family_table.is_signal_prediction(text)


def _tm_helices(text: str) -> int:
    return family_table.transmembrane_helices(text)


def species_from_wide(rows: list[dict]) -> list[dict]:
    if not rows:
        return []
    prefix = "best_pct_id_"
    if not any(key.startswith(prefix) for key in rows[0]):
        prefix = "mean_pct_id_"
    species = []
    for key in rows[0]:
        if key.startswith(prefix):
            sid = key[len(prefix) :]
            species.append({"id": sid, "label": SPECIES_LABELS.get(sid, sid)})
    return species


def build_records(
    families: list[dict],
    wide: list[dict],
    ranking: list[dict],
    folding: list[dict],
    species: list[dict],
    symbols: dict[str, str] | None = None,
    signal_index: dict[str, str] | None = None,
    tm_index: dict[str, str] | None = None,
) -> list[dict]:
    wide_by = {r.get("Orthogroup", ""): r for r in wide}
    rank_by = {r.get("Orthogroup", ""): r for r in ranking}
    fold_by = {r.get("Orthogroup", ""): r for r in folding}

    records = []
    for row in families:
        og = row.get("Orthogroup", "")
        wide_row = wide_by.get(og, {})
        rank = rank_by.get(og, {})
        fold = fold_by.get(og, {})
        identity = {}
        ref_code = reference_species_code(row)
        for sp in species:
            best = num(wide_row.get(f"best_pct_id_{sp['id']}"))
            if best is None:
                best = num(wide_row.get(f"mean_pct_id_{sp['id']}"))
            if ref_code and column_species(sp["id"]) == ref_code:
                best = None
            identity[sp["id"]] = best
        priority = num(rank.get("priority_score"))
        if priority is None:
            priority = num(fold.get("priority_score"))
        members = [row.get("reference_id") or "", row.get("annotation_source_id") or ""]
        members.extend(split_list(row.get("matched_members"), ";"))
        members.extend(split_list(row.get("member_ids"), ","))
        member_ids = [item for item in members if item]
        signal_text = (row.get("signalp") or "").strip()
        if signal_index:
            found = family_table.signal_for_members(member_ids, signal_index)
            if found:
                signal_text = found
        tm_text = (row.get("deeptmhmm") or "").strip()
        if tm_index:
            found_tm = family_table.tm_for_members(member_ids, tm_index)
            if found_tm:
                tm_text = found_tm
        n_features, feature_note = count_features(
            row.get("interpro_domains", ""),
            signal_text,
            tm_text,
        )
        records.append(
            {
                "orthogroup": og,
                "genes": row.get("genes_of_interest", ""),
                "queries": row.get("query_species_ids", ""),
                "matched": row.get("matched_members", ""),
                "reference": row.get("reference_id", ""),
                "reference_gene": row.get("reference_gene", ""),
                "reference_species": row.get("reference_species", ""),
                "name": family_name(row, symbols or {}),
                "best_interspecific": best_interspecific(identity, reference_species_code(row)),
                "n_features": n_features,
                "feature_note": feature_note,
                "n_members": num(row.get("n_members")),
                "n_species": num(row.get("n_species_with_members")),
                "mean_id": num(row.get("mean_pct_id_to_ref")),
                "min_id": num(row.get("min_pct_id_to_ref")),
                "max_id": best_interspecific(identity, ref_code),
                "description": row.get("eggnog_description", ""),
                "gos": split_list(row.get("eggnog_gos"), ","),
                "interpro": row.get("interpro_domains", ""),
                "signalp": signal_text,
                "has_signal": _is_signal(signal_text) or _is_signal(tm_text),
                "has_tm": family_table.has_transmembrane(tm_text),
                "deeptmhmm": tm_text,
                "annotation_from": row.get("annotation_source_id", ""),
                "members": split_list(row.get("member_ids"), ","),
                "identity": identity,
                "priority_score": priority,
                "n_asr": num(rank.get("n_asr_subs_on_shift_branches")),
                "shift_subs": rank.get("example_shift_subs") or fold.get("example_shift_subs") or "",
                "divergence": rank.get("divergence_candidate") or fold.get("divergence_candidate") or "",
                "mantel_p": num(rank.get("partial_mantel_p")),
                "mean_div_failure": num(rank.get("mean_div_failure")),
                "mean_div_success": num(rank.get("mean_div_success")),
                "n_selection": num(rank.get("n_selection_hits")),
                "n_convergence": num(rank.get("n_convergence_ok")),
                "fold_rank": num(fold.get("fold_rank")),
                "matrix": None,
            }
        )

    def sort_key(rec: dict) -> tuple:
        priority = rec["priority_score"]
        best_id = rec["max_id"]
        return (
            -(priority if priority is not None else -1),
            -(best_id if best_id is not None else -1),
            rec["orthogroup"],
        )

    records.sort(key=sort_key)
    return records


def write_readme(path: Path, copied: list[str]) -> None:
    lines = [
        "Curated results",
        "===============",
        "",
        "Open index.html in a browser. The page is self-contained:",
        "search, sort, and expand a row for annotation and phenotype detail.",
        "genomes.html has protein counts and BUSCO. protein_alignments.html",
        "shows the OrthoFinder amino-acid alignments. OrthoFinder gene trees are",
        "drawn beside the identity matrices. The Name column is the characterized",
        "gene symbol. Best interspecific %ID is the closest protein from another",
        "species, and Features counts domains, signal peptides, and transmembrane",
        "helices. The Signal peptide filter keeps families with a SignalP peptide.",
        "The Transmembrane filter keeps families with a predicted helix.",
        "On the alignment pages, a feature switch keeps alignments that have that feature.",
        "Checkboxes on the alignment pages",
        "show or hide InterPro domains, signal peptides, transmembrane helices,",
        "and N-glycosylation sequons when those predictions exist.",
        "codon_alignments.html uses the same checkboxes on the codon alignment.",
        "structures.html opens AlphaFold models in Mol*. After structure",
        "comparison, superimposed/ holds the fitted ortholog PDBs, and",
        "structures/ next to that page holds those models, the reference",
        "PDBs, and substitutions.tsv. Choose the structures folder in the",
        "viewer. The structure page draws the characterized protein together",
        "with each checked homolog. The structure page lists the characterized",
        "protein and the closest protein in each other species. The page colors by species, by pLDDT,",
        "by the same domain tracks as the alignments, or by amino-acid",
        "differences from substitutions.tsv. Domain names are listed under",
        "the viewer and are not written across the cartoon.",
        "structure_comparisons.html sorts homologs by how much they differ",
        "from the characterized protein.",
        "candidates.html keeps a family when a failed graft differs and a",
        "successful graft that shares a species does not.",
        "Same-species paralogs are left out of the identity table.",
        "",
        "tables/",
    ]
    for name in copied:
        lines.append(f"  {name}")
    lines.append("")
    lines.append("These tables are copies of the pipeline outputs used to build the report.")
    lines.append("Priority score, when present, is the graft-candidate rank")
    lines.append("(ASR substitutions on phenotype-shift branches, divergence beyond")
    lines.append("relatedness, HyPhy hits, and convergence).")
    lines.append("")
    path.write_text("\n".join(lines))


HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Curated gene families</title>
<style>
  :root {
    --ink: #1c1915;
    --muted: #5e584e;
    --paper: #f3efe6;
    --card: #fffdf8;
    --line: #e3dacb;
    --green: #1b4332;
    --green-2: #2d6a4f;
    --leaf: #e7f3ec;
    --rust: #8a3e2b;
    --sand: #f4ecdc;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    color: var(--ink);
    background: var(--paper);
    font-family: "Avenir Next", "Segoe UI", sans-serif;
    font-size: 15px;
    line-height: 1.45;
  }
  .hero {
    background: var(--green);
    color: #f6f1e6;
    padding: 2.4rem 1.5rem 4.2rem;
  }
  .wrap { max-width: 1180px; margin: 0 auto; }
  .kicker {
    margin: 0 0 0.4rem;
    letter-spacing: 0.14em;
    text-transform: uppercase;
    font-size: 0.72rem;
    opacity: 0.75;
  }
  h1 {
    margin: 0;
    font-family: "Iowan Old Style", Palatino, Georgia, serif;
    font-weight: 500;
    font-size: 2.4rem;
    letter-spacing: -0.02em;
  }
  .lede { max-width: 40rem; margin: 0.7rem 0 0; color: #e4efe8; }
  .stats {
    display: grid;
    grid-template-columns: repeat(4, 1fr);
    gap: 0.8rem;
    margin-top: -2.4rem;
  }
  .stat {
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 10px;
    padding: 0.9rem 1rem 0.8rem;
    box-shadow: 0 8px 24px rgba(28, 25, 21, 0.05);
  }
  .stat b {
    display: block;
    font-family: "Iowan Old Style", Palatino, Georgia, serif;
    font-size: 1.7rem;
    font-weight: 500;
  }
  .stat span { color: var(--muted); font-size: 0.82rem; line-height: 1.3; }
  .panel {
    margin-top: 1.2rem;
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 12px;
    overflow: hidden;
  }
  h2 {
    margin: 0;
    padding: 0.9rem 1rem 0.15rem;
    font-family: "Iowan Old Style", Palatino, Georgia, serif;
    font-weight: 500;
    font-size: 1.25rem;
  }
  .source-note { margin: 0; padding: 0 1rem 0.7rem; color: var(--muted); font-size: 0.85rem; }
  tr.warn td { color: var(--rust); }
  td.url { word-break: break-all; }
  .heat-wrap { margin-top: 0.9rem; }
  .heat-note { margin: 0 0 0.55rem; color: var(--muted); font-size: 0.85rem; max-width: 52rem; }
  .heat-fig { display: flex; align-items: flex-start; gap: 0.35rem; }
  .heat-scroll { overflow-x: auto; min-width: 0; flex: 1 1 auto; }
  svg.heat-tree { flex: 0 0 168px; width: 168px; min-width: 168px; display: block; overflow: visible; }
  svg.heat-tree line, svg.col-tree line { stroke: #6d6458; stroke-width: 1.5; }
  tr.phylogeny th { position: static; padding: 0.15rem 0.2rem 0; border: 0; background: transparent; vertical-align: bottom; }
  svg.col-tree { display: block; overflow: visible; }
  .species-phylogeny { display: block; margin: 0.35rem 1rem 0.15rem; }
  .species-phylogeny line { stroke: #1b4332; stroke-width: 1.6; fill: none; }
  .species-phylogeny text { font-size: 12px; fill: #1c1915; font-family: "Avenir Next", "Segoe UI", sans-serif; }
  .species-phylogeny .binomial { font-style: italic; }
  .species-phylogeny line.scale { stroke-width: 1.2; }
  .species-phylogeny .scale-label { font-size: 11px; fill: #5c554b; }
  .tree-missing { margin: 0.7rem 1rem 0.2rem; color: var(--rust); font-size: 0.92rem; }
  svg.heat-tree text {
    fill: var(--muted);
    font-size: 11px;
    font-family: "Avenir Next", "Segoe UI", sans-serif;
  }
  table.heat { width: auto; border-collapse: separate; border-spacing: 3px; }
  table.heat th, table.heat td {
    position: static;
    padding: 0;
    border: 0;
    background: transparent;
    text-transform: none;
    letter-spacing: 0;
    font-weight: 500;
    vertical-align: middle;
  }
  table.heat th.col { height: 7.2rem; vertical-align: bottom; min-width: 2.7rem; }
  table.heat th.col span {
    display: inline-block;
    writing-mode: vertical-rl;
    transform: rotate(180deg);
    white-space: nowrap;
    font-size: 0.72rem;
    letter-spacing: 0;
    text-transform: none;
  }
  table.heat th.rowlab {
    text-align: right;
    padding-right: 0.45rem;
    white-space: nowrap;
    font-size: 0.75rem;
    color: var(--ink);
  }
  table.heat th.ref, table.heat th.ref span { font-weight: 700; }
  table.heat td.cell {
    width: 2.85rem;
    min-width: 2.85rem;
    height: 1.7rem;
    text-align: center;
    font-size: 0.68rem;
    font-variant-numeric: tabular-nums;
    border-radius: 2px;
  }
  table.heat td.diag { background: #f4efe6; }
  .heat-scale {
    display: flex;
    flex-wrap: wrap;
    gap: 0.35rem 0.45rem;
    align-items: center;
    margin-top: 0.45rem;
    color: var(--muted);
    font-size: 0.75rem;
  }
  .heat-scale i {
    width: 1.7rem;
    height: 0.7rem;
    display: inline-block;
    border-radius: 2px;
  }
  .toolbar {
    display: flex;
    flex-wrap: wrap;
    gap: 0.8rem 1.2rem;
    align-items: center;
    padding: 0.85rem 1rem;
    border-bottom: 1px solid var(--line);
    background: #fbf8f2;
  }
  input[type="search"] {
    flex: 1 1 16rem;
    border: 1px solid var(--line);
    background: white;
    border-radius: 8px;
    padding: 0.55rem 0.7rem;
    font: inherit;
    color: var(--ink);
  }
  label.check { color: var(--muted); font-size: 0.88rem; }
  .count { margin-left: auto; color: var(--muted); font-size: 0.82rem; }
  .scroller { overflow-x: auto; }
  table { width: 100%; border-collapse: collapse; }
  th, td { text-align: left; padding: 0.65rem 0.7rem; vertical-align: top; }
  th {
    position: sticky;
    top: 0;
    background: #f7f3eb;
    font-size: 0.75rem;
    letter-spacing: 0.04em;
    text-transform: uppercase;
    color: var(--muted);
    font-weight: 600;
    border-bottom: 1px solid var(--line);
    white-space: nowrap;
  }
  th button {
    all: unset;
    cursor: pointer;
  }
  th button:hover { color: var(--ink); }
  tbody tr.family { border-top: 1px solid var(--line); cursor: pointer; }
  tbody tr.family:hover { background: #fbf8f2; }
  tbody tr.family.open { background: var(--leaf); }
  .og { font-variant-numeric: tabular-nums; font-weight: 600; }
  .name { font-family: "Iowan Old Style", Palatino, Georgia, serif; }
  .muted { color: var(--muted); }
  .idcell {
    text-align: center;
    font-variant-numeric: tabular-nums;
    border-radius: 6px;
    min-width: 3.2rem;
  }
  .badges { display: flex; gap: 0.3rem; flex-wrap: wrap; }
  .badge {
    display: inline-block;
    border-radius: 999px;
    padding: 0.1rem 0.45rem;
    font-size: 0.72rem;
    letter-spacing: 0.03em;
    background: var(--sand);
    color: var(--ink);
  }
  .badge.sp { background: #f3ddd4; color: var(--rust); }
  .badge.tm { background: #e3eaf3; color: #23415f; }
  .badge.score { background: var(--green); color: #f6f1e6; }
  .detail td { background: #fbf8f2; border-top: none; cursor: default; }
  .detail-grid {
    display: grid;
    grid-template-columns: 9rem 1fr;
    gap: 0.35rem 0.8rem;
    padding: 0.3rem 0.2rem 0.6rem;
  }
  .detail-grid dt { color: var(--muted); font-size: 0.78rem; padding-top: 0.15rem; }
  .detail-grid dd { margin: 0; }
  .chips { display: flex; flex-wrap: wrap; gap: 0.3rem; }
  .chip {
    background: white;
    border: 1px solid var(--line);
    border-radius: 999px;
    padding: 0.05rem 0.45rem;
    font-size: 0.75rem;
  }
  .detail-grid dd { min-width: 0; }
  .members { font-variant-numeric: tabular-nums; font-size: 0.86rem; overflow-wrap: anywhere; }
  .legend {
    color: var(--muted);
    font-size: 0.82rem;
    padding: 0.2rem 0 1.5rem;
  }
  .empty { padding: 1.5rem; color: var(--muted); }
  .nav { display: flex; flex-wrap: wrap; gap: 1.1rem; margin: 1.15rem 0 0; }
  .nav a { color: #f6f1e6; text-decoration: none; border-bottom: 1px solid transparent; }
  .nav a[aria-current="page"] { border-bottom-color: #f6f1e6; }
  @media (max-width: 800px) {
    .stats { grid-template-columns: 1fr 1fr; }
    h1 { font-size: 1.8rem; }
  }
</style>
</head>
<body>
<header class="hero">
  <div class="wrap">
    <p class="kicker">GraftingGeneFamilies</p>
    <h1>Curated gene families</h1>
    <p class="lede">Orthogroups that contain the genes of interest, with percent identity to the reference, functional annotation, and graft-phenotype priority when that step was run.</p>
    <nav class="nav" aria-label="Summary pages">
      <a href="index.html" aria-current="page">Families</a>
      <a href="genomes.html">Genomes</a>
      <a href="protein_alignments.html">Protein alignments</a>
      <a href="codon_alignments.html">Codon alignments</a>
      <a href="structures.html">Structures</a>
      <a href="structure_comparisons.html">Comparisons</a>
      <a href="candidates.html">Candidates</a>
    </nav>
  </div>
</header>
<main class="wrap">
  <section class="stats" id="stats"></section>
  <section class="panel" id="sources-panel">
    <h2>Proteome sources</h2>
    <p class="source-note">Each remote file is recorded with the organism and annotation the source reported, the sequence count, and a checksum. A warning means that report does not match the species configured for the run.</p>
    <div class="scroller">
      <table>
        <thead>
          <tr>
            <th>ID</th><th>Configured</th><th>Source</th><th>Remote organism</th>
            <th>Accession or URL</th><th>Annotation</th><th>Proteins</th><th>Expected</th><th>Warning</th>
          </tr>
        </thead>
        <tbody id="sources"></tbody>
      </table>
    </div>
  </section>
  <section class="panel">
    <div class="toolbar">
      <input id="q" type="search" placeholder="Search gene, orthogroup, description, domain" aria-label="Search families">
      <label class="check"><input id="signals" type="checkbox"> Signal peptide</label>
      <label class="check"><input id="transmembrane" type="checkbox"> Transmembrane</label>
      <label class="check" id="ranked-wrap"><input id="ranked" type="checkbox"> Priority score &gt; 0</label>
      <span class="count" id="count"></span>
    </div>
    <div id="species-phylogeny">__SPECIES_TREE__</div>
    <div class="scroller">
      <table>
        <thead id="head"></thead>
        <tbody id="body"></tbody>
      </table>
    </div>
  </section>
  <p class="legend" id="legend"></p>
</main>
<script id="payload" type="application/json">__PAYLOAD__</script>
<script>
const DATA = JSON.parse(document.getElementById("payload").textContent);
const state = {
  q: "",
  signals: false,
  transmembrane: false,
  ranked: false,
  sort: DATA.has_ranking ? "priority_score" : "max_id",
  dir: "desc",
  open: null
};

const q = document.getElementById("q");
const signals = document.getElementById("signals");
const transmembrane = document.getElementById("transmembrane");
const ranked = document.getElementById("ranked");
if (!DATA.has_ranking) document.getElementById("ranked-wrap").hidden = true;

q.addEventListener("input", () => { state.q = q.value.trim().toLowerCase(); draw(); });
signals.addEventListener("change", () => { state.signals = signals.checked; draw(); });
transmembrane.addEventListener("change", () => { state.transmembrane = transmembrane.checked; draw(); });
ranked.addEventListener("change", () => { state.ranked = ranked.checked; draw(); });

function isSignal(s) {
  if (!s) return false;
  const t = s.trim().toUpperCase();
  if (!t || t === "OTHER" || t.startsWith("OTHER") || t === "NO_SP" || t === "NONE" || t === "NA") return false;
  return t.startsWith("SP") || t.startsWith("LIPO") || t.startsWith("TAT") || t.includes("SIGNAL");
}
function hasSignal(row) {
  if (typeof row.has_signal === "boolean") return row.has_signal;
  return isSignal(row.signalp) || isSignal(row.deeptmhmm);
}
function isTm(s) {
  if (!s) return false;
  const raw = s.trim();
  const t = raw.toLowerCase();
  if (!t || t === "glob" || t === "globular" || t === "none" || t === "no" || t === "other") return false;
  if (/M{4,}/.test(raw.replace(/\s+/g, ""))) return true;
  return t.includes("tm") || t.includes("transmem");
}
function hasTm(row) {
  if (typeof row.has_tm === "boolean") return row.has_tm;
  return isTm(row.deeptmhmm);
}
function fmt(n, digits) {
  if (n === null || n === undefined || Number.isNaN(n)) return "";
  return Number(n).toLocaleString(undefined, { maximumFractionDigits: digits, minimumFractionDigits: digits });
}
function idStyle(n) {
  if (n === null || n === undefined) return "background:#efeae2;color:#8a8378";
  const t = Math.max(0, Math.min(1, (n - 35) / 65));
  const r = Math.round(244 + (27 - 244) * t);
  const g = Math.round(236 + (67 - 236) * t);
  const b = Math.round(220 + (50 - 220) * t);
  const color = t > 0.55 ? "#f6f1e6" : "#1c1915";
  return `background:rgb(${r},${g},${b});color:${color}`;
}
function haystack(row) {
  return [
    row.orthogroup, row.genes, row.name, row.description, row.interpro,
    row.signalp, row.deeptmhmm, row.members.join(" "), row.gos.join(" ")
  ].join(" ").toLowerCase();
}
function valueFor(row, key) {
  if (key.startsWith("id:")) return row.identity[key.slice(3)];
  return row[key];
}
function compare(a, b) {
  const va = valueFor(a, state.sort);
  const vb = valueFor(b, state.sort);
  const dir = state.dir === "asc" ? 1 : -1;
  const aMiss = va === null || va === undefined || va === "";
  const bMiss = vb === null || vb === undefined || vb === "";
  if (aMiss && bMiss) return a.orthogroup.localeCompare(b.orthogroup);
  if (aMiss) return 1;
  if (bMiss) return -1;
  if (typeof va === "number" && typeof vb === "number") return (va - vb) * dir;
  return String(va).localeCompare(String(vb)) * dir;
}
function filtered() {
  return DATA.families.filter(row => {
    if (state.q && !haystack(row).includes(state.q)) return false;
    if (state.signals && !hasSignal(row)) return false;
    if (state.transmembrane && !hasTm(row)) return false;
    if (state.ranked && !(row.priority_score > 0)) return false;
    return true;
  }).sort(compare);
}
function columns() {
  const cols = [
    { key: "orthogroup", label: "Orthogroup" },
    { key: "genes", label: "Genes of interest" },
    { key: "name", label: "Name", title: "Gene symbol of the characterized gene" }
  ];
  DATA.species.forEach(sp => cols.push({
    key: "id:" + sp.id,
    label: sp.id,
    title: "Closest protein to the reference in " + sp.label
  }));
  cols.push({ key: "max_id", label: "Best %ID", title: "Closest protein from another species. Paralogs of the characterized gene are not included." });
  cols.push({ key: "best_interspecific", label: "Best interspecific %ID", title: "Highest identity between the characterized protein and a protein from another species" });
  cols.push({ key: "n_features", label: "Features", title: "InterPro domains, signal peptides, and transmembrane helices" });
  if (DATA.has_ranking) cols.push({ key: "priority_score", label: "Priority" });
  if (DATA.has_folding) cols.push({ key: "fold_rank", label: "Fold rank" });
  return cols;
}
function drawHead() {
  const head = document.getElementById("head");
  const cols = columns();
  const cells = cols.map(col => {
    if (col.nosort) return `<th>${col.label}</th>`;
    const mark = state.sort === col.key ? (state.dir === "asc" ? " ↑" : " ↓") : "";
    const title = col.title ? ` title="${col.title}"` : "";
    return `<th><button type="button" data-sort="${col.key}"${title}>${col.label}${mark}</button></th>`;
  }).join("");
  let phy = "";
  const speciesAt = cols.findIndex(col => col.key.startsWith("id:"));
  const nSp = cols.filter(col => col.key.startsWith("id:")).length;
  if (DATA.species_tree && DATA.species_tree.root && speciesAt >= 0 && nSp > 0) {
    const lead = 1 + speciesAt;
    const after = cols.length - speciesAt - nSp;
    const tail = after > 0 ? `<th colspan="${after}"></th>` : "";
    phy = `<tr class="phylogeny"><th colspan="${lead}"></th><th class="phy" colspan="${nSp}"><svg class="col-tree" role="img" aria-label="OrthoFinder species tree"></svg></th>${tail}</tr>`;
  }
  head.innerHTML = phy + `<tr><th></th>${cells}</tr>`;
  head.querySelectorAll("button").forEach(btn => {
    btn.addEventListener("click", () => {
      const key = btn.dataset.sort;
      if (state.sort === key) state.dir = state.dir === "asc" ? "desc" : "asc";
      else { state.sort = key; state.dir = key === "orthogroup" || key === "genes" || key === "name" ? "asc" : "desc"; }
      draw();
    });
  });
}
function heatColor(n) {
  const t = Math.max(0, Math.min(1, (Number(n) - 55) / 40));
  const r = Math.round(246 + (110 - 246) * t);
  const g = Math.round(228 + (42 - 228) * t);
  const b = Math.round(210 + (18 - 210) * t);
  return { background: `rgb(${r},${g},${b})`, color: t > 0.58 ? "#f8f1e8" : "#1c1915" };
}
function matrixSpecies(m) {
  if (m.species && m.species.length === m.labels.length) return m.species;
  return m.full.map(id => id.includes("|") ? id.split("|")[0] : "");
}
function matrixHtml(row) {
  const m = row.matrix;
  if (!m || !m.labels || !m.labels.length) return "";
  const species = matrixSpecies(m);
  const onTree = !!(row.gene_tree && row.gene_tree.root);
  const head = m.labels.map((label, i) => {
    const mark = m.reference[i] ? " *" : "";
    return `<th class="col${m.reference[i] ? " ref" : ""}" title="${esc(m.full[i])}"><span>${esc(label)}${mark}</span></th>`;
  }).join("");
  const body = m.labels.map((label, i) => {
    const mark = m.reference[i] ? " *" : "";
    const cells = m.values[i].map((val, j) => {
      if (i === j) return `<td class="cell diag"></td>`;
      if (val === null || val === undefined) return `<td class="cell"></td>`;
      const style = heatColor(val);
      const title = `${m.labels[i]} vs ${m.labels[j]}: ${fmt(val, 1)}%`;
      return `<td class="cell" style="background:${style.background};color:${style.color}" title="${esc(title)}">${fmt(val, 1)}</td>`;
    }).join("");
    return `<tr data-seq="${esc(m.full[i])}" data-species="${esc(species[i] || "")}"><th class="rowlab${m.reference[i] ? " ref" : ""}" title="${esc(m.full[i])}">${esc(label)}${mark}</th>${cells}</tr>`;
  }).join("");
  const scale = [60, 70, 80, 90, 100].map(n => {
    const style = heatColor(n);
    return `<i style="background:${style.background}"></i><span>${n}%</span>`;
  }).join("");
  const note = onTree
    ? "Rows and columns follow this family's OrthoFinder gene tree, top to bottom and left to right. The tree on the left uses those branch lengths. The characterized protein is marked *. A protein absent from the tree is listed after the tips."
    : (row.gene_tree_status
      ? `Pairwise identity for every protein in this alignment. Gene tree was not drawn. ${row.gene_tree_status}`
      : "Pairwise identity for every protein in this alignment. The characterized protein is marked * and listed first. Paralogs from that same species are omitted.");
  const table = `<table class="heat"><thead><tr><th></th>${head}</tr></thead><tbody>${body}</tbody></table>`;
  const fig = onTree
    ? `<div class="heat-fig" data-og="${esc(row.orthogroup)}"><svg class="heat-tree" width="168" height="1" role="img" aria-label="OrthoFinder gene tree"></svg><div class="heat-scroll">${table}</div></div>`
    : table;
  return `<div class="heat-wrap">
    <p class="heat-note">${note}</p>
    ${fig}
    <div class="heat-scale">${scale}</div>
  </div>`;
}
function pruneTree(node, present) {
  if (!node) return null;
  const kids = (node.children || []).map(child => pruneTree(child, present)).filter(Boolean);
  const tip = !node.children || !node.children.length;
  if (tip) {
    return present.has(node.name)
      ? { name: node.name, length: Number(node.length) || 0, children: [] }
      : null;
  }
  if (!kids.length) return null;
  if (kids.length === 1) {
    const only = kids[0];
    return {
      name: only.name || "",
      length: (Number(node.length) || 0) + (Number(only.length) || 0),
      children: only.children
    };
  }
  return { name: "", length: Number(node.length) || 0, children: kids };
}
function asCladogram(node, isRoot) {
  return {
    name: node.name || "",
    length: isRoot ? 0 : 1,
    children: (node.children || []).map(child => asCladogram(child, false))
  };
}
function treeSpan(node) {
  const kids = node.children || [];
  if (!kids.length) return Number(node.length) || 0;
  return (Number(node.length) || 0) + Math.max.apply(null, kids.map(treeSpan));
}
function placeTree(node, parentX, tipY) {
  const x = parentX + (Number(node.length) || 0);
  node.x = x;
  const kids = node.children || [];
  if (!kids.length) {
    node.y = tipY[node.name];
    return;
  }
  kids.forEach(child => placeTree(child, x, tipY));
  node.y = kids.reduce((sum, child) => sum + child.y, 0) / kids.length;
}
function niceDistance(span) {
  if (!(span > 0)) return null;
  const raw = span / 4;
  const pow = Math.pow(10, Math.floor(Math.log10(raw)));
  const frac = raw / pow;
  const nice = frac < 1.5 ? 1 : frac < 3.5 ? 2 : frac < 7.5 ? 5 : 10;
  return nice * pow;
}
function formatDistance(step) {
  if (step >= 0.1) return String(Math.round(step * 1000) / 1000);
  if (step >= 0.01) return step.toFixed(2);
  if (step >= 0.001) return step.toFixed(3);
  return step.toExponential(0);
}
function svgEl(name, attrs) {
  const el = document.createElementNS("http://www.w3.org/2000/svg", name);
  Object.keys(attrs).forEach(key => el.setAttribute(key, attrs[key]));
  return el;
}
function alignColumnTree() {
  if (!DATA.species_tree || !DATA.species_tree.root) return;
  const svg = document.querySelector("svg.col-tree");
  const cell = svg && svg.parentElement;
  if (!svg || !cell) return;
  const cellBox = cell.getBoundingClientRect();
  const tips = {};
  document.querySelectorAll('#head button[data-sort^="id:"]').forEach(btn => {
    const box = btn.getBoundingClientRect();
    if (box.width < 2) return;
    tips[btn.dataset.sort.slice(3)] = box.left - cellBox.left + box.width / 2;
  });
  const present = new Set(Object.keys(tips));
  if (!present.size) return;
  let pruned = pruneTree(DATA.species_tree.root, present);
  if (!pruned) return;
  if (!(treeSpan(pruned) > 0)) pruned = asCladogram(pruned, true);
  placeTree(pruned, 0, tips);
  let maxX = 0;
  (function walkMax(node) {
    if (node.x > maxX) maxX = node.x;
    (node.children || []).forEach(walkMax);
  })(pruned);
  const depth = 64;
  const scale = maxX > 0 ? depth / maxX : 1;
  const height = depth + 14;
  const width = Math.max(cellBox.width, 10);
  svg.setAttribute("width", String(width));
  svg.setAttribute("height", String(height));
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.style.width = width + "px";
  svg.style.height = height + "px";
  while (svg.firstChild) svg.removeChild(svg.firstChild);
  const yOf = node => 6 + node.x * scale;
  const addLine = (x1, y1, x2, y2) => {
    svg.appendChild(svgEl("line", {
      x1: x1.toFixed(2), y1: y1.toFixed(2), x2: x2.toFixed(2), y2: y2.toFixed(2)
    }));
  };
  (function drawNode(node) {
    const y = yOf(node);
    (node.children || []).forEach(child => {
      addLine(child.y, y, child.y, yOf(child));
      drawNode(child);
    });
    if (node.children && node.children.length > 1) {
      const xs = node.children.map(child => child.y);
      addLine(Math.min.apply(null, xs), y, Math.max.apply(null, xs), y);
    }
  })(pruned);
  (function drawTips(node) {
    if (node.children && node.children.length) {
      node.children.forEach(drawTips);
      return;
    }
    addLine(node.y, yOf(node), node.y, height - 1);
  })(pruned);
}
function alignTrees() {
  document.querySelectorAll(".heat-fig").forEach(fig => {
    const svg = fig.querySelector("svg.heat-tree");
    const table = fig.querySelector("table.heat");
    if (!svg || !table) return;
    const og = fig.getAttribute("data-og");
    const family = (DATA.families || []).find(row => row.orthogroup === og);
    const tree = family && family.gene_tree;
    if (!tree || !tree.root) {
      svg.remove();
      return;
    }
    const known = new Set(tree.order || []);
    const figTop = fig.getBoundingClientRect().top;
    const entries = [];
    table.querySelectorAll("tbody tr").forEach((tr, index) => {
      const sid = tr.getAttribute("data-seq") || "";
      if (!known.has(sid)) return;
      const box = tr.getBoundingClientRect();
      entries.push({
        sid,
        index,
        height: box.height,
        y: (box.top - figTop) + box.height / 2
      });
    });
    const tipRows = {};
    const measured = entries.some(entry => entry.height >= 2);
    const headH = 118;
    const rowH = 34;
    entries.forEach(entry => {
      const y = measured ? entry.y : headH + entry.index * rowH + rowH / 2;
      if (!tipRows[entry.sid]) tipRows[entry.sid] = [];
      tipRows[entry.sid].push(y);
    });
    const present = new Set(Object.keys(tipRows));
    if (!present.size) {
      svg.remove();
      return;
    }
    let pruned = pruneTree(tree.root, present);
    if (!pruned) {
      svg.remove();
      return;
    }
    const phylogram = treeSpan(pruned) > 0;
    if (!phylogram) pruned = asCladogram(pruned, true);
    const tipY = {};
    Object.keys(tipRows).forEach(sid => {
      const ys = tipRows[sid];
      tipY[sid] = ys.reduce((sum, y) => sum + y, 0) / ys.length;
    });
    placeTree(pruned, 0, tipY);
    let maxX = 0;
    (function walkMax(node) {
      if (node.x > maxX) maxX = node.x;
      (node.children || []).forEach(walkMax);
    })(pruned);
    const pad = 8;
    const inner = 128;
    const leader = 26;
    const width = pad + inner + leader;
    const scale = maxX > 0 ? inner / maxX : 1;
    const tableBottom = table.getBoundingClientRect().bottom - figTop;
    const xOf = node => pad + node.x * scale;
    const right = width - 1;
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    const addLine = (x1, y1, x2, y2) => {
      svg.appendChild(svgEl("line", {
        x1: x1.toFixed(2), y1: y1.toFixed(2), x2: x2.toFixed(2), y2: y2.toFixed(2)
      }));
    };
    (function drawNode(node) {
      const x = xOf(node);
      (node.children || []).forEach(child => {
        addLine(x, child.y, xOf(child), child.y);
        drawNode(child);
      });
      if (node.children && node.children.length > 1) {
        const ys = node.children.map(child => child.y);
        addLine(x, Math.min.apply(null, ys), x, Math.max.apply(null, ys));
      }
    })(pruned);
    (function drawTips(node) {
      if (node.children && node.children.length) {
        node.children.forEach(drawTips);
        return;
      }
      const ys = tipRows[node.name] || [node.y];
      const x = xOf(node);
      if (ys.length === 1) {
        addLine(x, ys[0], right, ys[0]);
        return;
      }
      const bar = right - 9;
      const y1 = Math.min.apply(null, ys);
      const y2 = Math.max.apply(null, ys);
      addLine(x, tipY[node.name], bar, tipY[node.name]);
      addLine(bar, y1, bar, y2);
      ys.forEach(y => addLine(bar, y, right, y));
    })(pruned);
    const head = table.querySelector("thead");
    const headBottom = head ? head.getBoundingClientRect().bottom - figTop : 0;
    if (headBottom > 36 || !measured) {
      svg.appendChild(svgEl("text", { x: String(pad), y: "16" })).textContent = "gene tree";
    }
    if (phylogram && (headBottom > 36 || !measured)) {
      const step = niceDistance(maxX);
      const barW = step ? step * scale : 0;
      if (step && barW >= 18 && barW <= inner) {
        const y = measured ? Math.min(headBottom - 16, 36) : 28;
        addLine(pad, y, pad + barW, y);
        const labelX = pad + barW + 6;
        if (labelX < width - 28) {
          const label = svgEl("text", { x: labelX.toFixed(2), y: (y + 4).toFixed(2) });
          label.textContent = formatDistance(step);
          svg.appendChild(label);
        }
      }
    }
    const svgWidth = width.toFixed(2);
    const nRows = table.querySelectorAll("tbody tr").length;
    const svgHeight = (measured ? Math.max(tableBottom, 1) : headH + nRows * rowH).toFixed(2);
    svg.setAttribute("width", svgWidth);
    svg.setAttribute("height", svgHeight);
    svg.setAttribute("viewBox", `0 0 ${svgWidth} ${svgHeight}`);
    svg.style.width = svgWidth + "px";
    svg.style.height = svgHeight + "px";
    svg.style.flex = "0 0 " + svgWidth + "px";
  });
}
function esc(s) {
  return String(s ?? "").replace(/[&<>"']/g, ch => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
  }[ch]));
}
function badges(row) {
  const bits = [];
  if (isSignal(row.signalp)) bits.push('<span class="badge sp">Signal peptide</span>');
  if (isTm(row.deeptmhmm)) bits.push('<span class="badge tm">TM helix</span>');
  return bits.join("") || '<span class="muted">—</span>';
}
function detail(row) {
  const items = [];
  const add = (label, html) => { if (html) items.push(`<dt>${label}</dt><dd>${html}</dd>`); };
  const characterized = [row.name || row.reference_gene, row.reference_species].filter(Boolean).join(" · ");
  add("Characterized gene", esc(characterized));
  add("Description", esc(row.description));
  if (row.gos.length) add("GO", `<div class="chips">${row.gos.map(g => `<span class="chip">${esc(g)}</span>`).join("")}</div>`);
  add("InterPro", esc(row.interpro));
  add("SignalP", esc(row.signalp));
  add("DeepTMHMM", esc(row.deeptmhmm));
  add("Reference", esc(row.reference));
  add("Matched queries", esc(row.matched));
  if (row.n_members !== null) add("Members", `${fmt(row.n_members, 0)} proteins in ${fmt(row.n_species, 0)} species`);
  if (row.members.length) add("Protein IDs", `<div class="members">${row.members.map(esc).join(", ")}</div>`);
  add("Annotation from", esc(row.annotation_from));
  if (DATA.has_ranking || row.priority_score !== null) {
    add("Priority score", row.priority_score === null ? "" : fmt(row.priority_score, 0));
    add("ASR on shift branches", row.n_asr === null ? "" : fmt(row.n_asr, 0));
    add("Example substitutions", esc(row.shift_subs));
    add("Divergence beyond relatedness", esc(row.divergence));
    add("Partial Mantel p", row.mantel_p === null ? "" : fmt(row.mantel_p, 3));
    add("HyPhy hits", row.n_selection === null ? "" : fmt(row.n_selection, 0));
    add("Convergence tests", row.n_convergence === null ? "" : fmt(row.n_convergence, 0));
  }
  if (row.fold_rank !== null) add("AlphaFold queue", `fold rank ${fmt(row.fold_rank, 0)}`);
  const min = row.min_id === null ? "—" : fmt(row.min_id, 1);
  const max = row.max_id === null ? "—" : fmt(row.max_id, 1);
  const matrixOrder = row.gene_tree
    ? "the matrix below keeps homologs from other species, in this family's OrthoFinder gene-tree order."
    : "the matrix below keeps homologs from other species.";
  add("% identity to reference", `Closest protein is ${max}%. The most distant protein is ${min}%. Each species column is that closest protein, and ${matrixOrder}`);
  return `<tr class="detail"><td></td><td colspan="${columns().length}"><dl class="detail-grid">${items.join("")}</dl>${matrixHtml(row)}</td></tr>`;
}
function draw() {
  drawHead();
  const rows = filtered();
  const body = document.getElementById("body");
  if (!rows.length) {
    const empty = state.transmembrane && state.signals && !state.q
      ? "No families have a signal peptide and a transmembrane helix."
      : state.transmembrane && !state.q
      ? "No families have a predicted transmembrane helix."
      : state.signals && !state.q
      ? "No families have a signal peptide."
      : "No families match.";
    body.innerHTML = `<tr><td class="empty" colspan="${columns().length + 1}">${empty}</td></tr>`;
  } else {
    body.innerHTML = rows.map(row => {
      const open = state.open === row.orthogroup;
      const ids = DATA.species.map(sp => {
        const n = row.identity[sp.id];
        const text = n === null || n === undefined ? "·" : fmt(n, 0);
        return `<td class="idcell" style="${idStyle(n)}" title="${esc(sp.label)}">${text}</td>`;
      }).join("");
      const priority = row.priority_score === null ? ""
        : (row.priority_score > 0
          ? `<span class="badge score">${fmt(row.priority_score, 0)}</span>`
          : `<span class="muted">${fmt(row.priority_score, 0)}</span>`);
      const fold = row.fold_rank === null ? "" : fmt(row.fold_rank, 0);
      const extra = (DATA.has_ranking ? `<td>${priority}</td>` : "") + (DATA.has_folding ? `<td>${fold}</td>` : "");
      return `<tr class="family${open ? " open" : ""}" data-og="${esc(row.orthogroup)}">
        <td>${open ? "▾" : "▸"}</td>
        <td class="og">${esc(row.orthogroup)}</td>
        <td>${esc(row.genes)}</td>
        <td class="name" title="${esc(row.name || "")}">${esc(row.name) || '<span class="muted">—</span>'}</td>
        ${ids}
        <td class="idcell" style="${idStyle(row.max_id)}" title="Closest protein from another species">${row.max_id === null ? "·" : fmt(row.max_id, 0)}</td>
        <td class="idcell" style="${idStyle(row.best_interspecific)}" title="Highest identity to a protein from another species">${row.best_interspecific === null || row.best_interspecific === undefined ? "·" : fmt(row.best_interspecific, 0)}</td>
        <td class="features" title="${esc(row.feature_note || "No domains, signal peptide, or transmembrane helix")}">${row.n_features ? fmt(row.n_features, 0) : "·"}</td>
        ${extra}
      </tr>${open ? detail(row) : ""}`;
    }).join("");
    body.querySelectorAll("tr.family").forEach(tr => {
      tr.addEventListener("click", () => {
        state.open = state.open === tr.dataset.og ? null : tr.dataset.og;
        draw();
      });
    });
  }
  document.getElementById("count").textContent = `${rows.length} of ${DATA.families.length}`;
  alignColumnTree();
  alignTrees();
  requestAnimationFrame(() => { alignColumnTree(); alignTrees(); });
}
const summary = DATA.summary || {};
const cards = [
  ["Genes mined", summary.genes_mined, "Literature genes placed in an orthogroup"],
  ["Species in run", summary.species_in_run, "Species whose proteomes were included in this job"],
  ["Proteomes downloaded", summary.proteomes_downloaded == null ? "—" : summary.proteomes_downloaded, "Remote NCBI or URL protein downloads. A local file is not counted."],
  ["Run time", summary.runtime || "—", "Time from job start until this report was written"]
];
document.getElementById("stats").innerHTML = cards.map(([label, value, tip]) =>
  `<article class="stat" title="${esc(tip)}"><b>${esc(value)}</b><span>${esc(label)}</span></article>`
).join("");
const bits = [`Report date ${esc(DATA.generated)}.`];
bits.push("Genes mined are the literature genes placed in an orthogroup. Species in the run are the proteomes included in this job. Proteomes downloaded counts remote NCBI or URL fetches, not a local file. Run time is from job start until this report.");
bits.push("Name is the gene symbol of the characterized gene. Each species column is the closest protein from that species to the characterized protein. Paralogs in the characterized species are left blank and are omitted from the heatmap. Best %ID is the closest protein from another species. Features counts InterPro domains, a signal peptide, and transmembrane helices. Darker green is higher identity.");
if (DATA.species_tree) bits.push("The OrthoFinder species tree is drawn at the top of the table. Branch lengths are substitutions per site, from the concatenated alignment of single-copy orthologs; the scale bar under the tree shows that unit.");
else if (DATA.species_tree_status) bits.push("Species tree was not drawn. " + DATA.species_tree_status);
bits.push("Open a family to see its identity heatmap. When OrthoFinder wrote a gene tree for that family, the heatmap follows the gene tree and the tree is drawn beside the matrix.");
if (DATA.has_ranking) bits.push("Priority adds ASR substitutions on phenotype-shift branches, divergence beyond species relatedness, HyPhy hits, and convergence.");
if (DATA.has_folding) bits.push("Fold rank is the AlphaFold queue order (1 is first).");
if (DATA.candidate_check) bits.push(`Characterized CDS check: ${DATA.candidate_check.n_match} of ${DATA.candidate_check.n} reference sequences match the annotation CDS and protein. See tables/candidate_cds_check.tsv.`);
bits.push("TSV copies are in the tables folder beside this file.");
document.getElementById("legend").textContent = bits.join(" ");
function renderSources() {
  const rows = DATA.provenance || [];
  const panel = document.getElementById("sources-panel");
  if (!rows.length) {
    panel.hidden = true;
    return;
  }
  document.getElementById("sources").innerHTML = rows.map(row => {
    const ann = [row.annotation_name, row.annotation_date].filter(Boolean).join(" · ");
    return `<tr class="${row.warning ? "warn" : ""}">
      <td>${esc(row.species_id)}</td>
      <td>${esc(row.configured_taxon)}</td>
      <td>${esc(row.source)}</td>
      <td>${esc(row.remote_organism) || "—"}</td>
      <td class="url">${esc(row.proteins_source)}</td>
      <td>${esc(ann) || "—"}</td>
      <td>${esc(row.n_proteins)}</td>
      <td>${esc(row.expected_protein_coding) || "—"}</td>
      <td>${esc(row.warning) || ""}</td>
    </tr>`;
  }).join("");
}
renderSources();
draw();
</script>
</body>
</html>
"""


def species_binomials(provenance: list[dict], matrices: dict | None = None) -> dict[str, str]:
    """Genus and species for each species id, from the download record or the renamed protein ids."""
    names: dict[str, str] = {}
    for row in provenance:
        sid = (row.get("species_id") or "").strip()
        taxon = (row.get("configured_taxon") or row.get("remote_organism") or "").replace("_", " ").split()
        if sid and len(taxon) >= 2 and sid not in names:
            names[sid] = f"{taxon[0]} {taxon[1]}"
    for matrix in (matrices or {}).values():
        for sid, seq_id in zip(matrix.get("species") or [], matrix.get("full") or []):
            parts = (seq_id or "").split("|")
            if sid and sid not in names and len(parts) >= 3 and "_" in parts[1]:
                names[sid] = parts[1].replace("_", " ")
    return names


def nice_distance(span: float) -> float | None:
    if not span > 0:
        return None
    raw = span / 4
    power = 10 ** math.floor(math.log10(raw))
    frac = raw / power
    nice = 1 if frac < 1.5 else 2 if frac < 3.5 else 5 if frac < 7.5 else 10
    return nice * power


def format_distance(step: float) -> str:
    if step >= 0.1:
        return f"{round(step, 3):g}"
    if step >= 0.01:
        return f"{step:.2f}"
    if step >= 0.001:
        return f"{step:.3f}"
    return f"{step:.0e}"


def species_tree_svg(tree: dict, names: dict[str, str] | None = None) -> str:
    """Static phylogeny, so the tree is in the page even before JavaScript runs."""
    names = names or {}
    root = tree["root"]
    order = tree["order"]
    y_of = {sid: index for index, sid in enumerate(order)}
    row_h = 22
    pad = 10
    depth_w = 220

    def walk_span(node: dict, equal: bool) -> float:
        kids = node.get("children") or []
        length = 1.0 if equal else float(node.get("length") or 0)
        if not kids:
            return length
        return length + max(walk_span(child, equal) for child in kids)

    equal = walk_span(root, False) <= 0
    placed: dict[int, tuple[float, float]] = {}

    def place(node: dict, parent_x: float) -> None:
        kids = node.get("children") or []
        raw = float(node.get("length") or 0)
        if equal:
            raw = 0.0 if parent_x == 0 and kids else 1.0
        x = parent_x + raw
        if not kids:
            y = pad + y_of.get(node.get("name") or "", 0) * row_h + row_h / 2
            placed[id(node)] = (x, y)
            return
        for child in kids:
            place(child, x)
        child_y = [placed[id(child)][1] for child in kids]
        placed[id(node)] = (x, sum(child_y) / len(child_y))

    place(root, 0)
    max_x = max((pos[0] for pos in placed.values()), default=1) or 1
    scale = depth_w / max_x
    tips_h = pad * 2 + max(len(order), 1) * row_h
    step = None if equal else nice_distance(max_x)
    height = tips_h + (34 if step else 0)
    longest = max((len(names.get(sid, "")) + len(sid) + 3 for sid in order), default=8)
    width = 16 + depth_w + 16 + int(longest * 7.2)
    title = "OrthoFinder species tree" + ("" if equal else ", branch lengths in substitutions per site")
    parts = [
        f'<svg class="species-phylogeny" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-label="{title}">'
    ]

    def draw(node: dict) -> None:
        x, y = placed[id(node)]
        sx = 16 + x * scale
        kids = node.get("children") or []
        for child in kids:
            cx, cy = placed[id(child)]
            parts.append(
                f'<line x1="{sx:.1f}" y1="{cy:.1f}" x2="{16 + cx * scale:.1f}" y2="{cy:.1f}"/>'
            )
            draw(child)
        if len(kids) > 1:
            ys = [placed[id(child)][1] for child in kids]
            parts.append(f'<line x1="{sx:.1f}" y1="{min(ys):.1f}" x2="{sx:.1f}" y2="{max(ys):.1f}"/>')
        if not kids and node.get("name"):
            sid = str(node["name"])
            binomial = names.get(sid)
            if binomial:
                label = f'<tspan class="binomial">{html_lib.escape(binomial)}</tspan> ({html_lib.escape(sid)})'
            else:
                label = html_lib.escape(sid)
            parts.append(f'<text x="{sx + 8:.1f}" y="{y + 4:.1f}">{label}</text>')

    draw(root)
    if step:
        bar = step * scale
        y = tips_h + 10
        parts.append(f'<line class="scale" x1="16" y1="{y}" x2="{16 + bar:.1f}" y2="{y}"/>')
        parts.append(f'<line class="scale" x1="16" y1="{y - 4}" x2="16" y2="{y + 4}"/>')
        parts.append(f'<line class="scale" x1="{16 + bar:.1f}" y1="{y - 4}" x2="{16 + bar:.1f}" y2="{y + 4}"/>')
        parts.append(
            f'<text class="scale-label" x="16" y="{y + 18}">{format_distance(step)} substitutions per site</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    table_dir = outdir / "tables"
    table_dir.mkdir(parents=True, exist_ok=True)

    families = read_tsv(args.families)
    wide = read_tsv(args.wide_identity)
    ranking = read_tsv(args.ranking)
    folding: list[dict] = []
    af_dir = Path(args.alphafold_dir) if args.alphafold_dir else None
    if af_dir and af_dir.is_dir():
        folding = read_tsv(str(af_dir / "og_priority.tsv"))

    species = species_from_wide(wide)
    signal_index = family_table.index_signalp(family_table.read_signalp_rows(args.signalp))
    tm_index = family_table.index_deeptmhmm(family_table.read_tsv(args.deeptmhmm))
    records = build_records(
        families,
        wide,
        ranking,
        folding,
        species,
        load_symbols(args.genes_of_interest),
        signal_index,
        tm_index,
    )
    provenance = load_provenance(args.provenance)
    candidate_check = load_candidate_check(args.candidate_check)
    n_run, n_downloaded = species_run_counts(provenance, species)
    matrices = load_matrices(args.identity_matrix_pairs, args.identity_matrix_labels)
    known_species = species_ids_for_tree(species, provenance)
    tree_notes: list[str] = []
    species_tree = load_species_tree(args.species_tree, known_species, tree_notes)
    if species_tree:
        for matrix in matrices.values():
            normalize_matrix_species(matrix, known_species)
        on_tree = set(species_tree["order"])
        for og, matrix in list(matrices.items()):
            if any(sid in on_tree for sid in matrix["species"]):
                matrices[og] = reorder_matrix(matrix, species_tree["order"])
        rank = {sid: i for i, sid in enumerate(species_tree["order"])}
        species.sort(key=lambda sp: (rank.get(sp["id"], len(rank)), sp["id"]))
    gene_trees, gene_notes = load_gene_trees(
        args.gene_trees,
        matrices,
        args.resolved_gene_trees,
        args.sequence_ids,
    )
    print(f"[curate_results] {len(gene_trees)} of {len(matrices)} identity matrices have an OrthoFinder gene tree")
    for og, gene_tree in gene_trees.items():
        matrices[og] = reorder_matrix_by_sequence(matrices[og], gene_tree["order"])
    for og, matrix in list(matrices.items()):
        matrices[og] = drop_same_species_paralogs(matrix)
    for rec in records:
        matrix = matrices.get(rec["orthogroup"])
        rec["matrix"] = matrix
        if matrix:
            vals = identities_to_reference(matrix)
            if vals:
                rec["max_id"] = max(vals)
                rec["min_id"] = min(vals)
                rec["mean_id"] = sum(vals) / len(vals)
        gene_tree = gene_trees.get(rec["orthogroup"])
        if gene_tree:
            rec["gene_tree"] = gene_tree
        elif rec["orthogroup"] in gene_notes:
            rec["gene_tree_status"] = gene_notes[rec["orthogroup"]]
    payload = {
        "generated": date.today().isoformat(),
        "species": species,
        "has_ranking": bool(ranking),
        "has_folding": bool(folding),
        "provenance": provenance,
        "summary": {
            "genes_mined": mined_gene_count(records),
            "species_in_run": n_run,
            "proteomes_downloaded": n_downloaded,
            "runtime": format_runtime(args.runtime_seconds),
        },
        "families": records,
    }
    if species_tree:
        payload["species_tree"] = species_tree
    elif tree_notes:
        payload["species_tree_status"] = tree_notes[0]
    if candidate_check:
        payload["candidate_check"] = {
            "n": len(candidate_check),
            "n_match": sum(1 for row in candidate_check if row.get("status") == "match"),
        }
    html = HTML.replace("__PAYLOAD__", json.dumps(payload, ensure_ascii=False).replace("<", "\\u003c"))
    if species_tree:
        banner = species_tree_svg(species_tree, species_binomials(provenance, matrices))
    else:
        reason = tree_notes[0] if tree_notes else "No species tree file was passed."
        banner = f'<p class="tree-missing">Species tree was not drawn. {html_lib.escape(reason)}</p>'
    html = html.replace("__SPECIES_TREE__", banner)
    (outdir / "index.html").write_text(html)

    copied = []

    def copy_table(src: str | None, name: str, rows: list[dict]) -> None:
        if not rows or not src:
            return
        shutil.copyfile(src, table_dir / name)
        copied.append(name)

    copy_table(args.families, "gene_families_of_interest.tsv", families)
    copy_table(args.wide_identity, "gene_families_pctid_by_species.tsv", wide)
    copy_table(args.ranking, "graft_candidate_ranking.tsv", ranking)
    if folding and af_dir:
        copy_table(str(af_dir / "og_priority.tsv"), "alphafold_og_priority.tsv", folding)
    if provenance:
        dest = table_dir / "download_provenance.tsv"
        with dest.open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(provenance[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(provenance)
        copied.append("download_provenance.tsv")
    copy_table(args.candidate_check, "candidate_cds_check.tsv", candidate_check)
    copy_table(args.identity_matrix_pairs, "identity_matrix_pairs.tsv", read_plain_tsv(args.identity_matrix_pairs) if args.identity_matrix_pairs else [])
    copy_table(args.identity_matrix_labels, "identity_matrix_labels.tsv", read_plain_tsv(args.identity_matrix_labels) if args.identity_matrix_labels else [])

    write_readme(outdir / "README.txt", copied)
    print(f"[curate_results] {len(records)} families → {outdir / 'index.html'}")


if __name__ == "__main__":
    main()
