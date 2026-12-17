#!/usr/bin/env python3
"""Gene behind each protein id in a GFF3.

NCBI protein ids (XP_, NP_) and NCBI CDS names (lcl|NC_..._cds_NP_..._1)
carry no gene. The GFF3 CDS rows name the protein, and locus_tag, gene, or
the mRNA's parent names the gene. Protein QC, the featureCounts annotation,
and the expression gene list use the same rule, so their gene keys agree.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from urllib.parse import unquote


def open_text_auto(path: str | Path):
    """Open plain text or gzip (detected by magic bytes 1f 8b)."""
    p = Path(path)
    with p.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, "rt")
    return p.open("rt")


def _attr(attrs: str, key: str) -> str:
    m = re.search(rf"(?:^|;){key}=([^;]+)", attrs)
    return m.group(1).strip() if m else ""


def _strip_prefix(value: str) -> str:
    for prefix in ("gene-", "gene:", "rna-", "transcript:"):
        if value.startswith(prefix):
            return value[len(prefix) :]
    return value


def gene_of_protein_from_gff(gff_path: str | Path | None) -> dict[str, str]:
    """Map each protein id (with and without its version) to its gene."""
    if not gff_path:
        return {}
    path = Path(gff_path)
    if not path.is_file() or path.stat().st_size == 0:
        return {}
    parent_of: dict[str, str] = {}
    gene_ids: set[str] = set()
    cds_rows: list[tuple[str, str, str]] = []
    with open_text_auto(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype, attrs = parts[2], parts[8]
            feature_id = _attr(attrs, "ID")
            parent = _attr(attrs, "Parent").split(",")[0]
            if ftype in {"gene", "pseudogene"} and feature_id:
                gene_ids.add(feature_id)
            if feature_id and parent:
                parent_of[feature_id] = parent
            if ftype == "CDS":
                protein = _attr(attrs, "protein_id")
                if protein:
                    named = _attr(attrs, "locus_tag") or _attr(attrs, "gene")
                    cds_rows.append((protein, named, parent))
    mapping: dict[str, str] = {}
    for protein, named, parent in cds_rows:
        gene = named
        if not gene:
            node = parent
            for _ in range(5):
                if not node or node in gene_ids:
                    break
                node = parent_of.get(node, "")
            gene = _strip_prefix(node) if node else ""
        if not gene:
            continue
        mapping.setdefault(protein, gene)
        mapping.setdefault(protein.split(".")[0], gene)
    return mapping


def exon_features(gff_path: str | Path) -> list[tuple[str, int, int, str, str]]:
    """(seqid, start, end, strand, gene) for every exon, with the gene named as for proteins."""
    parent_of: dict[str, str] = {}
    gene_ids: set[str] = set()
    exons: list[tuple[str, int, int, str, str, str]] = []
    with open_text_auto(gff_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype, attrs = parts[2], parts[8]
            feature_id = _attr(attrs, "ID")
            parent = _attr(attrs, "Parent").split(",")[0]
            if ftype in {"gene", "pseudogene"} and feature_id:
                gene_ids.add(feature_id)
            if feature_id and parent:
                parent_of[feature_id] = parent
            if ftype == "exon":
                try:
                    start, end = int(parts[3]), int(parts[4])
                except ValueError:
                    continue
                named = _attr(attrs, "locus_tag") or _attr(attrs, "gene")
                exons.append((parts[0], start, end, parts[6] if parts[6] in "+-" else "+", named, parent))
    features = []
    for seqid, start, end, strand, named, parent in exons:
        gene = named
        if not gene:
            node = parent
            for _ in range(5):
                if not node or node in gene_ids:
                    break
                node = parent_of.get(node, "")
            gene = _strip_prefix(node) if node else ""
        if gene:
            features.append((seqid, start, end, strand, gene))
    return features


def gene_maps(paths: list[str | Path]) -> dict[str, dict[str, str]]:
    """Species id (file name before .gff3) to its protein-to-gene map."""
    maps: dict[str, dict[str, str]] = {}
    for item in paths:
        path = Path(item)
        if not path.name.endswith(".gff3"):
            continue
        mapping = gene_of_protein_from_gff(path)
        if mapping:
            maps[path.name[: -len(".gff3")]] = mapping
    return maps


_GENERIC_PRODUCTS = {
    "",
    "hypothetical protein",
    "uncharacterized protein",
    "unknown protein",
    "protein of unknown function",
    "expressed protein",
}


def _parse_go_attrs(attrs: str) -> dict[str, str]:
    """Extract {GO:NNNNNNN: label} from RefSeq go_* and standard Ontology_term/Dbxref attributes."""
    terms: dict[str, str] = {}
    for key in ("go_process", "go_function", "go_component"):
        raw = _attr(attrs, key)
        if not raw:
            continue
        for entry in raw.split(","):
            parts = unquote(entry).split("|")
            if len(parts) >= 2:
                label = parts[0].strip()
                code = parts[1].strip()
                if code.startswith("GO:"):
                    go_id = code
                elif code.isdigit():
                    go_id = f"GO:{code.zfill(7)}"
                else:
                    continue
                if label or go_id not in terms:
                    terms[go_id] = label or go_id
    for key in ("Ontology_term", "Dbxref"):
        raw = _attr(attrs, key)
        if not raw:
            continue
        for match in re.finditer(r"GO:\d{7}", unquote(raw)):
            go_id = match.group(0)
            terms.setdefault(go_id, go_id)
    return terms


def _resolve_gene(named: str, parent: str, parent_of: dict[str, str], gene_ids: set[str]) -> str:
    if named:
        return named
    node = parent
    for _ in range(5):
        if not node or node in gene_ids:
            break
        node = parent_of.get(node, "")
    return _strip_prefix(node) if node else ""


def gene_annotations_from_gff(gff_path: str | Path | None) -> dict[str, dict]:
    """Map each gene name to {symbol, description, go_terms} from a GFF3 file."""
    if not gff_path:
        return {}
    path = Path(gff_path)
    if not path.is_file() or path.stat().st_size == 0:
        return {}
    parent_of: dict[str, str] = {}
    gene_ids: set[str] = set()
    records: list[tuple[str, str, str, str, str, dict[str, str]]] = []
    with open_text_auto(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype, attrs = parts[2], parts[8]
            feature_id = _attr(attrs, "ID")
            parent = _attr(attrs, "Parent").split(",")[0]
            if ftype in {"gene", "pseudogene"} and feature_id:
                gene_ids.add(feature_id)
            if feature_id and parent:
                parent_of[feature_id] = parent
            if ftype not in {"gene", "mRNA", "transcript", "CDS"}:
                continue
            locus = _attr(attrs, "locus_tag")
            symbol = unquote(_attr(attrs, "gene") or _attr(attrs, "Name"))
            desc = ""
            for key in ("product", "description", "Note"):
                val = _attr(attrs, key)
                if val:
                    desc = unquote(val).replace("%2C", ",").replace("%3B", ";").strip()
                    if desc:
                        break
            go_terms = _parse_go_attrs(attrs)
            if not locus and not symbol and not desc and not go_terms:
                continue
            named = locus or (_strip_prefix(feature_id) if ftype == "gene" and feature_id else "")
            records.append((ftype, named, parent, symbol, desc, go_terms))
    out: dict[str, dict] = {}
    for ftype, named, parent, symbol, desc, go_terms in records:
        gene = _resolve_gene(named, parent, parent_of, gene_ids)
        if not gene:
            continue
        entry = out.setdefault(gene, {"symbol": "", "description": "", "go_terms": {}})
        if symbol and symbol != gene and (not entry["symbol"] or ftype == "gene"):
            entry["symbol"] = symbol
        if desc:
            cur = entry["description"]
            if not cur or (cur.lower() in _GENERIC_PRODUCTS and desc.lower() not in _GENERIC_PRODUCTS):
                entry["description"] = desc
        for go_id, label in go_terms.items():
            if go_id not in entry["go_terms"] or (entry["go_terms"][go_id] == go_id and label != go_id):
                entry["go_terms"][go_id] = label
    return out


def annotation_maps(paths: list[str | Path]) -> dict[str, dict[str, dict]]:
    """Species id (file name before .gff3) to its gene annotation map."""
    maps: dict[str, dict[str, dict]] = {}
    for item in paths:
        path = Path(item)
        if not path.name.endswith(".gff3"):
            continue
        mapping = gene_annotations_from_gff(path)
        if mapping:
            maps[path.name[: -len(".gff3")]] = mapping
    return maps
