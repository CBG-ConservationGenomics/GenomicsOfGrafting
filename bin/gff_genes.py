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
