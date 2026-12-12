#!/usr/bin/env python3
"""QC plant proteomes: keep one protein per gene, drop alt-haplotig proteins, then rename IDs.

The gene comes from the GFF3 CDS rows when they name the protein (NCBI), then
from a gene or locus tag in the FASTA header, then from the protein id itself
(Solyc04g078650.4.1, Niben101Scf00001g00001.1). The longest protein is kept.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

from gff_genes import gene_of_protein_from_gff, open_text_auto


ISOFORM_SUFFIX = re.compile(
    r"(?:\.(\d+)|_iso(\d+)|-T(\d+)|\.t(\d+)|_t(\d+))$", re.IGNORECASE
)
GENE_FROM_PROTEIN = re.compile(
    r"^(?P<gene>.+?)(?:\.\d+|_iso\d+|-T\d+|\.t\d+|_t\d+)?$", re.IGNORECASE
)
LOCUS_RES = [
    re.compile(r"^(Solyc\d+g\d+)", re.IGNORECASE),
    re.compile(r"^(AT[1-5MC]G\d+)", re.IGNORECASE),
    re.compile(r"^(Niben\d+Scf\w+g\d+)", re.IGNORECASE),
    re.compile(r"^(Niben\w+g\d+)", re.IGNORECASE),
    re.compile(r"^(Nb\w+g\d+)", re.IGNORECASE),
    re.compile(r"^(Cp[\w.]+g\d+)", re.IGNORECASE),
    re.compile(r"^(LOC\d+)", re.IGNORECASE),
    re.compile(r"^((?:XP|NP|WP|YP)_\d+)", re.IGNORECASE),
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", required=True, help="Input protein FASTA")
    p.add_argument("--species-id", required=True, help="Short species id, e.g. Sly")
    p.add_argument("--genus", required=True)
    p.add_argument("--species", required=True)
    p.add_argument("--out-fasta", required=True)
    p.add_argument("--out-map", required=True, help="TSV mapping original→new IDs")
    p.add_argument("--gff", default=None, help="Optional GFF3 for haplotig filtering")
    p.add_argument("--keep-longest-isoform", action="store_true", default=True)
    p.add_argument("--no-keep-longest-isoform", action="store_false", dest="keep_longest_isoform")
    p.add_argument("--drop-alt-haplotigs", action="store_true", default=True)
    p.add_argument("--no-drop-alt-haplotigs", action="store_false", dest="drop_alt_haplotigs")
    p.add_argument(
        "--haplotig-patterns",
        default="hap|haplotig|alt_?hap|_H2|unanchored_hap",
        help="Regex (case-insensitive) matching alt-haplotig seqids",
    )
    return p.parse_args()


def gene_key(seq_id: str) -> str:
    """Collapse isoform-like suffixes to a gene locus key."""
    for rx in LOCUS_RES:
        m = rx.match(seq_id)
        if m:
            return m.group(1)
    m = GENE_FROM_PROTEIN.match(seq_id)
    return m.group("gene") if m else seq_id


HEADER_GENE = re.compile(r"(?:\[(?:locus_tag|gene)=([^\]\s]+)\]|\b(?:locus|gene)[=:]([^\s;]+))", re.IGNORECASE)


def gene_from_header(description: str) -> str:
    m = HEADER_GENE.search(description or "")
    if not m:
        return ""
    return m.group(1) or m.group(2) or ""


def load_haplotig_seqids(gff_path: str | None, pattern: re.Pattern[str]) -> set[str]:
    bad: set[str] = set()
    if not gff_path:
        return bad
    path = Path(gff_path)
    if not path.exists():
        return bad
    gene_on_bad_seq: set[str] = set()
    with path.open() as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, _source, ftype, _s, _e, _sc, _st, _ph, attrs = parts
            if pattern.search(seqid):
                bad.add(seqid)
                # capture gene/protein names on haplotig scaffolds
                for key in ("ID", "Name", "protein_id", "gene", "locus_tag"):
                    m = re.search(rf"(?:^|;){key}=([^;]+)", attrs)
                    if m:
                        gene_on_bad_seq.add(m.group(1))
    bad.update(gene_on_bad_seq)
    return bad


def is_haplotig_header(header: str, pattern: re.Pattern[str]) -> bool:
    return bool(pattern.search(header))


def main() -> None:
    args = parse_args()
    hap_re = re.compile(args.haplotig_patterns, re.IGNORECASE)
    hap_ids = load_haplotig_seqids(args.gff, hap_re) if args.drop_alt_haplotigs else set()

    with open_text_auto(args.fasta) as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    after_hap = []
    for rec in records:
        if args.drop_alt_haplotigs:
            header = f"{rec.id} {rec.description}"
            if rec.id in hap_ids or is_haplotig_header(rec.id, hap_re):
                continue
            # Drop only if a haplotig-like token appears in the ID itself or known GFF set
            if hap_ids and any(tok in hap_ids for tok in header.split()):
                continue
        after_hap.append(rec)

    gff_genes = gene_of_protein_from_gff(args.gff)
    gene_of: dict[str, tuple[str, str]] = {}
    for rec in after_hap:
        from_gff = gff_genes.get(rec.id) or gff_genes.get(rec.id.split(".")[0])
        from_header = gene_from_header(rec.description)
        if from_gff:
            gene_of[rec.id] = (from_gff, "gff")
        elif from_header:
            gene_of[rec.id] = (from_header, "header")
        else:
            gene_of[rec.id] = (gene_key(rec.id), "id")

    if args.keep_longest_isoform:
        by_gene: dict[str, list] = defaultdict(list)
        for rec in after_hap:
            by_gene[gene_of[rec.id][0]].append(rec)
        kept = []
        for _gene, isoforms in by_gene.items():
            isoforms.sort(key=lambda r: (len(r.seq), r.id), reverse=True)
            kept.append(isoforms[0])
    else:
        kept = after_hap

    genus_sp = f"{args.genus}_{args.species}"
    out_records = []
    map_rows = []
    for rec in sorted(kept, key=lambda r: r.id):
        gene, source = gene_of[rec.id]
        orig = rec.id.replace(" ", "_")
        new_id = f"{args.species_id}|{genus_sp}|{orig}"
        map_rows.append(
            {
                "species_id": args.species_id,
                "genus_species": genus_sp,
                "original_id": orig,
                "gene_key": gene,
                "gene_source": source,
                "new_id": new_id,
                "length": len(rec.seq),
            }
        )
        rec.id = new_id
        rec.name = new_id
        rec.description = ""
        out_records.append(rec)

    Path(args.out_fasta).parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(out_records, args.out_fasta, "fasta")

    with open(args.out_map, "w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["species_id", "genus_species", "original_id", "gene_key", "gene_source", "new_id", "length"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(map_rows)

    sources = defaultdict(int)
    for row in map_rows:
        sources[row["gene_source"]] += 1
    source_text = ", ".join(f"{name}={count}" for name, count in sorted(sources.items()))
    print(
        f"[qc_and_rename] {args.species_id}: "
        f"input={len(records)} after_haplotig={len(after_hap)} "
        f"genes={len(out_records)} (gene from {source_text})"
    )


if __name__ == "__main__":
    main()
