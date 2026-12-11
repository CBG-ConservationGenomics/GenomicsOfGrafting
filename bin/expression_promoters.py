#!/usr/bin/env python3
"""Upstream sequence and a small set of plant promoter motifs.

The genome must be the assembly that produced the GFF. The window is taken
upstream of the gene start, on the transcribed strand, and stops at the
contig edge when the gene is near it. Motifs are counted on both strands of
that window.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv


MOTIFS = (
    ("AuxRE", "TGTCTC"),
    ("W-box", "TTGACC"),
    ("G-box", "CACGTG"),
    ("GCC-box", "GCCGCC"),
)
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
PROMOTER_FIELDS = (
    "Orthogroup",
    "gene",
    "species_id",
    "locus_id",
    "chrom",
    "strand",
    "upstream_bp",
    "motif",
    "count",
    "positions",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--genome", nargs="+", required=True, help="Chromosome FASTA. Species id is taken from <id>.genome.fna")
    parser.add_argument("--gff", nargs="+", required=True, help="GFF from the same assembly. <id>.gff3 pairs with <id>.genome.fna")
    parser.add_argument("--upstream", type=int, default=1500)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def read_fasta(path: str | Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name:
                sequences[name] = "".join(chunks).upper()
            name = line[1:].split()[0]
            chunks = []
        elif name:
            chunks.append(line.strip())
    if name:
        sequences[name] = "".join(chunks).upper()
    return sequences


def gff_genes(path: str | Path) -> dict[str, tuple[str, int, int, str]]:
    """Locus key to chrom, start, end, strand. Gene features win over mRNA."""
    found: dict[str, tuple[str, int, int, str, int]] = {}
    for line in Path(path).read_text(errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        feature = parts[2]
        if feature not in {"gene", "mRNA"}:
            continue
        try:
            start = int(parts[3])
            end = int(parts[4])
        except ValueError:
            continue
        rank = 0 if feature == "gene" else 1
        strand = parts[6] if parts[6] in {"+", "-"} else "+"
        attributes = parts[8]
        tokens = []
        for item in attributes.split(";"):
            if "=" not in item:
                continue
            key, value = item.split("=", 1)
            if key.strip() in {"ID", "Name", "locus_tag", "gene_id", "Alias"}:
                tokens.append(value.strip().strip('"'))
        for token in tokens:
            bare = token.split(":")[-1]
            for value in (token, bare):
                key = locus_key(value)
                if not key:
                    continue
                current = found.get(key)
                if current is None or rank < current[4]:
                    found[key] = (parts[0], start, end, strand, rank)
    return {key: value[:4] for key, value in found.items()}


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def sequence_for(genome: dict[str, str], chrom: str) -> str:
    """Sequence named in the GFF. A one-piece Niben contig is stored as NameCtg001."""
    if chrom in genome:
        return genome[chrom]
    head = chrom.split()[0]
    if head in genome:
        return genome[head]
    matches = [
        name
        for name in genome
        if name.startswith(chrom) and name[len(chrom):].startswith("Ctg")
    ]
    if len(matches) == 1:
        return genome[matches[0]]
    return ""


def upstream_sequence(
    genome: dict[str, str],
    location: tuple[str, int, int, str],
    window: int,
) -> str:
    chrom, start, end, strand = location
    sequence = sequence_for(genome, chrom)
    if not sequence or window < 1:
        return ""
    if strand == "-":
        begin = end
        finish = min(len(sequence), end + window)
        extracted = sequence[begin:finish]
        return reverse_complement(extracted)
    begin = max(0, start - 1 - window)
    finish = max(0, start - 1)
    return sequence[begin:finish]


def motif_hits(sequence: str) -> list[tuple[str, int, str]]:
    if not sequence:
        return []
    forward = sequence.upper()
    reverse = reverse_complement(forward)
    hits = []
    for name, motif in MOTIFS:
        positions = []
        start = 0
        while True:
            at = forward.find(motif, start)
            if at < 0:
                break
            positions.append(str(at + 1))
            start = at + 1
        start = 0
        while True:
            at = reverse.find(motif, start)
            if at < 0:
                break
            positions.append(f"{at + 1}-")
            start = at + 1
        if positions:
            hits.append((name, len(positions), ",".join(positions)))
    return hits


def scan_promoters(
    targets: list[dict],
    genome: dict[str, str],
    genes: dict[str, tuple[str, int, int, str]],
    window: int,
) -> list[dict]:
    rows = []
    for target in targets:
        key = locus_key(target.get("locus_id") or "")
        location = genes.get(key)
        if location is None:
            continue
        sequence = upstream_sequence(genome, location, window)
        for motif, count, positions in motif_hits(sequence):
            rows.append(
                {
                    "Orthogroup": target.get("Orthogroup") or "",
                    "gene": target.get("gene") or "",
                    "species_id": target.get("species_id") or "",
                    "locus_id": target.get("locus_id") or "",
                    "chrom": location[0],
                    "strand": location[3],
                    "upstream_bp": len(sequence),
                    "motif": motif,
                    "count": count,
                    "positions": positions,
                }
            )
    return rows


def assembly_pairs(genomes: list[str], gffs: list[str]) -> list[tuple[str, str, str]]:
    """Pair <id>.genome.fna with <id>.gff3. One unnamed pair is kept as given."""
    gff_by_id = {}
    for path in gffs:
        name = Path(path).name
        if name.endswith(".gff3"):
            gff_by_id[name[: -len(".gff3")]] = path
        elif name.endswith(".gff"):
            gff_by_id[name[: -len(".gff")]] = path
    pairs = []
    for genome in genomes:
        name = Path(genome).name
        species = name[: -len(".genome.fna")] if name.endswith(".genome.fna") else ""
        gff = gff_by_id.get(species) if species else None
        if species and gff:
            pairs.append((species, genome, gff))
    if pairs:
        return pairs
    if len(genomes) == 1 and len(gffs) == 1:
        return [("", genomes[0], gffs[0])]
    return []


def scan_assemblies(targets: list[dict], pairs: list[tuple[str, str, str]], window: int) -> list[dict]:
    rows = []
    for species, genome, gff in pairs:
        chosen = targets
        if species:
            chosen = [row for row in targets if (row.get("species_id") or "") == species]
        rows.extend(scan_promoters(chosen, read_fasta(genome), gff_genes(gff), window))
    return rows


def main() -> None:
    args = parse_args()
    pairs = assembly_pairs(args.genome, args.gff)
    rows = scan_assemblies(read_tsv(args.targets), pairs, args.upstream)
    write_tsv(args.out, rows, PROMOTER_FIELDS)
    print(f"[expression_promoters] {len(rows)} motif hits -> {args.out}")


if __name__ == "__main__":
    main()
