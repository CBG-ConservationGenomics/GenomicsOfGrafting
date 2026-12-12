#!/usr/bin/env python3
"""One protein per gene, including NCBI proteomes whose ids carry no gene."""

from __future__ import annotations

import csv
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

try:
    import Bio  # noqa: F401

    HAVE_BIO = True
except ImportError:
    HAVE_BIO = False
    stub = types.ModuleType("Bio")
    stub.SeqIO = types.ModuleType("Bio.SeqIO")
    sys.modules.setdefault("Bio", stub)
    sys.modules.setdefault("Bio.SeqIO", stub.SeqIO)

import qc_and_rename_proteome as qc  # noqa: E402

if not HAVE_BIO:
    sys.modules.pop("Bio", None)
    sys.modules.pop("Bio.SeqIO", None)

NCBI_GFF = """##gff-version 3
NC_003070.9\tRefSeq\tgene\t3631\t5899\t.\t+\t.\tID=gene-AT1G01010;Name=NAC001;locus_tag=AT1G01010
NC_003070.9\tRefSeq\tmRNA\t3631\t5899\t.\t+\t.\tID=rna-NM_099983.2;Parent=gene-AT1G01010
NC_003070.9\tRefSeq\tCDS\t3760\t3913\t.\t+\t0\tID=cds-NP_171609.1;Parent=rna-NM_099983.2;gene=NAC001;locus_tag=AT1G01010;protein_id=NP_171609.1
NC_003070.9\tRefSeq\tmRNA\t3631\t5899\t.\t+\t.\tID=rna-NM_001.1;Parent=gene-AT1G01010
NC_003070.9\tRefSeq\tCDS\t3760\t3913\t.\t+\t0\tID=cds-NP_999.1;Parent=rna-NM_001.1;gene=NAC001;locus_tag=AT1G01010;protein_id=NP_999.1
NW_1\tGnomon\tgene\t1\t900\t.\t+\t.\tID=gene-LOC101263421;Name=LOC101263421
NW_1\tGnomon\tmRNA\t1\t900\t.\t+\t.\tID=rna-XM_1.1;Parent=gene-LOC101263421
NW_1\tGnomon\tCDS\t1\t300\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;protein_id=XP_1.1
NW_1\tGnomon\tmRNA\t1\t900\t.\t+\t.\tID=rna-XM_2.1;Parent=gene-LOC101263421
NW_1\tGnomon\tCDS\t1\t300\t.\t+\t0\tID=cds-XP_2.1;Parent=rna-XM_2.1;protein_id=XP_2.1
"""


class GeneOfProteinTest(unittest.TestCase):
    def test_the_gff_names_the_gene_behind_each_ncbi_protein(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            gff = Path(tmp) / "Ath.gff3"
            gff.write_text(NCBI_GFF)
            mapping = qc.gene_of_protein_from_gff(str(gff))
        self.assertEqual(mapping["NP_171609.1"], "AT1G01010")
        self.assertEqual(mapping["NP_999.1"], "AT1G01010")
        self.assertEqual(mapping["NP_171609"], "AT1G01010")
        self.assertEqual(mapping["XP_1.1"], "LOC101263421")
        self.assertEqual(mapping["XP_2.1"], "LOC101263421")

    def test_no_gff_leaves_the_id_rules(self) -> None:
        self.assertEqual(qc.gene_of_protein_from_gff(None), {})
        self.assertEqual(qc.gene_key("Solyc04g078650.4.1"), "Solyc04g078650")

    def test_a_header_locus_names_the_gene(self) -> None:
        self.assertEqual(qc.gene_from_header("Pp3c1_10.1 pacid=1 locus=Pp3c1_10 ID=x"), "Pp3c1_10")
        self.assertEqual(qc.gene_from_header("XP_1.1 hypothetical [gene=LOC5]"), "LOC5")
        self.assertEqual(qc.gene_from_header("NP_171609.1 NAC domain protein [Arabidopsis thaliana]"), "")


@unittest.skipUnless(HAVE_BIO, "Biopython is not installed")
class OneProteinPerGeneTest(unittest.TestCase):
    def test_isoforms_of_one_ncbi_gene_collapse_to_the_longest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gff = root / "Ath.gff3"
            gff.write_text(NCBI_GFF)
            fasta = root / "Ath.faa"
            fasta.write_text(
                ">NP_171609.1 NAC domain protein [Arabidopsis thaliana]\nMAAAAAAAAA\n"
                ">NP_999.1 NAC domain protein isoform [Arabidopsis thaliana]\nMAAA\n"
                ">XP_1.1 uncharacterized [Arabidopsis thaliana]\nMCC\n"
                ">XP_2.1 uncharacterized [Arabidopsis thaliana]\nMCCCC\n"
            )
            out_fasta = root / "Ath.clean.faa"
            out_map = root / "Ath.id_map.tsv"
            argv = [
                "qc_and_rename_proteome.py",
                "--fasta", str(fasta),
                "--species-id", "Ath",
                "--genus", "Arabidopsis",
                "--species", "thaliana",
                "--out-fasta", str(out_fasta),
                "--out-map", str(out_map),
                "--gff", str(gff),
            ]
            with patch.object(sys, "argv", argv):
                qc.main()
            with out_map.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
        kept = {row["original_id"]: row for row in rows}
        self.assertEqual(set(kept), {"NP_171609.1", "XP_2.1"})
        self.assertEqual(kept["NP_171609.1"]["gene_key"], "AT1G01010")
        self.assertEqual(kept["XP_2.1"]["gene_key"], "LOC101263421")
        self.assertEqual({row["gene_source"] for row in rows}, {"gff"})


if __name__ == "__main__":
    unittest.main()
