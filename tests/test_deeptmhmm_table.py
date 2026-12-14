#!/usr/bin/env python3
"""DeepTMHMM 3line output becomes the topology table the report reads."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import deeptmhmm_table  # noqa: E402
import make_family_table  # noqa: E402
import write_summary_pages  # noqa: E402

try:
    import extract_sequence_features  # noqa: E402
except ImportError:  # Biopython is installed with the pipeline env
    extract_sequence_features = None

THREE_LINE = (
    ">Ath|Arabidopsis_thaliana|AT4G35100.1 | TM\n"
    "MAKDVLLLLLLLLLLLLLLLLLLLLKKQ\n"
    "IIIIIMMMMMMMMMMMMMMMMMMMMOOO\n"
    ">Sly|Solanum_lycopersicum|XP_004236000.1 | SP\n"
    "MSKLTAILLLLSLAFSATAAQKAP\n"
    "SSSSSSSSSSSSSSSSSOOOOOOO\n"
    ">Nbe|Nicotiana_benthamiana|Niben101Scf00001g00001.1 | GLOB\n"
    "MSTNPKPQRKTKRNTNRRPQDVKF\n"
    "OOOOOOOOOOOOOOOOOOOOOOOO\n"
)


class DeepTmhmmTableTest(unittest.TestCase):
    def test_each_protein_keeps_its_id_topology_and_class(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predicted_topologies.3line"
            path.write_text(THREE_LINE)
            rows = deeptmhmm_table.read_three_line(path)
        self.assertEqual(
            [(row["id"], row["prediction"]) for row in rows],
            [
                ("Ath|Arabidopsis_thaliana|AT4G35100.1", "TM"),
                ("Sly|Solanum_lycopersicum|XP_004236000.1", "SP"),
                ("Nbe|Nicotiana_benthamiana|Niben101Scf00001g00001.1", "GLOB"),
            ],
        )
        self.assertEqual(rows[0]["topology"], "IIIIIMMMMMMMMMMMMMMMMMMMMOOO")

    def test_the_report_readers_find_the_helix(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predicted_topologies.3line"
            path.write_text(THREE_LINE)
            table = Path(tmp) / "deeptmhmm.tsv"
            deeptmhmm_table.write_table(deeptmhmm_table.read_three_line(path), table)
            index = make_family_table.index_deeptmhmm(make_family_table.read_tsv(str(table)))
            features = extract_sequence_features.parse_deeptmhmm(str(table)) if extract_sequence_features else None
            domains = write_summary_pages.parse_deeptmhmm(table)
        tm_id = "Ath|Arabidopsis_thaliana|AT4G35100.1"
        self.assertEqual(make_family_table.transmembrane_helices(index[tm_id]), 1)
        if features is not None:
            helices = [f for f in features if f["feature_type"] == "transmembrane"]
            self.assertEqual([(f["protein_id"], f["start"], f["end"]) for f in helices], [(tm_id, 6, 25)])
        self.assertTrue(domains)

    def test_a_file_without_topologies_has_no_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predicted_topologies.3line"
            path.write_text("")
            self.assertEqual(deeptmhmm_table.read_three_line(path), [])

    def test_stop_codons_are_removed_before_prediction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "in.fa"
            fasta.write_text(">Ath|Arabidopsis_thaliana|AT1G01010.1 NAC001\nmeed*\n")
            out = Path(tmp) / "out.fa"
            ids = Path(tmp) / "ids.tsv"
            self.assertEqual(deeptmhmm_table.clean_fasta(fasta, out, ids), 1)
            self.assertEqual(out.read_text(), ">p1\nMEED\n")
            self.assertEqual(deeptmhmm_table.read_ids(ids), {"p1": "Ath|Arabidopsis_thaliana|AT1G01010.1"})

    def test_short_ids_are_mapped_back_to_pipeline_ids(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predicted_topologies.3line"
            path.write_text(">p1 | TM\nMAKDVLLLL\nIIIMMMMMO\n")
            rows = deeptmhmm_table.read_three_line(path, {"p1": "Ath|Arabidopsis_thaliana|AT4G35100.1"})
        self.assertEqual(rows[0]["id"], "Ath|Arabidopsis_thaliana|AT4G35100.1")
        self.assertEqual(rows[0]["prediction"], "TM")


if __name__ == "__main__":
    unittest.main()
