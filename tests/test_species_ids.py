#!/usr/bin/env python3
"""OrthoFinder's Ath_clean_Ath prefix is stored as the catalog id Ath."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import normalize_orthofinder_ids as norm  # noqa: E402
import species_ids  # noqa: E402


class SpeciesIdTest(unittest.TestCase):
    def test_file_prefix_collapses_to_the_catalog_id(self) -> None:
        self.assertEqual(species_ids.canonical_species("Ath"), "Ath")
        self.assertEqual(species_ids.canonical_species("Ath_clean"), "Ath")
        self.assertEqual(species_ids.canonical_species("Ath.clean"), "Ath")
        self.assertEqual(species_ids.canonical_species("Ath_clean_Ath"), "Ath")
        self.assertEqual(species_ids.canonical_species("1_Sly_clean_Sly"), "Sly")
        self.assertEqual(
            species_ids.canonical_sequence_id("Ath_clean_Ath|Arabidopsis_thaliana|NP_199202.1"),
            "Ath|Arabidopsis_thaliana|NP_199202.1",
        )
        self.assertEqual(
            species_ids.canonical_sequence_id("Ath|Arabidopsis_thaliana|NP_199202.1"),
            "Ath|Arabidopsis_thaliana|NP_199202.1",
        )

    def test_results_directory_is_rewritten_in_place(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            aln = root / "MultipleSequenceAlignments"
            aln.mkdir()
            (aln / "OG1.fa").write_text(
                ">Ath_clean_Ath|Arabidopsis_thaliana|NP_1\nMKT\n"
                ">Sly_clean_Sly|Solanum_lycopersicum|Solyc01g000010.1\nMKT\n"
            )
            tree = root / "Species_Tree"
            tree.mkdir()
            (tree / "SpeciesTree_rooted.txt").write_text("(Ath_clean:0.1,Sly.clean:0.2);\n")
            groups = root / "Orthogroups"
            groups.mkdir()
            (groups / "Orthogroups.tsv").write_text(
                "Orthogroup\tAth_clean\tSly_clean\n"
                "OG1\tAth_clean_Ath|Arabidopsis_thaliana|NP_1\tSly_clean_Sly|Solanum_lycopersicum|Solyc01g000010.1\n"
            )
            sys.argv = ["normalize_orthofinder_ids.py", "--results", str(root)]
            norm.main()
            text = (aln / "OG1.fa").read_text()
            self.assertIn(">Ath|Arabidopsis_thaliana|NP_1", text)
            self.assertIn(">Sly|Solanum_lycopersicum|Solyc01g000010.1", text)
            self.assertNotIn("Ath_clean", text)
            self.assertIn("(Ath:0.1,Sly:0.2);", (tree / "SpeciesTree_rooted.txt").read_text())
            table = (groups / "Orthogroups.tsv").read_text()
            self.assertIn("Orthogroup\tAth\tSly\n", table)
            self.assertTrue((root / ".species_ids_short").is_file())


if __name__ == "__main__":
    unittest.main()
