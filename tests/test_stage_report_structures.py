#!/usr/bin/env python3
"""The curated report folder receives real PDB copies, not symlinks."""

from __future__ import annotations

import sys
import tempfile
import types
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
try:
    import Bio  # noqa: F401
except ModuleNotFoundError:
    for _name in ("Bio", "Bio.AlignIO", "Bio.PDB", "Bio.PDB.Polypeptide"):
        sys.modules[_name] = types.ModuleType(_name)
    sys.modules["Bio.PDB"].PDBIO = object
    sys.modules["Bio.PDB"].PDBParser = object
    sys.modules["Bio.PDB"].MMCIFParser = object
    sys.modules["Bio.PDB"].Superimposer = object
    sys.modules["Bio.PDB.Polypeptide"].is_aa = lambda *_a, **_k: False
import compare_structures as cs  # noqa: E402


class PairsFromManifestTest(unittest.TestCase):
    def test_header_only_pairs_use_the_staged_models(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "manifest.tsv"
            manifest.write_text(
                "Orthogroup\tsequence_id\trole\treference_id\n"
                "OG1\tAth|NP_1\tgoi_or_reference\tAth|NP_1\n"
                "OG1\tSly|XP_1\tortholog\tAth|NP_1\n"
                "OG2\tNbe|XP_2\tgoi_or_reference\tNbe|XP_2\n"
            )
            pairs = cs.pairs_from_manifest(manifest)
        self.assertEqual(
            pairs,
            [{"Orthogroup": "OG1", "reference_id": "Ath|NP_1", "ortholog_id": "Sly|XP_1"}],
        )


class StageReportStructuresTest(unittest.TestCase):
    def test_copies_fitted_ortholog_and_reference(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            super_dir = root / "superimposed"
            super_dir.mkdir()
            (super_dir / "OG1__orth__on__NP_1.pdb").write_text("ORTH")
            ref = root / "models" / "rank_001.pdb"
            ref.parent.mkdir()
            ref.write_text("REF")
            subs = root / "substitutions.tsv"
            subs.write_text("Orthogroup\n")
            dest = root / "curated_structures"
            cs.stage_report_structures(
                dest,
                super_dir,
                [
                    {
                        "status": "ok",
                        "Orthogroup": "OG1",
                        "reference_id": "NP_1",
                        "reference_structure": str(ref),
                    }
                ],
                subs,
            )
            self.assertEqual((dest / "OG1__orth__on__NP_1.pdb").read_text(), "ORTH")
            self.assertEqual((dest / "OG1__NP_1.pdb").read_text(), "REF")
            self.assertFalse((dest / "OG1__NP_1.pdb").is_symlink())
            self.assertTrue((dest / "substitutions.tsv").is_file())
            self.assertIn("folder of models", (dest / "README.txt").read_text())


class TmScoreTest(unittest.TestCase):
    def test_identical_coordinates_score_one_when_every_residue_is_paired(self) -> None:
        score = cs.tm_score([0.0] * 80, 80)
        self.assertAlmostEqual(score, 1.0, places=6)

    def test_unpaired_residues_lower_the_score(self) -> None:
        score = cs.tm_score([0.0] * 40, 80)
        self.assertAlmostEqual(score, 0.5, places=6)


class ComparisonPageTest(unittest.TestCase):
    def test_curated_folder_gets_a_sortable_table(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "structure_comparison_summary.tsv"
            summary.write_text("Orthogroup\n")
            curated = root / "11_curated"
            cs.publish_curated_comparison(
                curated,
                [
                    {
                        "Orthogroup": "OG1",
                        "reference_id": "Ath_clean_Ath|Arabidopsis_thaliana|NP_1",
                        "ortholog_id": "Sly_clean_Sly|Solanum_lycopersicum|XP_1",
                        "msa_pct_identity": "91.00",
                        "n_substitutions": "12",
                        "n_low_confidence_subs": "9",
                        "ca_rmsd": "1.200",
                        "n_ca_atoms_superposed": "180",
                        "tm_score_ref": "0.910",
                        "status": "ok",
                    },
                    {
                        "Orthogroup": "OG2",
                        "reference_id": "Ath|NP_2",
                        "ortholog_id": "Nbe|XP_2",
                        "msa_pct_identity": "40.00",
                        "n_substitutions": "30",
                        "n_low_confidence_subs": "2",
                        "ca_rmsd": "6.500",
                        "n_ca_atoms_superposed": "160",
                        "tm_score_ref": "0.310",
                        "status": "ok",
                    },
                ],
                summary,
            )
            page = (curated / "structure_comparisons.html").read_text()
            self.assertTrue((curated / "structure_comparison_summary.tsv").is_file())
            self.assertIn("TM-score", page)
            self.assertIn("CA RMSD", page)
            self.assertIn("Ath NP_1", page)
            self.assertIn("0.31", page)
            self.assertIn('"confident": 3', page)
            self.assertIn('input.id = "f-" + col.key + "-" + side', page)
            self.assertIn('placeholder = side === "min" ? "at least" : "at most"', page)
            self.assertIn("function selected", page)
            self.assertIn("structure_comparisons.html", page)


if __name__ == "__main__":
    unittest.main()
