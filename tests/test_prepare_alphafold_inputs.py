#!/usr/bin/env python3
"""The handoff keeps the characterized protein and one ortholog per other species."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import prepare_alphafold_inputs as prep  # noqa: E402


class ChooseFoldSetTest(unittest.TestCase):
    def test_closest_ortholog_per_other_species(self) -> None:
        ref = "Ath_clean_Ath|Arabidopsis_thaliana|NP_199202.1"
        matched = [ref] + [f"Ath_clean_Ath|Arabidopsis_thaliana|NP_{i}.1" for i in range(2, 9)]
        best = {
            "Ath": (99.0, "Ath_clean_Ath|Arabidopsis_thaliana|NP_171914.1"),
            "Nbe_clean_Nbe": (70.0, "Nbe_clean_Nbe|Niben101Scf03263g04009.1"),
            "Sly_clean_Sly": (80.0, "Sly_clean_Sly|Solyc06g008050.4.1"),
            "Cpe_clean_Cpe": (60.0, "Cpe_clean_Cpe|Cpe_001"),
        }
        chosen = prep.choose_reference_and_orthologs(ref, matched, best, max_models=6)
        self.assertEqual(
            [seq for seq, _role, _note in chosen],
            [
                ref,
                "Sly_clean_Sly|Solyc06g008050.4.1",
                "Nbe_clean_Nbe|Niben101Scf03263g04009.1",
                "Cpe_clean_Cpe|Cpe_001",
            ],
        )
        self.assertEqual(chosen[0][1], "goi_or_reference")
        self.assertTrue(all(role == "ortholog" for _seq, role, _note in chosen[1:]))

    def test_accession_header_is_staged_and_missing_ids_are_not_counted(self) -> None:
        long_id = "Ath_clean_Ath|Arabidopsis_thaliana|NP_1.1"
        missing = "Ath_clean_Ath|Arabidopsis_thaliana|NP_2.1"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "selected.tsv").write_text(
                "Orthogroup\tmatched_members\tmembers\n"
                f"OG0000001\t{long_id}\t{long_id}\n"
                f"OG0000002\t{missing}\t{missing}\n"
            )
            (root / "proteins.faa").write_text(">NP_1.1\nMKT\n")
            (root / "summary.tsv").write_text(
                "Orthogroup\treference_id\tmean_pct_id_to_ref\n"
                f"OG0000001\t{long_id}\t80\n"
                f"OG0000002\t{missing}\t70\n"
            )
            (root / "pairwise.tsv").write_text(
                "Orthogroup\ttarget_species_id\tpct_identity\ttarget_id\n"
            )
            out = root / "handoff"
            sys.argv = [
                "prepare_alphafold_inputs.py",
                "--selected-ogs",
                str(root / "selected.tsv"),
                "--identity-summary",
                str(root / "summary.tsv"),
                "--identity-pairwise",
                str(root / "pairwise.tsv"),
                "--proteins-fasta",
                str(root / "proteins.faa"),
                "--outdir",
                str(out),
                "--max-models-per-og",
                "6",
            ]
            prep.main()
            names = sorted(path.name for path in (out / "sequences").glob("*.fasta"))
            self.assertEqual(names, [f"OG0000001__{prep.safe_name(long_id)}.fasta"])
            readme = (out / "README.txt").read_text()
            self.assertIn("n_ogs in selection    = 2", readme)
            self.assertIn("n_ogs with a sequence = 1", readme)


if __name__ == "__main__":
    unittest.main()
