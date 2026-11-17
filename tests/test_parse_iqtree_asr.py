#!/usr/bin/env python3
"""Ancestral substitutions have to survive IQ-TREE's Node header and /UFBoot labels."""

from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import parse_iqtree_asr as asr  # noqa: E402


STATE = """\
# Ancestral state reconstruction
Node\tSite\tState\tp_A\tp_M
Node2\t1\tA\t0.99000\t0.01000
Node2\t2\tA\t0.99000\t0.01000
Node1\t1\tM\t0.01000\t0.99000
Node1\t2\tA\t0.95000\t0.05000
"""

TREE = "(Ath:0.1,(Sly:0.2,Nbe:0.3)Node1/88.5:0.4)Node2/100:0.05;\n"

FASTA = """\
>Ath
AA
>Sly
MA
>Nbe
MM
"""

SHIFTS = "branch_child_tips\tn_tips\nNbe\t1\n"


class ParseIqtreeAsrTest(unittest.TestCase):
    def test_node_rows_and_bootstrap_labels_yield_substitutions(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        (root / "og.state").write_text(STATE)
        (root / "og.treefile").write_text(TREE)
        (root / "og.faa").write_text(FASTA)
        (root / "shifts.tsv").write_text(SHIFTS)
        out = root / "og.asr_substitutions.tsv"
        sys.argv = [
            "parse_iqtree_asr.py",
            "--state",
            str(root / "og.state"),
            "--tree",
            str(root / "og.treefile"),
            "--alignment",
            str(root / "og.faa"),
            "--orthogroup",
            "OG1",
            "--shift-branches",
            str(root / "shifts.tsv"),
            "--out-tsv",
            str(out),
            "--min-prob",
            "0.9",
        ]
        asr.main()
        with out.open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        found = {(row["parent_node"], row["child_node"], row["substitution"], row["on_phenotype_shift_branch"]) for row in rows}
        self.assertIn(("Node2", "Node1", "A1M", "no"), found)
        self.assertIn(("Node1", "Nbe", "A2M", "yes"), found)
        self.assertEqual(asr.ancestral_name("Node1/88.5"), "Node1")


if __name__ == "__main__":
    unittest.main()
