#!/usr/bin/env python3
"""A failed graft that differs, and a successful graft that does not, marks the site."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import write_candidate_page as page  # noqa: E402


PAIRS = [
    {"scion": "Ath", "rootstock": "Sly", "success": "no"},
    {"scion": "Ath", "rootstock": "Nbe", "success": "yes"},
]


class PairControlTest(unittest.TestCase):
    def test_failed_difference_cleared_by_a_shared_success(self) -> None:
        residues = {"Ath": "D", "Sly": "V", "Nbe": "D"}
        verdict = page.classify_site(residues, PAIRS)
        self.assertEqual(verdict["pair_control"], "yes")
        self.assertEqual(verdict["failed_pairs_differ"], "Ath>Sly")
        self.assertEqual(verdict["successful_pairs_same"], "Ath>Nbe")

    def test_a_successful_pair_that_also_differs_rejects_the_site(self) -> None:
        residues = {"Ath": "D", "Sly": "V", "Nbe": "E"}
        self.assertEqual(page.classify_site(residues, PAIRS)["pair_control"], "no")

    def test_no_overlapping_success_is_untested(self) -> None:
        pairs = [{"scion": "Ath", "rootstock": "Sly", "success": "no"}]
        self.assertEqual(page.classify_site({"Ath": "D", "Sly": "V"}, pairs)["pair_control"], "untested")

    def test_page_filter_uses_the_pair_control(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            align = root / "align"
            align.mkdir()
            (align / "OG1.fa").write_text(
                ">Ath|Arabidopsis_thaliana|NP_1\nACD\n"
                ">Sly|Solanum_lycopersicum|XP_1\nACV\n"
                ">Nbe|Nicotiana_benthamiana|XP_2\nACD\n"
            )
            families = root / "families.tsv"
            families.write_text(
                "Orthogroup\tgenes_of_interest\treference_id\tsignalp\tdeeptmhmm\tinterpro_domains\n"
                "OG1\tGDSL\tAth|Arabidopsis_thaliana|NP_1\tSP\tGLOB\tGDSL lipase\n"
            )
            subs = root / "substitutions.tsv"
            subs.write_text(
                "Orthogroup\tmsa_column\tsubstitution\treference_id\tortholog_id\tlow_confidence\n"
                "OG1\t3\tD3V\tAth|Arabidopsis_thaliana|NP_1\tSly|Solanum_lycopersicum|XP_1\tno\n"
            )
            summary = root / "summary.tsv"
            summary.write_text("Orthogroup\ttm_score_ref\tca_rmsd\nOG1\t0.720\t2.100\n")
            divergence = root / "div.tsv"
            divergence.write_text("Orthogroup\tcandidate_beyond_relatedness\nOG1\tyes\n")
            matrix = root / "grafts.csv"
            matrix.write_text(
                "Rootstock,Scion,success\n"
                "Solanum lycopersicum,Arabidopsis thaliana,FALSE\n"
                "Nicotiana benthamiana,Arabidopsis thaliana,TRUE\n"
            )
            out = root / "curated"
            page.build(
                page.parse_args(
                    [
                        "--substitutions",
                        str(subs),
                        "--summary",
                        str(summary),
                        "--alignments",
                        str(align),
                        "--families",
                        str(families),
                        "--divergence",
                        str(divergence),
                        "--graft-matrix",
                        str(matrix),
                        "--species-yaml",
                        str(Path(__file__).resolve().parents[1] / "conf" / "species.yaml"),
                        "--out-dir",
                        str(out),
                    ]
                )
            )
            table = (out / "pair_site_differences.tsv").read_text()
            html = (out / "candidates.html").read_text()
        self.assertIn("pair_control", table)
        self.assertIn("\tyes\n", table)
        self.assertIn('id="f-pair"', html)
        self.assertIn("Ath>Sly", html)
        self.assertIn('"pair_control": "yes"', html)
        self.assertIn('"junction": true', html)
        self.assertIn('input.id = "f-" + col.key + "-" + side', html)
        self.assertIn('placeholder = side === "min" ? "at least" : "at most"', html)

    def test_ranking_supplies_beyond_relatedness_when_the_divergence_table_is_absent(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            subs = root / "substitutions.tsv"
            subs.write_text(
                "Orthogroup\tmsa_column\tsubstitution\treference_id\tortholog_id\tlow_confidence\n"
            )
            summary = root / "summary.tsv"
            summary.write_text("Orthogroup\ttm_score_ref\tca_rmsd\nOG1\t\t3.2\n")
            ranking = root / "ranking.tsv"
            ranking.write_text(
                "Orthogroup\tdivergence_candidate\tn_asr_subs_on_shift_branches\n"
                "OG1\tyes\t2\n"
            )
            out = root / "curated"
            page.build(
                page.parse_args(
                    [
                        "--substitutions",
                        str(subs),
                        "--summary",
                        str(summary),
                        "--ranking",
                        str(ranking),
                        "--out-dir",
                        str(out),
                    ]
                )
            )
            html = (out / "candidates.html").read_text()
        self.assertIn('"beyond": "yes"', html)
        self.assertIn('"expression": []', html)

    def test_expression_summary_is_listed_on_the_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            subs = root / "substitutions.tsv"
            subs.write_text(
                "Orthogroup\tmsa_column\tsubstitution\treference_id\tortholog_id\tlow_confidence\n"
                "OG1\t3\tD3V\tAth|Arabidopsis_thaliana|NP_1\tSly|Solanum_lycopersicum|XP_1\tno\n"
            )
            families = root / "families.tsv"
            families.write_text(
                "Orthogroup\tgenes_of_interest\treference_id\n"
                "OG1\tGDSL\tAth|Arabidopsis_thaliana|NP_1\n"
            )
            sites = root / "pair_site_differences.tsv"
            sites.write_text(
                "Orthogroup\tmsa_column\tsubstitution\treference_id\tortholog_id\tlow_confidence\t"
                "residues\tfailed_pairs_differ\tsuccessful_pairs_differ\tsuccessful_pairs_same\tpair_control\n"
                "OG1\t3\tD3V\tAth|NP_1\tSly|XP_1\tno\tAth=D;Sly=V\tAth>Sly\t\tAth>Nbe\tyes\n"
            )
            expression = root / "expression_summary.tsv"
            expression.write_text(
                "Orthogroup\tgene\tspecies_id\tlocus_id\tprotein_id\tn_ready_studies\t"
                "de_contrast\tde_log2_fold_change\tde_padj\tde_method\tnetwork_module\tnetwork_degree\tpromoter_motifs\n"
                "OG1\tOTHER\tAth\tAT1G02020\tNP_2\t2\twound_vs_intact\t9\t0.4\twelch\tM2\t1\tG-box:1\n"
                "OG1\tWOX4\tAth\tAT1G01010\tNP_1\t2\tgraft_vs_intact\t2.5\t0.01\twelch\tM1\t4\tAuxRE:2;W-box:1\n"
                "OG9\tGONE\tAth\tAT9G00010\tNP_9\t1\tgraft_vs_intact\t1\t0.2\twelch\tM9\t1\t\n"
            )
            out = root / "curated"
            page.build(
                page.parse_args(
                    [
                        "--substitutions",
                        str(subs),
                        "--families",
                        str(families),
                        "--sites",
                        str(sites),
                        "--expression",
                        str(expression),
                        "--out-dir",
                        str(out),
                    ]
                )
            )
            html = (out / "candidates.html").read_text()
            written = (out / "pair_site_differences.tsv").read_text()
        self.assertIn("Ath>Sly", written)
        self.assertIn("\tyes\n", written)
        payload = json.loads(html.split('id="candidate-rows">', 1)[1].split("</script>", 1)[0])
        self.assertEqual([row["og"] for row in payload], ["OG1"])
        family = payload[0]
        self.assertEqual(family["de_contrast"], "graft_vs_intact")
        self.assertEqual(family["de_lfc"], 2.5)
        self.assertEqual(family["de_padj"], 0.01)
        self.assertEqual(family["network_module"], "M1; M2")
        self.assertEqual(family["promoter_motifs"], "AuxRE:2; W-box:1; G-box:1")
        self.assertEqual([gene["gene"] for gene in family["expression"]], ["WOX4", "OTHER"])
        self.assertEqual(family["expression"][0]["locus"], "AT1G01010")
        self.assertIn("expressionText", html)
        self.assertIn('id="f-expression"', html)


class ReportNavTest(unittest.TestCase):
    def test_existing_index_gains_comparison_and_candidate_links(self) -> None:
        import write_summary_pages as pages

        old = """<nav class="nav" aria-label="Summary pages">
      <a href="index.html" aria-current="page">Families</a>
      <a href="structures.html">Structures</a>
    </nav>"""
        updated = pages.ensure_report_nav(old)
        self.assertIn('href="structure_comparisons.html"', updated)
        self.assertIn(">Comparisons</a>", updated)
        self.assertIn('href="candidates.html"', updated)
        self.assertIn(">Candidates</a>", updated)
        self.assertIn('href="network.html"', updated)
        self.assertIn(">Spearman</a>", updated)
        self.assertIn('href="expression_qc.html"', updated)
        self.assertIn(">Read QC</a>", updated)
        self.assertIn('href="wgcna.html"', updated)
        self.assertIn(">WGCNA</a>", updated)
        self.assertIn('href="index.html" aria-current="page"', updated)
        self.assertEqual(pages.ensure_report_nav(updated), updated)


if __name__ == "__main__":
    unittest.main()
