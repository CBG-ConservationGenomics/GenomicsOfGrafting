#!/usr/bin/env python3
"""Identity heatmap order follows the OrthoFinder species tree."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import curate_results as report  # noqa: E402


def matrix() -> dict:
    return {
        "labels": ["Nbe:a", "Sly:para", "Ath:a", "Sly:ref", "Osa:a", "Cpe:b", "Cpe:a"],
        "full": [
            "Nbe|Nicotiana_benthamiana|a",
            "Sly|Solanum_lycopersicum|para",
            "Ath|Arabidopsis_thaliana|a",
            "Sly|Solanum_lycopersicum|ref",
            "Osa|Oryza_sativa|a",
            "Cpe|Cucurbita_pepo|b",
            "Cpe|Cucurbita_pepo|a",
        ],
        "species": ["Nbe", "Sly", "Ath", "Sly", "Osa", "Cpe", "Cpe"],
        "reference": [False, False, False, True, False, False, False],
        "values": [
            [None, 1, 2, 3, 4, 5, 6],
            [1, None, 7, 8, 9, 10, 11],
            [2, 7, None, 12, 13, 14, 15],
            [3, 8, 12, None, 16, 17, 18],
            [4, 9, 13, 16, None, 19, 20],
            [5, 10, 14, 17, 19, None, 21],
            [6, 11, 15, 18, 20, 21, None],
        ],
    }


class SpeciesTreeHeatmapTest(unittest.TestCase):
    def test_tip_names_match_species_ids(self) -> None:
        known = {"Ath", "Sly", "Nbe", "Cpe"}
        self.assertEqual(report.match_tip("Sly.clean", known), "Sly")
        self.assertEqual(report.match_tip("Sly.clean.faa", known), "Sly")
        self.assertEqual(report.match_tip("Ath_clean", known), "Ath")
        self.assertEqual(report.match_tip("'Nbe.clean'", known), "Nbe")
        self.assertEqual(report.match_tip("Cpe", known), "Cpe")
        self.assertEqual(report.match_tip("1.Sly.clean.faa", known), "Sly")
        self.assertIsNone(report.match_tip("ghost.clean", known))

    def test_tree_order_and_reorder(self) -> None:
        known = {"Ath", "Sly", "Nbe", "Cpe", "Osa"}
        newick = "((Sly.clean:0.03,Nbe.clean:0.04)1.00:0.22,(Ath.clean:0.04,Cpe.clean:0.05)0.95:0.25);"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "SpeciesTree_rooted.txt"
            path.write_text(newick + "\n")
            tree = report.load_species_tree(str(path), known)
        self.assertIsNotNone(tree)
        assert tree is not None
        # Smaller clades are not smaller here; ladderize keeps the original
        # child order when both clades have the same number of tips, and that
        # original order lists the Solanum clade first.
        self.assertEqual(tree["order"], ["Sly", "Nbe", "Ath", "Cpe"])

        def tip_length(node: dict, name: str) -> float | None:
            if not node["children"] and node["name"] == name:
                return node["length"]
            for child in node["children"]:
                found = tip_length(child, name)
                if found is not None:
                    return found
            return None

        self.assertAlmostEqual(tip_length(tree["root"], "Ath"), 0.04)
        ordered = report.reorder_matrix(matrix(), tree["order"])
        self.assertEqual(ordered["species"], ["Sly", "Sly", "Nbe", "Ath", "Cpe", "Cpe", "Osa"])
        self.assertEqual(ordered["reference"], [True, False, False, False, False, False, False])
        self.assertEqual(ordered["labels"][0], "Sly:ref")
        self.assertEqual(ordered["labels"][4], "Cpe:a")
        self.assertEqual(ordered["labels"][5], "Cpe:b")
        # Ath (index 3) vs the Sly reference (index 0) stays 12.
        self.assertEqual(ordered["values"][3][0], 12)
        self.assertIsNone(ordered["values"][1][1])

    def test_bracket_support_does_not_drop_the_tree(self) -> None:
        known = {"Ath", "Sly", "Nbe"}
        newick = "((Sly.clean:0.05[98],Nbe.clean:0.06[95]):0.2[100],Ath.clean:0.3);"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "SpeciesTree_rooted.txt"
            path.write_text(newick + "\n")
            tree = report.load_species_tree(str(path), known)
        self.assertIsNotNone(tree)
        assert tree is not None
        self.assertEqual(tree["order"], ["Ath", "Sly", "Nbe"])

    def test_filename_species_ids_match_short_ids(self) -> None:
        known = {"Ath", "Sly", "Nbe"}
        matrix = {
            "labels": ["a", "b"],
            "full": ["Sly.clean_NP_1", "Ath.clean_NP_2"],
            "species": ["Sly.clean", "Ath.clean"],
            "reference": [True, False],
            "values": [[None, 1], [1, None]],
        }
        report.normalize_matrix_species(matrix, known)
        self.assertEqual(matrix["species"], ["Sly", "Ath"])

    def test_unmatched_tip_is_dropped(self) -> None:
        known = {"Ath", "Sly"}
        newick = "((Sly.clean:0.05,ghost.clean:0.06):0.2,Ath.clean:0.3);"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "SpeciesTree_rooted.txt"
            path.write_text(newick + "\n")
            tree = report.load_species_tree(str(path), known)
        self.assertIsNotNone(tree)
        assert tree is not None
        self.assertEqual(tree["order"], ["Ath", "Sly"])
        names = []

        def walk(node: dict) -> None:
            if node["children"]:
                for child in node["children"]:
                    walk(child)
            elif node["name"]:
                names.append(node["name"])

        walk(tree["root"])
        self.assertEqual(names, ["Ath", "Sly"])

    def test_report_embeds_tree_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            families = root / "families.tsv"
            wide = root / "wide.tsv"
            labels = root / "labels.tsv"
            pairs = root / "pairs.tsv"
            tree = root / "SpeciesTree_rooted.txt"
            families.write_text(
                "Orthogroup\tgenes_of_interest\tquery_species_ids\tn_members\t"
                "n_species_with_members\tmean_pct_id_to_ref\tmin_pct_id_to_ref\tmax_pct_id_to_ref\n"
                "OG0001\tWOX4\tSly\t4\t3\t70\t50\t100\n"
            )
            wide.write_text(
                "Orthogroup\tbest_pct_id_Ath\tbest_pct_id_Sly\tbest_pct_id_Nbe\n"
                "OG0001\t80\t100\t90\n"
            )
            labels.write_text(
                "Orthogroup\tlabel\tsequence_id\tspecies_id\tis_reference\n"
                "OG0001\tNbe:a\tNbe|Nicotiana_benthamiana|a\tNbe\t\n"
                "OG0001\tSly:ref\tSly|Solanum_lycopersicum|ref\tSly\tyes\n"
                "OG0001\tAth:a\tAth|Arabidopsis_thaliana|a\tAth\t\n"
            )
            pairs.write_text(
                "Orthogroup\tseq_a\tseq_b\tlabel_a\tlabel_b\tspecies_a\tspecies_b\tpct_identity\treference_id\n"
                "OG0001\tNbe|Nicotiana_benthamiana|a\tSly|Solanum_lycopersicum|ref\tNbe:a\tSly:ref\tNbe\tSly\t70\tSly|Solanum_lycopersicum|ref\n"
                "OG0001\tNbe|Nicotiana_benthamiana|a\tAth|Arabidopsis_thaliana|a\tNbe:a\tAth:a\tNbe\tAth\t60\tSly|Solanum_lycopersicum|ref\n"
                "OG0001\tSly|Solanum_lycopersicum|ref\tAth|Arabidopsis_thaliana|a\tSly:ref\tAth:a\tSly\tAth\t55\tSly|Solanum_lycopersicum|ref\n"
            )
            tree.write_text("((Ath.clean:0.1,Sly.clean:0.2):0.3,Nbe.clean:0.4);\n")
            out = root / "report"
            sys.argv = [
                "curate_results.py",
                "--families",
                str(families),
                "--wide-identity",
                str(wide),
                "--identity-matrix-pairs",
                str(pairs),
                "--identity-matrix-labels",
                str(labels),
                "--species-tree",
                str(tree),
                "--outdir",
                str(out),
            ]
            report.main()
            html = (out / "index.html").read_text()
            payload = html.split('<script id="payload" type="application/json">', 1)[1]
            payload = payload.split("</script>", 1)[0]
            data = json.loads(payload)
        # Nbe is a single-tip clade, so ladderize places it before Ath+Sly.
        self.assertEqual(data["species_tree"]["order"], ["Nbe", "Ath", "Sly"])
        self.assertEqual([sp["id"] for sp in data["species"]], ["Nbe", "Ath", "Sly"])
        self.assertEqual(
            data["families"][0]["matrix"]["species"],
            ["Nbe", "Ath", "Sly"],
        )
        self.assertIn("OrthoFinder species tree", html)
        self.assertIn("species-phylogeny", html)
        self.assertIn('<tspan class="binomial">Nicotiana benthamiana</tspan> (Nbe)', html)
        self.assertIn("substitutions per site</text>", html)
        self.assertIn("col-tree", html)
        self.assertIn("alignTrees", html)

    def test_gene_tree_orders_the_identity_matrix(self) -> None:
        seqs = {
            "Nbe": "Nbe|Nicotiana_benthamiana|a",
            "Sly": "Sly|Solanum_lycopersicum|ref",
            "Ath": "Ath|Arabidopsis_thaliana|a",
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            families = root / "families.tsv"
            wide = root / "wide.tsv"
            labels = root / "labels.tsv"
            pairs = root / "pairs.tsv"
            species_tree = root / "SpeciesTree_rooted.txt"
            genes = root / "Gene_Trees"
            genes.mkdir()
            families.write_text(
                "Orthogroup\tgenes_of_interest\tquery_species_ids\tn_members\t"
                "n_species_with_members\tmean_pct_id_to_ref\tmin_pct_id_to_ref\tmax_pct_id_to_ref\n"
                "OG0001\tWOX4\tSly\t3\t3\t70\t50\t100\n"
            )
            wide.write_text(
                "Orthogroup\tbest_pct_id_Ath\tbest_pct_id_Sly\tbest_pct_id_Nbe\n"
                "OG0001\t80\t100\t90\n"
            )
            labels.write_text(
                "Orthogroup\tlabel\tsequence_id\tspecies_id\tis_reference\n"
                "OG0001\tNbe:a\tNbe|Nicotiana_benthamiana|a\tNbe\t\n"
                "OG0001\tSly:ref\tSly|Solanum_lycopersicum|ref\tSly\tyes\n"
                "OG0001\tAth:a\tAth|Arabidopsis_thaliana|a\tAth\t\n"
            )
            pairs.write_text(
                "Orthogroup\tseq_a\tseq_b\tlabel_a\tlabel_b\tspecies_a\tspecies_b\tpct_identity\treference_id\n"
                "OG0001\tNbe|Nicotiana_benthamiana|a\tSly|Solanum_lycopersicum|ref\tNbe:a\tSly:ref\tNbe\tSly\t70\tSly|Solanum_lycopersicum|ref\n"
                "OG0001\tNbe|Nicotiana_benthamiana|a\tAth|Arabidopsis_thaliana|a\tNbe:a\tAth:a\tNbe\tAth\t60\tSly|Solanum_lycopersicum|ref\n"
                "OG0001\tSly|Solanum_lycopersicum|ref\tAth|Arabidopsis_thaliana|a\tSly:ref\tAth:a\tSly\tAth\t55\tSly|Solanum_lycopersicum|ref\n"
            )
            species_tree.write_text("((Ath.clean:0.1,Sly.clean:0.2):0.3,Nbe.clean:0.4);\n")
            (genes / "OG0001_tree.txt").write_text(
                f"(({seqs['Ath']}:0.1,{seqs['Nbe']}:0.2):0.3,{seqs['Sly']}:0.4);\n"
            )
            (genes / "SequenceIDs.txt").write_text(
                "0_1: Sly|Solanum_lycopersicum|ref\n"
            )
            out = root / "report"
            sys.argv = [
                "curate_results.py",
                "--families",
                str(families),
                "--wide-identity",
                str(wide),
                "--identity-matrix-pairs",
                str(pairs),
                "--identity-matrix-labels",
                str(labels),
                "--species-tree",
                str(species_tree),
                "--gene-trees",
                str(genes),
                "--outdir",
                str(out),
            ]
            report.main()
            html = (out / "index.html").read_text()
            payload = html.split('<script id="payload" type="application/json">', 1)[1]
            payload = payload.split("</script>", 1)[0]
            data = json.loads(payload)
        family = data["families"][0]
        # Sly is the smaller clade, so the gene tree lists it before Ath+Nbe.
        self.assertEqual(family["gene_tree"]["order"], [seqs["Sly"], seqs["Ath"], seqs["Nbe"]])
        self.assertEqual(family["matrix"]["full"], [seqs["Sly"], seqs["Ath"], seqs["Nbe"]])
        self.assertIn("OrthoFinder gene tree", html)
        self.assertIn("data-seq", html)
        self.assertEqual(report.match_gene_tip("Sly_Solanum_lycopersicum_ref", list(seqs.values()), {}), seqs["Sly"])
        self.assertEqual(
            report.match_gene_tip("0_1", list(seqs.values()), {"0_1": seqs["Sly"]}),
            seqs["Sly"],
        )

    def test_resolved_orthofinder_tree_matches_prefixed_protein_ids(self) -> None:
        seqs = {
            "Ath": "Ath_clean_Ath|Arabidopsis_thaliana|NP_001318882.1",
            "Sly": "Sly_clean_Sly|Solanum_lycopersicum|Solyc05g051380.2.1",
            "Nbe": "Nbe_clean_Nbe|Nicotiana_benthamiana|Niben101Scf00173g09005.1",
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            families = root / "families.tsv"
            wide = root / "wide.tsv"
            labels = root / "labels.tsv"
            pairs = root / "pairs.tsv"
            genes = root / "Gene_Trees"
            resolved = root / "Resolved_Gene_Trees"
            genes.mkdir()
            resolved.mkdir()
            families.write_text(
                "Orthogroup\tgenes_of_interest\tquery_species_ids\tn_members\t"
                "n_species_with_members\tmean_pct_id_to_ref\tmin_pct_id_to_ref\tmax_pct_id_to_ref\n"
                "OG0001\tWOX13\tAth\t3\t3\t70\t50\t100\n"
            )
            wide.write_text("Orthogroup\tbest_pct_id_Ath\tbest_pct_id_Sly\tbest_pct_id_Nbe\nOG0001\t100\t70\t60\n")
            labels.write_text(
                "Orthogroup\tlabel\tsequence_id\tspecies_id\tis_reference\n"
                + "".join(
                    f"OG0001\t{sid}\t{seq_id}\t{sid}\t{'yes' if sid == 'Ath' else ''}\n"
                    for sid, seq_id in seqs.items()
                )
            )
            pairs.write_text(
                "Orthogroup\tseq_a\tseq_b\tlabel_a\tlabel_b\tspecies_a\tspecies_b\tpct_identity\treference_id\n"
                f"OG0001\t{seqs['Ath']}\t{seqs['Sly']}\tAth\tSly\tAth\tSly\t70\t{seqs['Ath']}\n"
                f"OG0001\t{seqs['Ath']}\t{seqs['Nbe']}\tAth\tNbe\tAth\tNbe\t60\t{seqs['Ath']}\n"
                f"OG0001\t{seqs['Sly']}\t{seqs['Nbe']}\tSly\tNbe\tSly\tNbe\t55\t{seqs['Ath']}\n"
            )
            # Gene_Trees uses a different order and internal ids. The resolved tree is the one drawn.
            (genes / "OG0001_tree.txt").write_text(
                f"({seqs['Sly'].replace('|', '_')}:0.2,{seqs['Nbe'].replace('|', '_')}:0.2,{seqs['Ath'].replace('|', '_')}:0.2);\n"
            )
            (resolved / "OG0001_tree.txt").write_text(
                "("
                f"{seqs['Nbe'].replace('|', '_')}:0.4,"
                f"({seqs['Ath'].replace('|', '_')}:0.1,{seqs['Sly'].replace('|', '_')}:0.2):0.3"
                ");\n"
            )
            (root / "SequenceIDs.txt").write_text(f"0_7: {seqs['Ath']}\n")
            out = root / "report"
            sys.argv = [
                "curate_results.py",
                "--families",
                str(families),
                "--wide-identity",
                str(wide),
                "--identity-matrix-pairs",
                str(pairs),
                "--identity-matrix-labels",
                str(labels),
                "--gene-trees",
                str(genes),
                "--resolved-gene-trees",
                str(resolved),
                "--sequence-ids",
                str(root / "SequenceIDs.txt"),
                "--outdir",
                str(out),
            ]
            report.main()
            html = (out / "index.html").read_text()
            payload = html.split('<script id="payload" type="application/json">', 1)[1]
            payload = payload.split("</script>", 1)[0]
            family = json.loads(payload)["families"][0]
            self.assertIn("beside the identity matrices", (out / "README.txt").read_text())
        # Resolved tree: Nbe is the smaller clade, then Ath before Sly. Gene_Trees is not used.
        self.assertEqual(family["gene_tree"]["order"], [seqs["Nbe"], seqs["Ath"], seqs["Sly"]])
        self.assertEqual(family["matrix"]["full"], [seqs["Nbe"], seqs["Ath"], seqs["Sly"]])
        self.assertIn("heat-tree", html)
        self.assertEqual(
            report.match_gene_tip("Ath_clean_0_7", list(seqs.values()), {"0_7": seqs["Ath"]}),
            seqs["Ath"],
        )


class FamilyColumnTest(unittest.TestCase):
    def test_name_interspecific_identity_and_feature_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            genes = Path(tmp) / "genes.txt"
            genes.write_text(
                "At5g11030\tArabidopsis thaliana ALF4\n"
                "At5g48150\tArabidopsis thaliana PAT1\n"
                "At2g04890\tArabidopsis thaliana WOX2\n"
            )
            symbols = report.load_symbols(str(genes))
        row = {
            "Orthogroup": "OG0001905",
            "genes_of_interest": "At5g11030",
            "query_species_ids": "Ath",
            "reference_gene": "At5g11030",
            "reference_species": "Arabidopsis thaliana",
            "interpro_domains": "IPR001356:Homeobox; IPR000000:WUS box",
            "signalp": "SP(Sec/SPI)",
            "deeptmhmm": "SSSSSMMMMMMMMSS",
        }
        species = [
            {"id": "Ath_clean_Ath"},
            {"id": "Cpe_clean_Cpe"},
            {"id": "Nbe_clean_Nbe"},
            {"id": "Sly_clean_Sly"},
        ]
        wide = [{
            "Orthogroup": "OG0001905",
            "best_pct_id_Ath_clean_Ath": "100",
            "best_pct_id_Cpe_clean_Cpe": "47",
            "best_pct_id_Nbe_clean_Nbe": "45",
            "best_pct_id_Sly_clean_Sly": "45",
        }]
        record = report.build_records([row], wide, [], [], species, symbols)[0]
        self.assertEqual(record["name"], "ALF4")
        self.assertEqual(record["best_interspecific"], 47)
        self.assertIsNone(record["identity"]["Ath_clean_Ath"])
        self.assertEqual(record["max_id"], 47)
        self.assertEqual(record["n_features"], 4)
        self.assertIn("2 domains", record["feature_note"])
        self.assertIn("signal peptide", record["feature_note"])
        self.assertIn("1 transmembrane helix", record["feature_note"])
        shared = dict(row, genes_of_interest="At5g48150;At2g04890", reference_gene="At2g04890")
        named = report.build_records([shared], wide, [], [], species, symbols)[0]
        self.assertEqual(named["name"], "WOX2")

    def test_heatmap_omits_paralogs_of_the_characterized_gene(self) -> None:
        matrix = {
            "labels": ["Ath ref", "Ath para", "Sly"],
            "full": ["Ath|NP_1", "Ath|NP_9", "Sly|XP_1"],
            "species": ["Ath_clean_Ath", "Ath_clean_Ath", "Sly_clean_Sly"],
            "reference": [True, False, False],
            "values": [
                [None, 80.0, 47.0],
                [80.0, None, 40.0],
                [47.0, 40.0, None],
            ],
        }
        kept = report.drop_same_species_paralogs(matrix)
        self.assertEqual(kept["full"], ["Ath|NP_1", "Sly|XP_1"])
        self.assertEqual(report.identities_to_reference(kept), [47.0])

    def test_signalp_comment_header_selects_the_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "signalp.tsv"
            path.write_text(
                "# SignalP-6.0\n"
                "# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tLIPO(Sec/SPII)\tTAT(Tat/SPI)\tCS Position\n"
                "Ath|Arabidopsis_thaliana|NP_1\tSP\t0.01\t0.98\t0.00\t0.00\tCS pos: 22-23. Pr: 0.9\n"
                "Ath|Arabidopsis_thaliana|NP_2\tOTHER\t0.99\t0.01\t0.00\t0.00\t\n"
                "Sly|Solanum_lycopersicum|Solyc01g000010.1\tLIPO\t0.01\t0.01\t0.97\t0.00\tCS pos: 18-19. Pr: 0.8\n"
            )
            index = report.family_table.index_signalp(report.family_table.read_signalp_rows(str(path)))
        self.assertEqual(index["Ath|Arabidopsis_thaliana|NP_1"], "SP")
        self.assertEqual(index["NP_2"], "OTHER")
        row = {
            "Orthogroup": "OG1",
            "genes_of_interest": "At1g01010",
            "reference_id": "Ath_clean_Ath|Arabidopsis_thaliana|NP_1",
            "member_ids": "Ath_clean_Ath|Arabidopsis_thaliana|NP_1",
            "signalp": "",
        }
        other = {
            "Orthogroup": "OG2",
            "genes_of_interest": "At1g01020",
            "reference_id": "Ath|Arabidopsis_thaliana|NP_2",
            "member_ids": "Ath|Arabidopsis_thaliana|NP_2",
            "signalp": "",
        }
        wide = [{"Orthogroup": "OG1", "best_pct_id_Ath": "100"}, {"Orthogroup": "OG2", "best_pct_id_Ath": "80"}]
        species = [{"id": "Ath"}]
        records = report.build_records([row, other], wide, [], [], species, {}, index)
        by_og = {item["orthogroup"]: item for item in records}
        self.assertTrue(by_og["OG1"]["has_signal"])
        self.assertEqual(by_og["OG1"]["signalp"], "SP")
        self.assertFalse(by_og["OG2"]["has_signal"])
        self.assertTrue(report.family_table.is_signal_prediction("TAT"))

    def test_transmembrane_checkbox_uses_a_helix_on_any_member(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "deeptmhmm.tsv"
            path.write_text(
                "id\tpredicted_topology\n"
                "Ath|Arabidopsis_thaliana|NP_1\tOOOOO\n"
                "Sly|Solanum_lycopersicum|Solyc01g000010.1\tOOOMMMMMMMIIIII\n"
                "Ath|Arabidopsis_thaliana|NP_2\tGLOB\n"
            )
            index = report.family_table.index_deeptmhmm(report.family_table.read_tsv(str(path)))
        self.assertTrue(report.family_table.has_transmembrane(index["Solyc01g000010.1"]))
        row = {
            "Orthogroup": "OG1",
            "genes_of_interest": "At1g01010",
            "reference_id": "Ath_clean_Ath|Arabidopsis_thaliana|NP_1",
            "member_ids": "Ath_clean_Ath|Arabidopsis_thaliana|NP_1,Sly_clean_Sly|Solanum_lycopersicum|Solyc01g000010.1",
            "deeptmhmm": "OOOOO",
        }
        plain = {
            "Orthogroup": "OG2",
            "genes_of_interest": "At1g01020",
            "reference_id": "Ath|Arabidopsis_thaliana|NP_2",
            "member_ids": "Ath|Arabidopsis_thaliana|NP_2",
            "deeptmhmm": "GLOB",
        }
        wide = [{"Orthogroup": "OG1", "best_pct_id_Ath": "100"}, {"Orthogroup": "OG2", "best_pct_id_Ath": "80"}]
        species = [{"id": "Ath"}]
        records = report.build_records([row, plain], wide, [], [], species, {}, None, index)
        by_og = {item["orthogroup"]: item for item in records}
        self.assertTrue(by_og["OG1"]["has_tm"])
        self.assertIn("MMMMMMM", by_og["OG1"]["deeptmhmm"])
        self.assertFalse(by_og["OG2"]["has_tm"])
        self.assertIn('id="transmembrane"', report.HTML)
        self.assertIn("state.transmembrane", report.HTML)


if __name__ == "__main__":
    unittest.main()
