#!/usr/bin/env python3
"""Catalog, study plan, and the three expression analyses."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import expression_common as common  # noqa: E402
import expression_de  # noqa: E402
import expression_heatmap  # noqa: E402
import expression_manifest  # noqa: E402
import expression_network  # noqa: E402
import expression_quant  # noqa: E402
import expression_plan  # noqa: E402
import expression_promoters  # noqa: E402
import expression_runs  # noqa: E402
import expression_summary  # noqa: E402
import expression_targets  # noqa: E402


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "data" / "graft_junction_rnaseq.tsv"


class CatalogTest(unittest.TestCase):
    def test_catalog_covers_the_junction_inventory(self) -> None:
        rows = common.read_tsv(CATALOG)
        by_id = {row["study_id"]: row for row in rows}
        self.assertEqual(len(by_id), len(rows))
        self.assertEqual(by_id["melnyk2018"]["use"], "rna-seq")
        self.assertIn("GSE107203", by_id["melnyk2018"]["accessions"])
        self.assertEqual(by_id["thomas2022"]["species_binomials"], "Solanum lycopersicum; Capsicum annuum")
        self.assertEqual(by_id["citrus2024"]["use"], "near")
        self.assertEqual(by_id["cookson2014"]["use"], "array")
        self.assertEqual(by_id["walnut2026"]["use"], "review")
        self.assertEqual(by_id["liu2025"]["use"], "no")
        self.assertEqual(by_id["watermelon_duplication"]["accessions"], "")
        for row in rows:
            self.assertIn(row["use"], common.USES)
            if row["use"] in {"rna-seq", "near", "array", "review"}:
                self.assertTrue(row["accessions"], row["study_id"])


class PlanTest(unittest.TestCase):
    def test_ready_studies_need_a_species_and_a_candidate(self) -> None:
        catalog = common.read_tsv(CATALOG)
        species = {"arabidopsis thaliana": "Ath", "solanum lycopersicum": "Sly"}
        targets = [
            {"species_id": "Ath", "locus_id": "AT1G01010", "gene": "GENE"},
            {"species_id": "Sly", "locus_id": "Solyc01g000010", "gene": "WOX4"},
        ]
        rows = expression_plan.plan_studies(catalog, species, targets, {"rna-seq"})
        by_id = {row["study_id"]: row for row in rows}
        self.assertEqual(by_id["melnyk2018"]["status"], "ready")
        self.assertEqual(by_id["melnyk2018"]["species_ids"], "Ath")
        self.assertEqual(by_id["xie2019"]["status"], "ready")
        self.assertEqual(by_id["spruce2024"]["status"], "no_genome")
        self.assertEqual(by_id["reeves2022"]["status"], "no_genome")
        self.assertEqual(by_id["liu2025"]["status"], "deferred")
        self.assertEqual(by_id["citrus2024"]["status"], "deferred")
        self.assertEqual(by_id["bantis2021"]["status"], "no_genome")


class TargetTest(unittest.TestCase):
    def test_crosswalk_locus_is_the_expression_id(self) -> None:
        crosswalk = [
            {
                "query_gene": "WOX4",
                "query_taxon": "Solanum lycopersicum",
                "species_id": "Sly",
                "match_method": "locus",
                "original_id": "Solyc04g078650.4.1",
                "gene_key": "Solyc04g078650",
                "new_id": "Sly|Solanum_lycopersicum|Solyc04g078650.4.1",
            },
            {
                "query_gene": "MISSING",
                "query_taxon": "",
                "species_id": "",
                "match_method": "unmatched",
                "original_id": "",
                "gene_key": "",
                "new_id": "",
            },
        ]
        families = [
            {
                "Orthogroup": "OG0000782",
                "genes_of_interest": "WOX4",
                "reference_member": "Sly|Solanum_lycopersicum|Solyc04g078650.4.1",
                "matched_members": "Sly|Solanum_lycopersicum|Solyc04g078650.4.1",
            }
        ]
        targets = expression_targets.build_targets(crosswalk, families)
        self.assertEqual(len(targets), 1)
        self.assertEqual(targets[0]["Orthogroup"], "OG0000782")
        self.assertEqual(targets[0]["locus_id"], "Solyc04g078650")
        self.assertEqual(targets[0]["species_id"], "Sly")


class DifferentialExpressionTest(unittest.TestCase):
    def test_grafted_samples_separate_from_intact(self) -> None:
        genes = ["AT1G01010", "AT1G01020"]
        samples = [f"s{i}" for i in range(6)]
        matrix = [
            [10, 10, 10, 80, 80, 80],
            [20, 22, 21, 19, 20, 21],
        ]
        sheet = [
            {"sample": "s0", "condition": "intact", "study_id": "melnyk2018", "species_id": "Ath", "reference": "yes"},
            {"sample": "s1", "condition": "intact", "study_id": "melnyk2018", "species_id": "Ath", "reference": "yes"},
            {"sample": "s2", "condition": "intact", "study_id": "melnyk2018", "species_id": "Ath", "reference": "yes"},
            {"sample": "s3", "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
            {"sample": "s4", "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
            {"sample": "s5", "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
        ]
        targets = [{"locus_id": "AT1G01010", "protein_id": "", "sequence_id": ""}]
        rows = expression_de.differential_expression(genes, samples, matrix, sheet, targets)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["contrast"], "grafted_vs_intact")
        self.assertGreater(float(rows[0]["log2_fold_change"]), 1)
        self.assertLess(float(rows[0]["padj"]), 0.05)

    def test_identical_groups_are_not_called(self) -> None:
        difference, pvalue = common.welch([1, 2, 3], [1, 2, 3])
        self.assertEqual(difference, 0)
        self.assertGreater(pvalue, 0.99)


class NetworkTest(unittest.TestCase):
    def test_correlated_neighbor_joins_the_target_module(self) -> None:
        genes = ["AT1G01010", "AT1G09999", "AT1G00001", "AT1G00002", "AT1G00003"]
        flat = [100, 100, 100, 100, 100, 100]
        samples = [f"s{i}" for i in range(6)]
        matrix = [
            [5, 10, 15, 40, 50, 60],
            [8, 16, 24, 64, 80, 96],
            flat,
            flat,
            flat,
        ]
        sheet = [{"sample": sample, "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath"} for sample in samples]
        targets = [{"locus_id": "AT1G01010", "protein_id": "", "sequence_id": ""}]
        edges, modules = expression_network.coexpression(genes, samples, matrix, sheet, targets, 0.7, 6)
        self.assertEqual(len(edges), 1)
        target = next(row for row in modules if row["is_target"] == "yes")
        self.assertEqual(target["module"], "M1")
        self.assertGreater(int(target["degree"]), 0)


class PromoterTest(unittest.TestCase):
    def test_auxre_upstream_of_the_gene_is_counted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genome = root / "genome.fa"
            genome.write_text(">chr1\n" + ("A" * 40) + "TGTCTC" + ("C" * 80) + "\n")
            gff = root / "genes.gff"
            gff.write_text("chr1\t.\tgene\t80\t120\t.\t+\t.\tID=gene-AT1G01010;locus_tag=AT1G01010\n")
            targets = [{"Orthogroup": "OG1", "gene": "GENE", "species_id": "Ath", "locus_id": "AT1G01010"}]
            rows = expression_promoters.scan_promoters(
                targets,
                expression_promoters.read_fasta(genome),
                expression_promoters.gff_genes(gff),
                1500,
            )
        motifs = {row["motif"]: int(row["count"]) for row in rows}
        self.assertGreaterEqual(motifs.get("AuxRE", 0), 1)


class RunResolutionTest(unittest.TestCase):
    def test_gse_and_bioproject_collapse_to_one_run(self) -> None:
        ena = "\n".join(
            [
                "run_accession\tsample_accession\texperiment_accession\tlibrary_strategy\tlibrary_layout\tlibrary_source\tscientific_name\tfastq_ftp",
                "SRR1\tSAMN1\tSRX1\tRNA-Seq\tPAIRED\tTRANSCRIPTOMIC\tArabidopsis thaliana\tftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_1.fastq.gz",
            ]
        )
        geo = "!Series_relation = BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA419306\n"

        def fetch(url: str) -> str:
            if "acc.cgi" in url:
                return geo
            return ena

        plan = [
            {
                "study_id": "melnyk2018",
                "status": "ready",
                "accessions": "GSE107203;PRJNA419306",
                "reason": "",
            }
        ]
        rows = expression_runs.resolve_studies(plan, fetch, set())
        fastq = [row for row in rows if row["status"] == "fastq"]
        self.assertEqual(len(fastq), 1)
        self.assertEqual(fastq[0]["run_accession"], "SRR1")
        self.assertTrue(fastq[0]["fastq_ftp"].startswith("https://"))

    def test_ngdc_and_small_rna_are_not_downloaded(self) -> None:
        ena = "\n".join(
            [
                "run_accession\tsample_accession\texperiment_accession\tlibrary_strategy\tlibrary_layout\tlibrary_source\tscientific_name\tfastq_ftp",
                "SRR9\tSAMN9\tSRX9\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\tJuglans regia\tftp.sra.ebi.ac.uk/vol1/fastq/SRR9/SRR9.fastq.gz",
            ]
        )

        def fetch(url: str) -> str:
            return ena

        plan = [
            {"study_id": "miao2021", "status": "ready", "accessions": "CRA003782", "reason": ""},
            {"study_id": "smallrna", "status": "ready", "accessions": "PRJNA411951", "reason": ""},
            {"study_id": "liu2025", "status": "deferred", "accessions": "GSE190654", "reason": "no is outside --use"},
        ]
        rows = expression_runs.resolve_studies(plan, fetch, {"miao2021", "smallrna", "liu2025"})
        by_study = {row["study_id"]: row for row in rows}
        self.assertEqual(by_study["miao2021"]["status"], "not_on_ena")
        self.assertEqual(by_study["smallrna"]["status"], "skipped_library")
        self.assertEqual(by_study["smallrna"]["fastq_ftp"], "")
        self.assertEqual(by_study["liu2025"]["status"], "not_ready")


class ContrastTest(unittest.TestCase):
    def test_named_graft_contrasts_stay_separate(self) -> None:
        members = [
            {"condition": "intact"},
            {"condition": "homograft"},
            {"condition": "compatible_heterograft"},
            {"condition": "incompatible_heterograft"},
        ]
        labels = [item[0] for item in expression_de.contrast_pairs(members)]
        self.assertEqual(
            labels,
            ["graft_vs_intact", "heterograft_vs_homograft", "incompatible_vs_compatible"],
        )
        self.assertNotIn("incompatible_heterograft_vs_intact", labels)


class ManifestTest(unittest.TestCase):
    def test_union_reads_wait_for_a_control_class(self) -> None:
        runs = [
            {
                "study_id": "melnyk2018",
                "status": "fastq",
                "run_accession": "SRR1",
                "sample_accession": "SAMN1",
                "sample_title": "Col-0 graft 24HAG",
                "scientific_name": "Arabidopsis thaliana",
                "library_layout": "PAIRED",
                "library_strategy": "RNA-Seq",
                "notes": "",
            },
            {"study_id": "miao2021", "status": "not_on_ena", "run_accession": "", "notes": "not on SRA or ENA"},
        ]
        plan = [
            {"study_id": "melnyk2018", "sampling": "flanks", "reason": ""},
            {"study_id": "miao2021", "sampling": "union", "reason": ""},
        ]
        rows = expression_manifest.build_manifest(runs, plan)
        by_study = {row["study_id"]: row for row in rows}
        self.assertEqual(by_study["melnyk2018"]["eligibility"], "needs_curation")
        self.assertEqual(by_study["melnyk2018"]["tissue_class"], "flanks")
        self.assertEqual(by_study["melnyk2018"]["control_class"], "")
        self.assertEqual(by_study["miao2021"]["eligibility"], "unavailable")
        curated = dict(rows[0], control_class="homograft", eligibility="formal")
        samples = expression_manifest.samples_from_manifest([curated], "Ath")
        self.assertEqual(samples[0]["condition"], "homograft")
        self.assertEqual(samples[0]["species_id"], "Ath")


class QuantAggregateTest(unittest.TestCase):
    def test_transcripts_of_one_locus_are_summed_as_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "SRR1_quant"
            second = Path(tmp) / "SRR2_quant"
            first.mkdir()
            second.mkdir()
            header = "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
            (first / "quant.sf").write_text(header + "AT1G01010.1\t100\t80\t10\t4\nAT1G01010.2\t100\t80\t5\t6\n")
            (second / "quant.sf").write_text(header + "AT1G01010.1\t100\t80\t1\t1.5\n")
            genes, runs, matrix, _qc = expression_quant.aggregate([first, second])
        self.assertEqual(genes, ["AT1G01010"])
        self.assertEqual(runs, ["SRR1", "SRR2"])
        self.assertEqual(matrix, [[10.0, 1.5]])


class SummaryTest(unittest.TestCase):
    def test_summary_joins_the_strongest_contrast(self) -> None:
        targets = [{"Orthogroup": "OG1", "gene": "GENE", "species_id": "Ath", "locus_id": "AT1G01010", "protein_id": "NP_1"}]
        plan = [
            {"status": "ready", "species_ids": "Ath"},
            {"status": "no_genome", "species_ids": ""},
        ]
        de_rows = [
            {"locus_id": "AT1G01010", "contrast": "late", "log2_fold_change": "0.2", "padj": "0.2", "method": "welch"},
            {"locus_id": "AT1G01010", "contrast": "early", "log2_fold_change": "2.5", "padj": "0.01", "method": "welch"},
        ]
        modules = [{"is_target": "yes", "locus_id": "AT1G01010", "module": "M1", "degree": "3"}]
        promoters = [{"locus_id": "AT1G01010", "motif": "AuxRE", "count": "2"}]
        rows = expression_summary.summarize(targets, plan, de_rows, modules, promoters)
        self.assertEqual(rows[0]["n_ready_studies"], 1)
        self.assertEqual(rows[0]["de_contrast"], "early")
        self.assertEqual(rows[0]["network_module"], "M1")
        self.assertEqual(rows[0]["promoter_motifs"], "AuxRE:2")


class HeatmapTest(unittest.TestCase):
    def test_each_experiment_gets_its_own_genes(self) -> None:
        counts = {
            "AT1G01010": {"s1": 100.0, "s2": 0.0, "s3": 0.0, "s4": 0.0},
            "SOLYC01G000010": {"s1": 0.0, "s2": 0.0, "s3": 40.0, "s4": 10.0},
            "AT1G09999": {"s1": 900.0, "s2": 100.0, "s3": 60.0, "s4": 90.0},
        }
        samples = ["s1", "s2", "s3", "s4"]
        sheet = [
            {"sample": "s1", "study_id": "melnyk2018", "species_id": "Ath", "condition": "intact"},
            {"sample": "s2", "study_id": "melnyk2018", "species_id": "Ath", "condition": "homograft"},
            {"sample": "s3", "study_id": "xie2019", "species_id": "Sly", "condition": "intact"},
            {"sample": "s4", "study_id": "xie2019", "species_id": "Sly", "condition": "homograft"},
        ]
        targets = [
            {"gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G01010", "Orthogroup": "OG1"},
            {"gene": "ABSENT", "species_id": "Ath", "locus_id": "AT1G00020", "Orthogroup": "OG2"},
            {"gene": "SLWOX", "species_id": "Sly", "locus_id": "Solyc01g000010", "Orthogroup": "OG1"},
        ]
        plan = [
            {"study_id": "melnyk2018", "citation": "Melnyk 2018", "sampling": "union"},
            {"study_id": "xie2019", "citation": "Xie 2019", "sampling": "union"},
        ]
        html = expression_heatmap.render(counts, samples, sheet, targets, plan)
        self.assertIn('id="melnyk2018"', html)
        self.assertIn('id="xie2019"', html)
        self.assertIn("Melnyk 2018", html)
        melnyk, xie = html.split('id="xie2019"', 1)
        self.assertIn("WOX4", melnyk)
        self.assertIn("ABSENT", melnyk)
        self.assertNotIn("SLWOX", melnyk)
        self.assertIn("SLWOX", xie)
        self.assertNotIn("WOX4", xie)
        self.assertIn("Not in this count matrix", melnyk)
        library = 1000.0
        shown = f"{expression_heatmap.log2_cpm(100.0, library):.1f}"
        self.assertIn(f">{shown}<", html)
        self.assertIn('href="expression.html" aria-current="page"', html)


if __name__ == "__main__":
    unittest.main()
