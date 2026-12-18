#!/usr/bin/env python3
"""Catalog, study plan, and the three expression analyses."""

from __future__ import annotations

import gzip
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import expression_align  # noqa: E402
import expression_common as common  # noqa: E402
import expression_de  # noqa: E402
import expression_de_heatmap  # noqa: E402
import expression_fastq  # noqa: E402
import expression_heatmap  # noqa: E402
import expression_qc_page  # noqa: E402
import expression_manifest  # noqa: E402
import expression_network  # noqa: E402
import expression_network_view  # noqa: E402
import expression_quant  # noqa: E402
import expression_plan  # noqa: E402
import expression_promoters  # noqa: E402
import expression_runs  # noqa: E402
import expression_summary  # noqa: E402
import expression_targets  # noqa: E402
import expression_timecourse  # noqa: E402
import expression_wgcna  # noqa: E402
from gff_genes import gene_maps  # noqa: E402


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

    def test_orthologs_from_selected_families_are_included_for_other_species(self) -> None:
        crosswalk = [
            {
                "query_gene": "WOX4",
                "query_taxon": "Arabidopsis thaliana",
                "species_id": "Ath",
                "match_method": "locus",
                "original_id": "AT1G46480.1",
                "gene_key": "AT1G46480",
                "new_id": "Ath|Arabidopsis_thaliana|AT1G46480.1",
            }
        ]
        families = [
            {
                "Orthogroup": "OG0001842",
                "genes_of_interest": "WOX4",
                "reference_gene": "WOX4",
                "reference_member": "Ath|Arabidopsis_thaliana|AT1G46480.1",
                "matched_members": "Ath|Arabidopsis_thaliana|AT1G46480.1",
                "members": (
                    "Ath|Arabidopsis_thaliana|AT1G46480.1,"
                    "Ath|Arabidopsis_thaliana|AT9G99999.1,"
                    "Sly|Solanum_lycopersicum|XP_004236000.1,"
                    "Sly|Solanum_lycopersicum|XP_004236001.1"
                ),
            }
        ]
        maps = {"Sly": {"XP_004236000.1": "LOC101263421"}}
        targets = expression_targets.build_targets(crosswalk, families, maps)
        by_seq = {row["sequence_id"]: row for row in targets}
        self.assertEqual(set(by_seq), {
            "Ath|Arabidopsis_thaliana|AT1G46480.1",
            "Sly|Solanum_lycopersicum|XP_004236000.1",
            "Sly|Solanum_lycopersicum|XP_004236001.1",
        })
        self.assertEqual(by_seq["Sly|Solanum_lycopersicum|XP_004236000.1"]["locus_id"], "LOC101263421")
        self.assertEqual(by_seq["Sly|Solanum_lycopersicum|XP_004236000.1"]["gene"], "WOX4")
        self.assertEqual(by_seq["Sly|Solanum_lycopersicum|XP_004236000.1"]["binomial"], "Solanum lycopersicum")
        self.assertEqual(by_seq["Sly|Solanum_lycopersicum|XP_004236001.1"]["locus_id"], "XP_004236001")


class DifferentialExpressionTest(unittest.TestCase):
    def test_plan_keeps_study_model_and_needs_two_per_side(self) -> None:
        samples = [f"s{i}" for i in range(8)]
        sheet = [
            {"sample": "s0", "condition": "intact", "study_id": "melnyk2018", "species_id": "Ath", "reference": "yes"},
            {"sample": "s1", "condition": "intact", "study_id": "melnyk2018", "species_id": "Ath", "reference": "yes"},
            {"sample": "s2", "condition": "intact", "study_id": "melnyk2018", "species_id": "Ath", "reference": "yes"},
            {"sample": "s3", "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
            {"sample": "s4", "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
            {"sample": "s5", "condition": "cut", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
            {"sample": "s6", "condition": "intact", "study_id": "solo", "species_id": "Sly", "reference": ""},
            {"sample": "missing", "condition": "grafted", "study_id": "melnyk2018", "species_id": "Ath", "reference": ""},
        ]
        plan = expression_de.contrast_plan(samples, sheet)
        self.assertEqual([row["contrast"] for row in plan], ["grafted_vs_intact"])
        row = plan[0]
        self.assertEqual(row["reference_samples"], "s0;s1;s2")
        self.assertEqual(row["condition_samples"], "s3;s4")
        # The single "cut" sample still joins the model and its dispersion estimate.
        self.assertEqual(row["model_samples"], "s0;s1;s2;s3;s4;s5")
        self.assertEqual(row["model_conditions"].split(";")[-1], "cut")

    def test_collect_maps_deseq_rows_to_characterized_loci(self) -> None:
        raw = [
            {"gene_id": "AT1G01010", "study_id": "melnyk2018", "species_id": "Ath", "contrast": "grafted_vs_intact",
             "reference": "intact", "condition": "grafted", "base_mean": "120", "log2_fold_change": "2.9",
             "lfc_se": "0.3", "stat": "9.6", "pvalue": "1e-21", "padj": "4e-18", "n_reference": "3", "n_condition": "3"},
            {"gene_id": "AT1G09999", "study_id": "melnyk2018", "species_id": "Ath", "contrast": "grafted_vs_intact",
             "reference": "intact", "condition": "grafted", "base_mean": "3", "log2_fold_change": "0.1",
             "lfc_se": "1.2", "stat": "0.08", "pvalue": "0.9", "padj": "NA", "n_reference": "3", "n_condition": "3"},
        ]
        targets = [{"locus_id": "AT1G01010", "protein_id": "", "sequence_id": ""}]
        chosen, every = expression_de.collect(raw, targets)
        self.assertEqual([row["gene_id"] for row in chosen], ["AT1G01010"])
        self.assertEqual(len(every), 2)
        self.assertEqual(every[1]["padj"], "")
        self.assertEqual(chosen[0]["method"], "DESeq2 Wald test (~ condition)")
        self.assertEqual(set(chosen[0]), set(expression_de.DE_FIELDS))

    def test_deseq2_script_fits_one_model_per_study(self) -> None:
        text = (ROOT / "bin" / "expression_deseq2.R").read_text()
        self.assertIn("DESeqDataSetFromMatrix(m, coldata, design = ~ condition)", text)
        self.assertIn('results(fit, contrast = c("condition"', text)
        self.assertIn('fitType = "local"', text)

    def test_identical_groups_are_not_called(self) -> None:
        difference, pvalue = common.welch([1, 2, 3], [1, 2, 3])
        self.assertEqual(difference, 0)
        self.assertGreater(pvalue, 0.99)


class DeHeatmapTest(unittest.TestCase):
    def test_cells_show_fold_change_padj_and_filtering(self) -> None:
        targets = [
            {"Orthogroup": "OG1", "gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G46480"},
            {"Orthogroup": "OG2", "gene": "DOF5.6", "species_id": "Ath", "locus_id": "AT5G62940"},
            {"Orthogroup": "OG2", "gene": "HCA2", "species_id": "Ath", "locus_id": "AT5G62940"},
            {"Orthogroup": "OG3", "gene": "ANAC071", "species_id": "Ath", "locus_id": "AT4G17980"},
        ]
        base = {"study_id": "melnyk2018", "species_id": "Ath", "contrast": "graft_vs_intact",
                "reference": "intact", "condition": "homograft", "n_reference": "3", "n_condition": "3"}
        de = [
            dict(base, gene_id="AT1G46480", locus_id="AT1G46480", log2_fold_change="2.5", pvalue="1e-8", padj="2e-6"),
            dict(base, gene_id="AT5G62940", locus_id="AT5G62940", log2_fold_change="-0.4", pvalue="0.3", padj=""),
        ]
        html = expression_de_heatmap.render(de, targets)
        self.assertIn('href="de_heatmap.html" aria-current="page"', html)
        self.assertIn("3 characterized genes × 1 contrasts · 1 cells with padj &lt; 0.05", html)
        self.assertIn("DOF5.6, HCA2", html)
        self.assertIn('class="sig"', html)
        self.assertIn("<b>2.50</b><small>2.0e-06</small>", html)
        self.assertIn("<small>filtered</small>", html)
        self.assertEqual(html.count('class="missing"'), 1)  # ANAC071 has no DESeq2 row
        self.assertIn("homograft<small>vs intact</small>", html)
        self.assertEqual(expression_de_heatmap.de_color(5, 2), expression_de_heatmap.UP)
        self.assertEqual(expression_de_heatmap.de_color(-2, 2), expression_de_heatmap.DOWN)
        self.assertEqual(expression_de_heatmap.de_color(0, 2), expression_de_heatmap.MID)

    def test_empty_results_explain_requirements(self) -> None:
        html = expression_de_heatmap.render([], [{"species_id": "Ath", "locus_id": "AT1G01010", "gene": "X"}])
        self.assertIn("No DESeq2 contrast has results", html)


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

    def test_one_piece_contig_name_still_matches_the_gff(self) -> None:
        genome = {"Niben101Ctg00054Ctg001": "A" * 30 + "TGTCTC" + "C" * 80}
        location = ("Niben101Ctg00054", 80, 100, "+")
        sequence = expression_promoters.upstream_sequence(genome, location, 1500)
        self.assertIn("TGTCTC", sequence)

    def test_each_species_uses_its_own_assembly(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ath_fa = root / "Ath.genome.fna"
            ath_gff = root / "Ath.gff3"
            sly_fa = root / "Sly.genome.fna"
            sly_gff = root / "Sly.gff3"
            ath_fa.write_text(">chr1\n" + ("A" * 40) + "TGTCTC" + ("C" * 80) + "\n")
            ath_gff.write_text("chr1\t.\tgene\t80\t90\t.\t+\t.\tID=AT1G01010\n")
            sly_fa.write_text(">SL4.0ch01\n" + ("G" * 200) + "\n")
            sly_gff.write_text("SL4.0ch01\t.\tgene\t50\t80\t.\t+\t.\tID=Solyc01g000010\n")
            targets = [
                {"Orthogroup": "OG1", "gene": "ATH", "species_id": "Ath", "locus_id": "AT1G01010"},
                {"Orthogroup": "OG1", "gene": "SLY", "species_id": "Sly", "locus_id": "Solyc01g000010"},
            ]
            pairs = expression_promoters.assembly_pairs(
                [str(ath_fa), str(sly_fa)],
                [str(ath_gff), str(sly_gff)],
            )
            rows = expression_promoters.scan_assemblies(targets, pairs, 1500)
        self.assertTrue(any(row["locus_id"] == "AT1G01010" and row["motif"] == "AuxRE" for row in rows))
        self.assertFalse(any(row["locus_id"] == "Solyc01g000010" and row["motif"] == "AuxRE" for row in rows))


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

    def test_a_fastq_download_does_not_need_the_study_plan(self) -> None:
        argv = sys.argv
        sys.argv = [
            "expression_runs.py",
            "--download-field",
            "https://example.test/SRR6312327_1.fastq.gz;https://example.test/SRR6312327_2.fastq.gz",
            "--dest",
            "melnyk2018/SRR6312327",
        ]
        try:
            args = expression_runs.parse_args()
        finally:
            sys.argv = argv
        self.assertEqual(args.plan, "")
        self.assertEqual(args.out, "")
        self.assertEqual(args.dest, "melnyk2018/SRR6312327")
        self.assertEqual(len(expression_runs.https_urls(args.download_field)), 2)
        candidates = expression_runs.download_candidates(expression_runs.https_urls(args.download_field)[0])
        self.assertEqual(
            candidates,
            [
                "https://example.test/SRR6312327_1.fastq.gz",
                "http://example.test/SRR6312327_1.fastq.gz",
                "ftp://example.test/SRR6312327_1.fastq.gz",
            ],
        )

    def test_a_partial_fastq_is_resumed_and_a_bad_partial_is_removed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            partial = root / "SRR6312353_1.fastq.gz"
            partial.write_bytes(b"\x1f\x8b" + b"\x00" * 32)
            empty = root / "empty.fastq.gz"
            empty.write_bytes(b"")
            corrupt = root / "corrupt.fastq.gz"
            corrupt.write_bytes(b"<html>not a gzip</html>")
            missing = root / "missing.fastq.gz"

            self.assertTrue(expression_runs.resumable_partial(partial))
            self.assertTrue(expression_runs.prepare_partial(partial))
            self.assertEqual(partial.stat().st_size, 34)

            self.assertFalse(expression_runs.resumable_partial(empty))
            self.assertFalse(expression_runs.prepare_partial(empty))
            self.assertFalse(empty.exists())

            self.assertFalse(expression_runs.resumable_partial(corrupt))
            self.assertFalse(expression_runs.prepare_partial(corrupt))
            self.assertFalse(corrupt.exists())
            self.assertFalse(expression_runs.prepare_partial(missing))

            resumed = expression_runs.curl_download_args("ftp://ftp.sra.ebi.ac.uk/vol1/SRR6312353_1.fastq.gz", partial, True)
            fresh = expression_runs.curl_download_args("https://ftp.sra.ebi.ac.uk/vol1/SRR6312353_1.fastq.gz", partial, False)
        self.assertEqual(resumed[resumed.index("-C") + 1], "-")
        self.assertNotIn("-C", fresh)
        self.assertEqual(resumed[:11], fresh[:11])
        self.assertEqual(
            fresh[:11],
            [
                "curl",
                "-4",
                "-L",
                "--fail",
                "--retry",
                "3",
                "--retry-all-errors",
                "--retry-delay",
                "5",
                "--connect-timeout",
                "20",
            ],
        )
        self.assertEqual(fresh[fresh.index("--speed-time") + 1], "120")
        self.assertIn("--progress-meter", fresh)

    def test_download_retries_one_url_and_keeps_the_partial(self) -> None:
        calls = []

        def fake_run(argv, capture_output=False, text=False):
            target = Path(argv[argv.index("-o") + 1])
            calls.append((argv[-1], "-C" in argv, target.stat().st_size if target.exists() else 0))
            if len(calls) == 1:
                target.write_bytes(b"\x1f\x8b" + b"A" * 64)
                return SimpleNamespace(
                    returncode=18,
                    stderr="curl: (18) transfer closed with 602788549 bytes remaining to read\n",
                )
            if "-C" not in argv or not target.exists() or target.stat().st_size == 0:
                return SimpleNamespace(returncode=1, stderr="partial was discarded\n")
            target.write_bytes(b"\x1f\x8b" + b"A" * 128)
            return SimpleNamespace(returncode=0, stderr="")

        field = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR631/003/SRR6312353/SRR6312353_1.fastq.gz"
        with tempfile.TemporaryDirectory() as tmp, patch.object(expression_runs.time, "sleep"), patch.object(
            expression_runs.subprocess, "run", side_effect=fake_run
        ):
            expression_runs.download_fastqs(field, tmp)
            saved = Path(tmp) / "SRR6312353_1.fastq.gz"
            self.assertGreater(saved.stat().st_size, 0)
            self.assertTrue(saved.read_bytes().startswith(b"\x1f\x8b"))
            note = (Path(tmp) / "download.txt").read_text()
        self.assertEqual(len(calls), 2)
        self.assertTrue(calls[0][0].startswith("https://"))
        self.assertFalse(calls[0][1])
        self.assertEqual(calls[1][0], calls[0][0])
        self.assertTrue(calls[1][1])
        self.assertGreater(calls[1][2], 0)
        self.assertTrue(note.startswith("https://"))
        self.assertNotIn("http://", note)

    def test_download_drops_a_corrupt_partial_before_retrying(self) -> None:
        calls = []

        def fake_run(argv, capture_output=False, text=False):
            target = Path(argv[argv.index("-o") + 1])
            calls.append(("-C" in argv, target.stat().st_size if target.exists() else 0))
            if len(calls) == 1:
                target.write_bytes(b"")
                return SimpleNamespace(returncode=52, stderr="curl: (52) Empty reply from server\n")
            if len(calls) == 2:
                target.write_bytes(b"<html>not a gzip</html>")
                return SimpleNamespace(returncode=56, stderr="curl: (56) OpenSSL SSL_read: unexpected eof while reading\n")
            if "-C" in argv or (target.exists() and target.stat().st_size > 0):
                return SimpleNamespace(returncode=1, stderr="kept a bad partial\n")
            target.write_bytes(b"\x1f\x8b" + b"ok")
            return SimpleNamespace(returncode=0, stderr="")

        field = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR631/003/SRR6312353/SRR6312353_1.fastq.gz"
        with tempfile.TemporaryDirectory() as tmp, patch.object(expression_runs.time, "sleep"), patch.object(
            expression_runs.subprocess, "run", side_effect=fake_run
        ):
            expression_runs.download_fastqs(field, tmp)
            saved = (Path(tmp) / "SRR6312353_1.fastq.gz").read_bytes()
        self.assertEqual(len(calls), 3)
        self.assertEqual(calls[1], (False, 0))
        self.assertEqual(calls[2], (False, 0))
        self.assertTrue(saved.startswith(b"\x1f\x8b"))

    def test_download_stops_after_a_few_attempts_per_scheme(self) -> None:
        calls = []

        def fake_run(argv, capture_output=False, text=False):
            target = Path(argv[argv.index("-o") + 1])
            size = target.stat().st_size if target.exists() else 0
            calls.append((argv[-1], "-C" in argv, size))
            target.write_bytes(b"\x1f\x8b" + b"B" * 40)
            return SimpleNamespace(returncode=18, stderr="curl: (18) transfer closed\n")

        field = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR631/003/SRR6312353/SRR6312353_1.fastq.gz"
        with tempfile.TemporaryDirectory() as tmp, patch.object(expression_runs.time, "sleep") as slept, patch.object(
            expression_runs.subprocess, "run", side_effect=fake_run
        ):
            with self.assertRaises(SystemExit):
                expression_runs.download_fastqs(field, tmp)
            partial = Path(tmp) / "SRR6312353_1.fastq.gz"
            self.assertTrue(partial.is_file())
            self.assertTrue(partial.read_bytes().startswith(b"\x1f\x8b"))
        attempts = expression_runs.DOWNLOAD_ATTEMPTS
        urls = [item[0] for item in calls]
        self.assertEqual(len(calls), attempts * 3)
        self.assertTrue(all(url.startswith("https://") for url in urls[:attempts]))
        self.assertTrue(all(url.startswith("http://") for url in urls[attempts : attempts * 2]))
        self.assertTrue(all(url.startswith("ftp://") for url in urls[attempts * 2 :]))
        self.assertFalse(calls[0][1])
        self.assertEqual(calls[0][2], 0)
        self.assertTrue(all(resume and size > 0 for _url, resume, size in calls[1:]))
        self.assertEqual(slept.call_count, (attempts - 1) * 3)


class FastqCheckTest(unittest.TestCase):
    def test_a_truncated_gzip_is_not_a_fastq(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "SRR6312354_2.fastq.gz"
            path.write_bytes(b"\x1f\x8b" + b"\x00" * 20)
            self.assertFalse(expression_fastq.readable_fastq(path))
            buffer = io.BytesIO()
            with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as handle:
                handle.write(b"@r1\nACGT\n+\nIIII\n")
            path.write_bytes(buffer.getvalue())
            self.assertTrue(expression_fastq.readable_fastq(path))
            buffer = io.BytesIO()
            with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as handle:
                handle.write(b"@r1\nACGT\n@SRR6312354.884250GCAAGACCAGTCATC\nIIII\n")
            path.write_bytes(buffer.getvalue())
            self.assertFalse(expression_fastq.readable_fastq(path))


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
        curated = dict(rows[0], control_class="homograft", eligibility="formal", time_value="24", time_unit="HAG", sampled_side="both")
        samples = expression_manifest.samples_from_manifest([curated], "Ath")
        self.assertEqual(samples[0]["condition"], "homograft")
        self.assertEqual(samples[0]["species_id"], "Ath")
        self.assertEqual(samples[0]["time_value"], "24")
        self.assertEqual(samples[0]["time_unit"], "HAG")
        self.assertEqual(samples[0]["sampled_side"], "both")


FC_HEADER = "# Program:featureCounts v2.0.6\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tsample.bam\n"


class QuantAggregateTest(unittest.TestCase):
    def test_gene_versions_of_one_locus_are_summed_as_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "SRR1__Sly.counts.txt"
            second = Path(tmp) / "SRR2__Sly.counts.txt"
            first.write_text(FC_HEADER + "Solyc04g078650.4\tSL4.0ch04\t1\t900\t+\t900\t4\nSolyc04g078650.3\tSL4.0ch04\t1\t900\t+\t900\t6\n")
            second.write_text(FC_HEADER + "Solyc04g078650.4\tSL4.0ch04\t1\t900\t+\t900\t1\n")
            genes, columns, matrix, _files = expression_quant.aggregate([first, second])
        self.assertEqual(genes, ["SOLYC04G078650"])
        self.assertEqual([column for column, _run, _species in columns], ["SRR1", "SRR2"])
        self.assertEqual(matrix, [[10.0, 1.0]])

    def test_a_heterograft_run_becomes_one_column_per_partner(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ath = root / "SRR9__Ath.counts.txt"
            sly = root / "SRR9__Sly.counts.txt"
            ath.write_text(FC_HEADER + "AT1G01010\tNC_003070.9\t1\t900\t+\t900\t10\n")
            sly.write_text(FC_HEADER + "Solyc04g078650.4\tSL4.0ch04\t1\t900\t+\t900\t30\n")
            (root / "SRR9__Ath.counts.txt.summary").write_text("Status\tsample.bam\nAssigned\t10\nUnassigned_NoFeatures\t2\n")
            (root / "SRR9__Sly.counts.txt.summary").write_text("Status\tsample.bam\nAssigned\t30\n")
            log = root / "SRR9__Ath.Log.final.out"
            log.write_text("                          Number of input reads |\t100\n                   Uniquely mapped reads % |\t40.00%\n")
            partners = root / "SRR9.partners.tsv"
            common.write_tsv(
                partners,
                [{"run_accession": "SRR9", "species_ids": "Ath;Sly", "reads_by_species": "Ath=12;Sly=33",
                  "ambiguous_reads": "5", "classified_reads": "50", "ambiguous_fraction": "0.1000"}],
                expression_align.PARTNER_FIELDS,
            )
            manifest = [
                {
                    "run_accession": "SRR9",
                    "study_id": "graft",
                    "eligibility": "needs_curation",
                    "control_class": "compatible_heterograft",
                    "scion": "Arabidopsis thaliana",
                    "rootstock": "Solanum lycopersicum",
                }
            ]
            planned = {"SRR9": ["Ath", "Sly"]}
            genes, columns, matrix, by_run = expression_quant.aggregate([sly, ath], planned)
            qc = expression_quant.qc_rows(by_run, planned, [log], [partners])
            samples = expression_quant.sample_rows(manifest, columns, "")
        self.assertEqual(genes, ["AT1G01010", "SOLYC04G078650"])
        self.assertEqual(columns, [("SRR9_Ath", "SRR9", "Ath"), ("SRR9_Sly", "SRR9", "Sly")])
        self.assertEqual(matrix, [[10.0, 0.0], [0.0, 30.0]])
        self.assertEqual(qc[0]["input_reads"], "100")
        self.assertEqual(qc[0]["uniquely_mapped_by_species"], "Ath=40.00%;Sly=")
        self.assertEqual(qc[0]["assigned_by_species"], "Ath=10;Sly=30")
        self.assertEqual(qc[0]["reads_by_species"], "Ath=12;Sly=33")
        self.assertEqual(qc[0]["ambiguous_fraction"], "0.1000")
        self.assertEqual([(row["sample"], row["species_id"]) for row in samples], [("SRR9_Ath", "Ath"), ("SRR9_Sly", "Sly")])
        self.assertEqual({row["condition"] for row in samples}, {"compatible_heterograft"})


class AlignPlanTest(unittest.TestCase):
    SPECIES = [
        {"id": "Ath", "genus": "Arabidopsis", "species": "thaliana"},
        {"id": "Sly", "genus": "Solanum", "species": "lycopersicum"},
        {"id": "Nbe", "genus": "Nicotiana", "species": "benthamiana"},
    ]

    def test_runs_are_routed_by_scion_rootstock_then_organism(self) -> None:
        manifest = [
            {"study_id": "s", "run_accession": "R1", "scion": "Arabidopsis thaliana", "rootstock": "Solanum lycopersicum"},
            {"study_id": "s", "run_accession": "R2", "scion": "Ath", "rootstock": "Ath"},
            {"study_id": "s", "run_accession": "R3", "scientific_name": "Solanum lycopersicum"},
            {"study_id": "s", "run_accession": "R4", "scion": "Nicotiana benthamiana", "rootstock": "Arabidopsis thaliana"},
            {"study_id": "s", "run_accession": "R5", "scientific_name": "plant metagenome"},
            {"study_id": "t", "run_accession": "R6"},
        ]
        rows = expression_align.plan_runs(
            manifest, self.SPECIES, [{"study_id": "t", "species_ids": "Ath"}], {"Ath", "Sly"}, ""
        )
        by_run = {row["run_accession"]: row for row in rows}
        self.assertEqual(by_run["R1"]["species_ids"], "Ath;Sly")
        self.assertEqual(by_run["R1"]["species_source"], "scion and rootstock")
        self.assertEqual(by_run["R2"]["species_ids"], "Ath")
        self.assertEqual(by_run["R3"]["species_ids"], "Sly")
        self.assertEqual(by_run["R3"]["species_source"], "ENA organism")
        self.assertEqual(by_run["R4"]["species_ids"], "Ath")
        self.assertIn("no genome and GFF3 for Nbe", by_run["R4"]["note"])
        self.assertEqual(by_run["R5"]["index_key"], "")
        self.assertEqual(by_run["R6"]["species_ids"], "Ath")
        self.assertEqual(by_run["R6"]["species_source"], "study")

    def test_exons_are_counted_by_the_gene_protein_qc_names(self) -> None:
        gff_text = (
            "NC_1\tRefSeq\tgene\t1\t900\t.\t+\t.\tID=gene-LOC101263421\n"
            "NC_1\tRefSeq\tmRNA\t1\t900\t.\t+\t.\tID=rna-XM_1.1;Parent=gene-LOC101263421\n"
            "NC_1\tRefSeq\texon\t1\t300\t.\t+\t.\tID=exon-XM_1.1-1;Parent=rna-XM_1.1\n"
            "NC_1\tRefSeq\texon\t500\t900\t.\t+\t.\tID=exon-XM_1.1-2;Parent=rna-XM_1.1\n"
            "NC_1\tRefSeq\tCDS\t1\t300\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;protein_id=XP_1.1\n"
            "NC_003070.9\tRefSeq\texon\t3631\t3913\t.\t+\t.\tParent=rna-NM_1;gene=NAC001;locus_tag=AT1G01010\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            gff = Path(tmp) / "Sly.gff3"
            gff.write_text(gff_text)
            saf = Path(tmp) / "Sly.saf"
            n_exons, n_genes = expression_align.write_saf(gff, saf)
            rows = saf.read_text().splitlines()
            maps = gene_maps([str(gff)])
        self.assertEqual((n_exons, n_genes), (3, 2))
        self.assertEqual(rows[0], "GeneID\tChr\tStart\tEnd\tStrand")
        self.assertEqual(rows[1], "LOC101263421\tNC_1\t1\t300\t+")
        self.assertEqual(rows[3], "AT1G01010\tNC_003070.9\t3631\t3913\t+")
        crosswalk = [
            {
                "species_id": "Sly",
                "query_gene": "WOX4",
                "gene_key": "XP_1",
                "original_id": "XP_1.1",
                "new_id": "Sly|Solanum_lycopersicum|XP_1.1",
                "match_method": "ortholog",
            }
        ]
        targets = expression_targets.build_targets(crosswalk, [], maps)
        self.assertEqual(targets[0]["locus_id"], "LOC101263421")
        self.assertEqual(targets[0]["protein_id"], "XP_1.1")

    def test_star_index_sizes_follow_the_genome(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            genome = Path(tmp) / "small.fa"
            genome.write_text(">a\n" + "ACGT" * 2500 + "\n>b\n" + "ACGT" * 2500 + "\n")
            self.assertEqual(expression_align.star_params(genome), (6, 13))

    def test_eagle_classes_become_partner_reads_and_an_ambiguous_fraction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            listing = Path(tmp) / "SRR9.eagle.list"
            listing.write_text(
                "r1\tREF\tchrA\t1\t-1\t-9\t-50\t0\n"
                "r2\tREF\tchrA\t5\t-1\t-9\t-50\t0\n"
                "r3\tALT\tchrA\t9\t-9\t-1\t-50\t0\n"
                "r4\tUNK\tchrA\t9\t-1\t-1\t-50\t0\n"
            )
            row = expression_align.count_partners(listing, "SRR9", "Sly", "Can")
        self.assertEqual(row["reads_by_species"], "Sly=2;Can=1")
        self.assertEqual(row["ambiguous_reads"], 1)
        self.assertEqual(row["ambiguous_fraction"], "0.2500")

    def test_unreadable_mates_leave_the_run_single_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "SRR6312354"
            run.mkdir()
            good = run / "SRR6312354_1.fastq"
            bad = run / "SRR6312354_2.fastq"
            good.write_text("@r1\nACGT\n+\nIIII\n")
            bad.write_text("@r1\nACGT\n@oops\nIIII\n")
            mode, first, second = expression_fastq.pick_reads(run)
            self.assertEqual((mode, first, second), ("single", [good], []))
            bad.write_text("@r1\nACGT\n+\nIIII\n")
            mode, first, second = expression_fastq.pick_reads(run)
            self.assertEqual((mode, first, second), ("paired", [good], [bad]))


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
    def test_headers_link_runs_and_describe_samples(self) -> None:
        counts = {"AT1G01010": {"SRR6312297": 50.0, "SRR6312298": 10.0}}
        samples = ["SRR6312297", "SRR6312298"]
        sheet = [
            {"sample": "SRR6312297", "study_id": "melnyk2018", "species_id": "Ath", "condition": ""},
            {"sample": "SRR6312298", "study_id": "melnyk2018", "species_id": "Ath", "condition": ""},
        ]
        manifest = [
            {"run_accession": "SRR6312297", "sample_title": "Col-0 graft junction 24 HAG rep1",
             "control_class": "", "time_value": "", "time_unit": ""},
            {"run_accession": "SRR6312298", "sample_title": "intact hypocotyl rep2",
             "control_class": "homograft", "time_value": "24", "time_unit": "h", "sampled_side": "scion"},
        ]
        catalog = [{"study_id": "melnyk2018", "combinations": "Arabidopsis thaliana Col-0 self-graft",
                    "timepoints": "6-240 HAG", "accessions": "GSE107203;PRJNA419306"}]
        targets = [{"gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G01010", "Orthogroup": "OG1"}]
        plan = [{"study_id": "melnyk2018", "citation": "Melnyk 2018", "accessions": "GSE107203;PRJNA419306"}]
        html = expression_heatmap.render(counts, samples, sheet, targets, plan, manifest, catalog)
        self.assertIn('href="https://www.ncbi.nlm.nih.gov/sra/SRR6312297"', html)
        self.assertIn("Col-0 graft junction 24 HAG rep1", html)
        self.assertIn("homograft · 24 h · scion", html)
        self.assertIn('title="SRR6312298: intact hypocotyl rep2"', html)
        self.assertIn('href="https://www.ncbi.nlm.nih.gov/bioproject/PRJNA419306"', html)
        self.assertIn('href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107203"', html)
        self.assertIn("Arabidopsis thaliana Col-0 self-graft; 6-240 HAG", html)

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
        self.assertIn('id="melnyk2018-Ath"', html)
        self.assertIn('id="xie2019-Sly"', html)
        self.assertIn("Melnyk 2018 · Ath", html)
        self.assertIn("Xie 2019 · Sly", html)
        melnyk, xie = html.split('id="xie2019-Sly"', 1)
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
        self.assertIn('href="expression_qc.html"', html)
        self.assertIn('href="network.html"', html)
        self.assertIn('class="heat-bar"', html)
        # Low uses dark viridis purple with light ink; high uses bright viridis yellow with dark ink.
        self.assertIn("background:rgb(68,1,84);color:#ffffff", melnyk)
        self.assertIn("background:rgb(253,231,37);color:#111111", melnyk)

    def test_viridis_scale_and_contrast_across_endpoints_and_midpoint(self) -> None:
        self.assertEqual(expression_heatmap.heat_color(0.0), (68, 1, 84))
        self.assertEqual(expression_heatmap.heat_color(0.5), (33, 145, 140))
        self.assertEqual(expression_heatmap.heat_color(1.0), (253, 231, 37))
        self.assertEqual(expression_heatmap.heat_color(-0.5), (68, 1, 84))
        self.assertEqual(expression_heatmap.heat_color(1.5), (253, 231, 37))
        self.assertIn("color:#ffffff", expression_heatmap.heat_style((68, 1, 84)))
        self.assertIn("color:#111111", expression_heatmap.heat_style((253, 231, 37)))


class ReadQcPageTest(unittest.TestCase):
    def test_wrapper_points_at_the_multiqc_report(self) -> None:
        html = expression_qc_page.render(expression_qc_page.LOCAL_IFRAME)
        self.assertIn('src="multiqc_report.html"', html)
        self.assertIn('href="expression_qc.html" aria-current="page"', html)
        self.assertIn('href="expression.html"', html)
        self.assertLess(html.index(">Read QC</a>"), html.index(">Expression</a>"))
        self.assertNotIn("percent_mapped", html)
        curated = expression_qc_page.render(expression_qc_page.CURATED_IFRAME)
        self.assertIn('src="multiqc_report.html"', curated)

    def test_report_copy_adds_the_qc_link(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "15_curated"
            report.mkdir()
            (report / "index.html").write_text(
                '<nav class="nav" aria-label="Summary pages"><a href="index.html">Families</a></nav>'
            )
            out = root / "expression_qc.html"
            (root / "multiqc_report.html").write_text("<html>MultiQC</html>")
            argv = sys.argv
            sys.argv = [
                "expression_qc_page.py",
                "--iframe",
                "multiqc_report.html",
                "--out",
                str(out),
                "--report-dir",
                str(report),
            ]
            try:
                expression_qc_page.main()
            finally:
                sys.argv = argv
            self.assertIn('src="multiqc_report.html"', out.read_text())
            copied = (report / "expression_qc.html").read_text()
            self.assertIn('src="multiqc_report.html"', copied)
            self.assertEqual((report / "multiqc_report.html").read_text(), "<html>MultiQC</html>")
            self.assertIn('href="expression_qc.html"', (report / "index.html").read_text())


def _network_payload(html: str) -> dict:
    marker = 'id="network-data">'
    start = html.index(marker) + len(marker)
    end = html.index("</script>", start)
    return json.loads(html[start:end])


class NetworkViewTest(unittest.TestCase):
    def _rows(self):
        edges = [
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_a": "AT1G01010", "gene_b": "AT1G09999", "correlation": "0.9900", "n_samples": "6"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_a": "AT1G01010", "gene_b": "AT1G02020", "correlation": "0.9000", "n_samples": "6"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_a": "AT1G01010", "gene_b": "AT1G00001", "correlation": "0.8000", "n_samples": "6"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_a": "AT1G01010", "gene_b": "AT1G00002", "correlation": "-0.7100", "n_samples": "6"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_a": "AT1G02020", "gene_b": "AT1G09999", "correlation": "0.9500", "n_samples": "6"},
            {"study_id": "xie2019", "species_id": "Sly", "gene_a": "Solyc01g000010", "gene_b": "Solyc02g000010", "correlation": "-0.8800", "n_samples": "8"},
        ]
        modules = [
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "AT1G01010", "locus_id": "AT1G01010", "module": "M1", "degree": "4", "is_target": "yes"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "AT1G02020", "locus_id": "AT1G02020", "module": "M1", "degree": "1", "is_target": "yes"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "AT1G09999", "locus_id": "", "module": "M1", "degree": "2", "is_target": "no"},
            {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "AT1G00030", "locus_id": "AT1G00030", "module": "", "degree": "0", "is_target": "yes"},
            {"study_id": "xie2019", "species_id": "Sly", "gene_id": "Solyc01g000010", "locus_id": "Solyc01g000010", "module": "M1", "degree": "1", "is_target": "yes"},
        ]
        targets = [
            {"gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G01010"},
            {"gene": "OTHER", "species_id": "Ath", "locus_id": "AT1G02020"},
            {"gene": "ALONE", "species_id": "Ath", "locus_id": "AT1G00030"},
            {"gene": "SLWOX", "species_id": "Sly", "locus_id": "Solyc01g000010"},
        ]
        plan = [
            {"study_id": "melnyk2018", "citation": "Melnyk 2018"},
            {"study_id": "xie2019", "citation": "Xie 2019"},
        ]
        return edges, modules, targets, plan

    def test_each_study_keeps_its_strongest_links(self) -> None:
        edges, modules, targets, plan = self._rows()
        html = expression_network_view.render(edges, modules, targets, plan, max_neighbors=2)
        payload = _network_payload(html)
        self.assertEqual([item["label"] for item in payload["studies"]], ["Melnyk 2018 · Ath", "Xie 2019 · Sly"])
        self.assertIn('current.label + " · "', html)
        melnyk, xie = payload["studies"]
        names = [gene["name"] for gene in melnyk["genes"]]
        self.assertEqual(names, ["ALONE", "OTHER", "WOX4"])
        self.assertNotIn("SLWOX", names)
        wox = next(gene for gene in melnyk["genes"] if gene["name"] == "WOX4")
        self.assertEqual(wox["module"], "M1")
        self.assertEqual(wox["degree"], 4)
        self.assertEqual(wox["linkCount"], 4)
        self.assertEqual([link["r"] for link in wox["links"]], [0.99, 0.9])
        neighbor = next(link for link in wox["links"] if link["id"] == "AT1G02020")
        self.assertEqual(neighbor["name"], "OTHER")
        self.assertTrue(neighbor["target"])
        alone = next(gene for gene in melnyk["genes"] if gene["name"] == "ALONE")
        self.assertEqual(alone["links"], [])
        self.assertEqual(alone["degree"], 0)
        sly = xie["genes"][0]
        self.assertEqual(sly["name"], "SLWOX")
        self.assertEqual(sly["links"][0]["r"], -0.88)
        self.assertIn('href="network.html" aria-current="page"', html)
        self.assertIn("Positive correlation", html)
        self.assertIn("Spearman network", html)
        self.assertIn("not a WGCNA module", html)
        self.assertIn("absolute Spearman correlation 0.7", html)
        self.assertIn("at least 6 samples", html)
        self.assertIn(">Neighborhood</option>", html)
        self.assertIn('id="limit"', html)

    def test_empty_tables_still_render(self) -> None:
        html = expression_network_view.render([], [], [], [])
        self.assertIn("No coexpression edges were written", html)
        self.assertIn("absolute Spearman correlation 0.7", html)
        self.assertEqual(_network_payload(html)["minCorrelation"], "0.7")
        self.assertEqual(_network_payload(html)["minSamples"], "6")
        self.assertEqual(_network_payload(html)["studies"], [])

    def test_the_page_states_the_correlation_cutoff(self) -> None:
        edges, modules, targets, plan = self._rows()
        html = expression_network_view.render(
            edges, modules, targets, plan, min_correlation=0.85, min_samples=8
        )
        self.assertIn("absolute Spearman correlation 0.85 or above, with at least 8 samples", html)
        self.assertEqual(_network_payload(html)["minCorrelation"], "0.85")
        self.assertEqual(_network_payload(html)["minSamples"], "8")

    def test_report_copy_adds_the_network_link(self) -> None:
        edges, modules, targets, plan = self._rows()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "15_curated"
            report.mkdir()
            (report / "index.html").write_text(
                '<nav class="nav" aria-label="Summary pages"><a href="index.html">Families</a></nav>'
            )
            common.write_tsv(root / "edges.tsv", edges, expression_network.EDGE_FIELDS)
            common.write_tsv(root / "modules.tsv", modules, expression_network.MODULE_FIELDS)
            common.write_tsv(root / "targets.tsv", targets, ("gene", "species_id", "locus_id"))
            common.write_tsv(root / "plan.tsv", plan, ("study_id", "citation"))
            out = root / "network.html"
            argv = sys.argv
            sys.argv = [
                "expression_network_view.py",
                "--edges",
                str(root / "edges.tsv"),
                "--modules",
                str(root / "modules.tsv"),
                "--targets",
                str(root / "targets.tsv"),
                "--plan",
                str(root / "plan.tsv"),
                "--max-neighbors",
                "2",
                "--out",
                str(out),
                "--report-dir",
                str(report),
            ]
            try:
                expression_network_view.main()
            finally:
                sys.argv = argv
            self.assertIn("WOX4", out.read_text())
            copied = (report / "network.html").read_text()
            self.assertIn("WOX4", copied)
            self.assertIn('href="network.html"', (report / "index.html").read_text())


class WgcnaGateTest(unittest.TestCase):
    def _matrix(self, directory: Path):
        ath = [f"ath{i:02d}" for i in range(1, 16)]
        sly = [f"sly{i:02d}" for i in range(1, 15)]
        xie = [f"xie{i:02d}" for i in range(1, 6)]
        samples = ath + sly + xie
        genes = ["VAR1", "VAR2", "VAR3", "VAR4", "FLAT", "ZERO"]
        rows = []
        for gene_index, gene in enumerate(genes):
            row = {"gene_id": gene}
            for sample_index, sample in enumerate(samples):
                if gene == "FLAT":
                    value = 5
                elif gene == "ZERO":
                    value = 0
                else:
                    value = 50 + (gene_index + 1) * (sample_index + 1)
                row[sample] = value
            rows.append(row)
        common.write_tsv(directory / "counts.tsv", rows, ["gene_id", *samples])
        sheet = []
        for sample in ath:
            sheet.append({"sample": sample, "study_id": "melnyk2018", "species_id": "Ath", "condition": "grafted"})
        sheet[0]["control_class"] = "homograft"
        sheet[1]["condition"] = "intact"
        for sample in sly:
            sheet.append({"sample": sample, "study_id": "melnyk2018", "species_id": "Sly", "condition": ""})
        for sample in xie:
            sheet.append({"sample": sample, "study_id": "xie2019", "species_id": "Ath", "condition": "intact"})
        common.write_tsv(
            directory / "samples.tsv",
            sheet,
            ("sample", "condition", "study_id", "species_id", "control_class"),
        )
        return directory

    def test_sample_gate_keeps_studies_separate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = self._matrix(Path(tmp))
            rows = expression_wgcna.prepare(str(root / "counts.tsv"), str(root / "samples.tsv"), str(root / "prepared"), 15)
            by = {(row["study_id"], row["species_id"]): row for row in rows}
            self.assertEqual(set(by), {("melnyk2018", "Ath"), ("melnyk2018", "Sly"), ("xie2019", "Ath")})
            ath = by[("melnyk2018", "Ath")]
            self.assertEqual(ath["status"], "run")
            self.assertEqual(ath["n_samples"], "15")
            self.assertEqual(ath["n_genes"], "4")
            self.assertEqual(by[("melnyk2018", "Sly")]["status"], "skipped")
            self.assertEqual(by[("melnyk2018", "Sly")]["n_samples"], "14")
            self.assertEqual(by[("melnyk2018", "Sly")]["reason"], "fewer than 15 samples")
            self.assertEqual(by[("xie2019", "Ath")]["status"], "skipped")
            self.assertEqual(by[("xie2019", "Ath")]["reason"], "fewer than 15 samples")
            prepared = root / "prepared" / "groups"
            run_dirs = [item for item in prepared.iterdir() if item.is_dir()]
            self.assertEqual(len(run_dirs), 1)
            matrix = common.read_tsv(run_dirs[0] / "matrix.tsv")
            self.assertEqual([row["gene_id"] for row in matrix], ["VAR1", "VAR2", "VAR3", "VAR4"])
            self.assertEqual(len(matrix[0]) - 1, 15)
            self.assertIn("ath01", matrix[0])
            self.assertNotIn("sly01", matrix[0])
            self.assertNotIn("xie01", matrix[0])
            self.assertLess(float(matrix[0]["ath01"]), 20)
            classes = {row["sample"]: row["control_class"] for row in common.read_tsv(run_dirs[0] / "samples.tsv")}
            self.assertEqual(classes["ath01"], "homograft")
            self.assertEqual(classes["ath02"], "intact")
            self.assertEqual(classes["ath03"], "")

    def test_lower_cutoff_runs_the_smaller_study(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = self._matrix(Path(tmp))
            rows = expression_wgcna.prepare(str(root / "counts.tsv"), str(root / "samples.tsv"), str(root / "prepared"), 5)
        by = {(row["study_id"], row["species_id"]): row for row in rows}
        self.assertEqual(by[("xie2019", "Ath")]["status"], "run")
        self.assertEqual(by[("melnyk2018", "Sly")]["status"], "run")

    def test_assemble_writes_modules_power_and_the_page(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "15_curated"
            report.mkdir()
            (report / "index.html").write_text(
                '<nav class="nav" aria-label="Summary pages"><a href="index.html">Families</a></nav>'
            )
            groups = [
                {"study_id": "melnyk2018", "species_id": "Ath", "n_samples": "15", "min_samples": "15", "n_genes": "4", "status": "run", "reason": ""},
                {"study_id": "xie2019", "species_id": "Ath", "n_samples": "5", "min_samples": "15", "n_genes": "4", "status": "skipped", "reason": "fewer than 15 samples"},
                {"study_id": "zhang2020", "species_id": "Sly", "n_samples": "16", "min_samples": "15", "n_genes": "4", "status": "run", "reason": ""},
            ]
            results = root / "groups"
            self._result(
                results / "melnyk",
                "melnyk2018",
                "Ath",
                traits=[{"module": "turquoise", "control_class": "homograft", "correlation": "0.5", "pvalue": "0.01", "n_samples": "15", "note": ""}],
            )
            self._result(
                results / "zhang",
                "zhang2020",
                "Sly",
                traits=[{"module": "", "control_class": "", "correlation": "", "pvalue": "", "n_samples": "16", "note": expression_wgcna.WAIT_NOTE}],
            )
            targets = [{"gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G01010"}]
            modules, eigengenes, power_rows, traits, links = expression_wgcna.assemble(groups, str(results), targets)
            self.assertEqual(links, [])
            by_gene = {(row["study_id"], row["gene_id"]): row for row in modules}
            self.assertEqual(by_gene[("melnyk2018", "AT1G01010")]["is_target"], "yes")
            self.assertEqual(by_gene[("melnyk2018", "AT1G01010")]["module"], "turquoise")
            self.assertEqual(by_gene[("melnyk2018", "AT1G01010")]["kME"], "0.8")
            self.assertEqual(by_gene[("melnyk2018", "AT2G00010")]["is_target"], "no")
            self.assertEqual(power_rows[0]["power"], "6")
            self.assertEqual(power_rows[1]["power"], "")
            self.assertEqual(power_rows[1]["power_note"], "fewer than 15 samples")
            self.assertEqual(traits[0]["correlation"], "0.5")
            self.assertEqual(eigengenes[0]["eigengene"], "0.2")
            html = expression_wgcna.render(groups, modules, power_rows, traits, targets, [{"study_id": "melnyk2018", "citation": "Melnyk 2018"}])
            self.assertIn("Melnyk 2018 \\u00b7 Ath", html)
            self.assertIn("<td>Ath</td>", html)
            self.assertIn('current.label + " · "', html)
            self.assertIn("fewer than 15 samples", html)
            self.assertIn("WOX4", html)
            self.assertIn("turquoise", html)
            self.assertIn("0.500", html)
            self.assertIn("signed adjacency", html)
            self.assertIn('id="wgcna-net"', html)
            self.assertIn("The Spearman neighborhood stays on the Spearman page.", html)
            self.assertIn(expression_wgcna.WAIT_NOTE, html)
            self.assertIn('href="wgcna.html" aria-current="page"', html)
            self.assertIn('href="network.html"', html)
            self.assertIn('href="expression_qc.html"', html)
            out = root / "out"
            argv = sys.argv
            common.write_tsv(root / "groups.tsv", groups, expression_wgcna.GROUP_FIELDS)
            common.write_tsv(root / "targets.tsv", targets, ("gene", "species_id", "locus_id"))
            common.write_tsv(root / "plan.tsv", [{"study_id": "melnyk2018", "citation": "Melnyk 2018"}], ("study_id", "citation"))
            sys.argv = [
                "expression_wgcna.py",
                "assemble",
                "--groups",
                str(root / "groups.tsv"),
                "--results",
                str(results),
                "--targets",
                str(root / "targets.tsv"),
                "--plan",
                str(root / "plan.tsv"),
                "--out-dir",
                str(out),
                "--report-dir",
                str(report),
            ]
            try:
                expression_wgcna.main()
            finally:
                sys.argv = argv
            written = common.read_tsv(out / "wgcna_modules.tsv")
            self.assertEqual(written[0]["is_target"], "yes")
            self.assertEqual(list(common.read_tsv(out / "wgcna_power.tsv")[0]), list(expression_wgcna.POWER_FIELDS))
            self.assertIn('href="wgcna.html"', (report / "index.html").read_text())
            self.assertIn("WOX4", (report / "wgcna.html").read_text())

    def test_a_ready_group_without_a_result_is_an_error(self) -> None:
        groups = [
            {"study_id": "melnyk2018", "species_id": "Ath", "n_samples": "15", "min_samples": "15", "n_genes": "4", "status": "run", "reason": ""},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit):
                expression_wgcna.assemble(groups, tmp, [])

    def test_module_edges_use_signed_adjacency_and_skip_grey(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            samples = [f"s{i}" for i in range(6)]
            rows = []
            for gene, base in (("HUB1", 10), ("HUB2", 10), ("LONE", 3), ("GREY1", 1)):
                row = {"gene_id": gene}
                for index, sample in enumerate(samples):
                    if gene == "LONE":
                        row[sample] = base + (index % 2)
                    elif gene == "GREY1":
                        row[sample] = base + index
                    else:
                        row[sample] = base * (index + 1)
                rows.append(row)
            common.write_tsv(directory / "matrix.tsv", rows, ["gene_id", *samples])
            membership = [
                {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "HUB1", "module": "turquoise", "kME": "0.9", "is_target": "yes"},
                {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "HUB2", "module": "turquoise", "kME": "0.8", "is_target": "no"},
                {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "LONE", "module": "turquoise", "kME": "0.1", "is_target": "no"},
                {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": "GREY1", "module": "grey", "kME": "0.2", "is_target": "yes"},
            ]
            links = expression_wgcna.module_edges(directory, membership, "6")
            pairs = {(row["gene_a"], row["gene_b"]) for row in links}
            self.assertIn(("HUB1", "HUB2"), pairs)
            self.assertTrue(all(row["module"] == "turquoise" for row in links))
            self.assertNotIn("grey", {row["module"] for row in links})
            self.assertNotIn("GREY1", {gene for row in links for gene in (row["gene_a"], row["gene_b"])})

    def test_r_script_uses_the_same_wait_sentence(self) -> None:
        text = (ROOT / "bin" / "expression_wgcna.R").read_text()
        self.assertIn(expression_wgcna.WAIT_NOTE, text)
        self.assertIn(expression_wgcna.ONE_CLASS_NOTE, text)
        self.assertIn("pickSoftThreshold", text)
        self.assertIn("dendrogram_leaves.tsv", text)
        self.assertIn("unmergedColors", text)

    def test_dendrogram_and_tree_cut_colors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            group = Path(tmp) / "melnyk2018__Ath"
            group.mkdir()
            common.write_tsv(
                group / "meta.tsv",
                [{"study_id": "melnyk2018", "species_id": "Ath", "n_samples": "16", "n_genes": "4"}],
                ("study_id", "species_id", "n_samples", "n_genes"),
            )
            common.write_tsv(
                group / "dendrogram.tsv",
                [
                    {"block": "1", "step": "1", "left": "-1", "right": "-2", "height": "0.1"},
                    {"block": "1", "step": "2", "left": "-3", "right": "-4", "height": "0.2"},
                    {"block": "1", "step": "3", "left": "1", "right": "2", "height": "0.9"},
                ],
                ("block", "step", "left", "right", "height"),
            )
            leaves = []
            for leaf, (dyn, mer, hexd, hexm) in enumerate(
                [("turquoise", "turquoise", "#40E0D0", "#40E0D0"), ("blue", "turquoise", "#0000FF", "#40E0D0"),
                 ("brown", "brown", "#A52A2A", "#A52A2A"), ("grey", "grey", "#BEBEBE", "#BEBEBE")],
                start=1,
            ):
                leaves.append({"block": "1", "leaf": str(leaf), "gene_id": f"G{leaf}", "position": str(leaf),
                               "dynamic": dyn, "merged": mer, "dynamic_hex": hexd, "merged_hex": hexm})
            common.write_tsv(group / "dendrogram_leaves.tsv", leaves,
                             ("block", "leaf", "gene_id", "position", "dynamic", "merged", "dynamic_hex", "merged_hex"))
            dendros = expression_wgcna.load_dendrograms(tmp)
        block = dendros[("melnyk2018", "Ath")][0]
        svg = expression_wgcna.dendrogram_svg(block)
        import re as _re
        path = _re.search(r'<path d="([^"]*)"', svg).group(1)
        self.assertEqual(path.count("M"), 3)
        self.assertIn("Dynamic Tree Cut", svg)
        self.assertIn("Merged dynamic", svg)
        # Merged bar joins leaves 1-2 into one turquoise run; dynamic keeps them apart.
        self.assertIn("<title>turquoise: 2 genes</title>", svg)
        self.assertIn("<title>blue: 1 genes</title>", svg)
        groups = [{"study_id": "melnyk2018", "species_id": "Ath", "n_samples": "16", "min_samples": "15",
                   "n_genes": "4", "status": "run", "reason": ""}]
        html = expression_wgcna._dendrogram_html(groups, dendros, {})
        self.assertIn("Gene dendrogram and module colors", html)
        self.assertIn("Dynamic Tree Cut found 3 modules", html)
        self.assertIn("left 2.", html)
        waiting = expression_wgcna._dendrogram_html(groups, {}, {})
        self.assertIn("written on the next WGCNA run", waiting)

    def test_annotations_go_enrichment_and_eigengene_profile(self) -> None:
        from gff_genes import gene_annotations_from_gff

        gff_text = (
            "NC_003070.9\tRefSeq\tgene\t1\t100\t.\t+\t.\tID=gene-AT1G01010;gene=NAC001;locus_tag=AT1G01010\n"
            "NC_003070.9\tRefSeq\tCDS\t1\t100\t.\t+\t0\tID=cds-1;Parent=gene-AT1G01010;locus_tag=AT1G01010;"
            "product=NAC domain protein;go_process=auxin-activated signaling pathway|0009734||IBA\n"
            "NC_003070.9\tRefSeq\tgene\t200\t300\t.\t+\t.\tID=gene-AT1G01020;locus_tag=AT1G01020;description=auxin response factor;"
            "go_process=auxin-activated signaling pathway|0009734||IBA\n"
            "NC_003070.9\tRefSeq\tgene\t400\t500\t.\t+\t.\tID=gene-AT1G01030;locus_tag=AT1G01030;Note=cell wall peroxidase;Ontology_term=GO:0004601\n"
            "NC_003070.9\tRefSeq\tgene\t600\t700\t.\t+\t.\tID=gene-AT1G01040;locus_tag=AT1G01040;Note=ribosomal protein;Ontology_term=GO:0003735\n"
            "NC_003070.9\tRefSeq\tgene\t800\t900\t.\t+\t.\tID=gene-AT1G01050;locus_tag=AT1G01050;Note=ribosomal protein 2;Ontology_term=GO:0003735\n"
            "NC_003070.9\tRefSeq\tgene\t1000\t1100\t.\t+\t.\tID=gene-AT1G01060;locus_tag=AT1G01060;Note=ribosomal protein 3;Ontology_term=GO:0003735\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            gff = Path(tmp) / "Ath.gff3"
            gff.write_text(gff_text)
            ann = {"Ath": gene_annotations_from_gff(gff)}
        self.assertEqual(ann["Ath"]["AT1G01010"]["symbol"], "NAC001")
        self.assertEqual(ann["Ath"]["AT1G01010"]["description"], "NAC domain protein")
        self.assertEqual(ann["Ath"]["AT1G01010"]["go_terms"]["GO:0009734"], "auxin-activated signaling pathway")
        modules = [
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G01010", "module": "turquoise", "kME": "0.95", "is_target": "yes"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G01020", "module": "turquoise", "kME": "0.88", "is_target": "no"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G01030", "module": "blue", "kME": "0.80", "is_target": "no"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G01040", "module": "blue", "kME": "0.75", "is_target": "no"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G01050", "module": "blue", "kME": "0.70", "is_target": "no"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G01060", "module": "blue", "kME": "0.65", "is_target": "no"},
        ]
        enrichment = expression_wgcna.enrichment_from(modules, ann)
        self.assertEqual(len(enrichment), 2)
        turq = next(r for r in enrichment if r["module"] == "turquoise")
        self.assertEqual(turq["go_id"], "GO:0009734")
        self.assertEqual(turq["term"], "auxin-activated signaling pathway")
        self.assertAlmostEqual(float(turq["fold_enrichment"]), 3.0)
        self.assertAlmostEqual(float(turq["pvalue"]), 1.0 / 15.0, places=5)
        samples = [
            {"sample": "r1", "control_class": "homograft", "sampled_side": "scion", "time_value": "6", "time_unit": "HAG"},
            {"sample": "r2", "control_class": "homograft", "sampled_side": "scion", "time_value": "24", "time_unit": "HAG"},
        ]
        eigengenes = [
            {"study_id": "s1", "species_id": "Ath", "sample": "r1", "module": "turquoise", "eigengene": "-0.4"},
            {"study_id": "s1", "species_id": "Ath", "sample": "r2", "module": "turquoise", "eigengene": "0.6"},
        ]
        groups = [{"study_id": "s1", "species_id": "Ath", "n_samples": "16", "min_samples": "15", "n_genes": "6", "status": "run", "reason": ""}]
        power = [{"study_id": "s1", "species_id": "Ath", "power": "6", "power_note": ""}]
        traits = [{"study_id": "s1", "species_id": "Ath", "module": "turquoise", "control_class": "homograft", "correlation": "0.82", "pvalue": "0.001", "n_samples": "16", "note": ""}]
        html = expression_wgcna.render(
            groups, modules, power, traits,
            [{"gene": "NAC001", "species_id": "Ath", "locus_id": "AT1G01010"}],
            [{"study_id": "s1", "citation": "Study 1"}],
            eigengenes=eigengenes, samples=samples, annotations=ann, enrichment=enrichment,
        )
        self.assertIn("Module overview", html)
        self.assertIn("arbitrary color names", html)
        self.assertIn("auxin-activated signaling pathway", html)
        self.assertIn('id="wgcna-eig"', html)
        self.assertIn('id="wgcna-cy"', html)
        self.assertIn("cytoscape@3.30.4", html)
        self.assertIn("wgcna-graphml", html)
        self.assertIn("+0.82", html)

    def _result(self, directory: Path, study_id: str, species_id: str, traits: list[dict]) -> None:
        directory.mkdir(parents=True)
        common.write_tsv(
            directory / "meta.tsv",
            [{"study_id": study_id, "species_id": species_id, "n_samples": "15", "n_genes": "4"}],
            ("study_id", "species_id", "n_samples", "n_genes"),
        )
        common.write_tsv(
            directory / "membership.tsv",
            [
                {"gene_id": "AT1G01010", "module": "turquoise", "kME": "0.8"},
                {"gene_id": "AT2G00010", "module": "blue", "kME": "0.2"},
            ],
            ("gene_id", "module", "kME"),
        )
        common.write_tsv(
            directory / "eigengenes.tsv",
            [{"sample": "ath01", "module": "turquoise", "eigengene": "0.2"}],
            ("sample", "module", "eigengene"),
        )
        common.write_tsv(
            directory / "power.tsv",
            [{
                "n_samples": "15",
                "n_genes": "4",
                "power": "6",
                "scale_free_r2": "0.82",
                "mean_connectivity": "3.1",
                "power_note": "smallest power with signed scale-free R^2 at least 0.80",
            }],
            ("n_samples", "n_genes", "power", "scale_free_r2", "mean_connectivity", "power_note"),
        )
        common.write_tsv(
            directory / "traits.tsv",
            traits,
            ("module", "control_class", "correlation", "pvalue", "n_samples", "note"),
        )


class TimeCourseTest(unittest.TestCase):
    def test_hours_accept_a_clock_time_and_reject_a_range(self) -> None:
        self.assertEqual(expression_timecourse.to_hours("1", "day"), 24.0)
        self.assertEqual(expression_timecourse.to_hours("48", "HAG"), 48.0)
        self.assertEqual(expression_timecourse.to_hours("2", "DAG"), 48.0)
        self.assertIsNone(expression_timecourse.to_hours("6-240", "HAG"))
        self.assertIsNone(expression_timecourse.to_hours("24", ""))

    def test_fill_in_stays_between_neighbors_and_out_of_the_correlation(self) -> None:
        measured = [(48.0, 0.0), (72.0, 1.0)]
        self.assertIsNone(expression_timecourse.interpolated_z(measured, 24, 48))
        self.assertIsNone(expression_timecourse.interpolated_z(measured, 120, 48))
        self.assertAlmostEqual(expression_timecourse.interpolated_z(measured, 60, 48), 0.5)
        self.assertIsNone(expression_timecourse.interpolated_z([(6.0, 0.0), (120.0, 1.0)], 48, 48))

        def sample(name, study, species, control, hour, unit="HAG", scion="", rootstock=""):
            return {
                "sample": name,
                "study_id": study,
                "species_id": species,
                "condition": control,
                "time_value": hour,
                "time_unit": unit,
                "sampled_side": "both",
                "scion": scion,
                "rootstock": rootstock,
            }

        ath = ("Arabidopsis thaliana", "Arabidopsis thaliana")
        sly = ("Solanum lycopersicum", "Solanum lycopersicum")
        sheet = [
            sample("a24a", "melnyk2018", "Ath", "homograft", "24", scion=ath[0], rootstock=ath[1]),
            sample("a24b", "melnyk2018", "Ath", "homograft", "24", scion=ath[0], rootstock=ath[1]),
            sample("a48", "melnyk2018", "Ath", "homograft", "48", scion=ath[0], rootstock=ath[1]),
            sample("a72", "melnyk2018", "Ath", "homograft", "72", scion=ath[0], rootstock=ath[1]),
            sample("a240", "melnyk2018", "Ath", "homograft", "240", scion=ath[0], rootstock=ath[1]),
            sample("wound", "melnyk2018", "Ath", "wound", "48", scion=ath[0], rootstock=ath[1]),
            sample("s24", "tomato_timecourse", "Sly", "homograft", "24", scion=sly[0], rootstock=sly[1]),
            sample("s36", "tomato_timecourse", "Sly", "homograft", "36", scion=sly[0], rootstock=sly[1]),
            sample("s48", "tomato_timecourse", "Sly", "homograft", "48", scion=sly[0], rootstock=sly[1]),
            sample("s72", "tomato_timecourse", "Sly", "homograft", "72", scion=sly[0], rootstock=sly[1]),
            sample("s120", "tomato_timecourse", "Sly", "homograft", "120", scion=sly[0], rootstock=sly[1]),
        ]
        counts = {
            "AT1G46480": {
                "a24a": 100.0, "a24b": 300.0, "a48": 400.0, "a72": 800.0, "a240": 50.0, "wound": 10.0,
                "s24": 0.0, "s36": 0.0, "s48": 0.0, "s72": 0.0, "s120": 0.0,
            },
            "SOLYC04G078650": {
                "a24a": 0.0, "a24b": 0.0, "a48": 0.0, "a72": 0.0, "a240": 0.0, "wound": 0.0,
                "s24": 80.0, "s36": 200.0, "s48": 500.0, "s72": 900.0, "s120": 40.0,
            },
            "LIB": {name: 1_000_000.0 for name in (
                "a24a", "a24b", "a48", "a72", "a240", "wound", "s24", "s36", "s48", "s72", "s120"
            )},
        }
        samples = [row["sample"] for row in sheet]
        targets = [
            {"Orthogroup": "OG0001842", "gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G46480"},
            {"Orthogroup": "OG0001842", "gene": "WOX4", "species_id": "Sly", "locus_id": "Solyc04g078650"},
        ]
        series = expression_timecourse.profiles_from(counts, samples, sheet, targets)
        ath = next(item for item in series if item["species"] == "Ath" and item["control"] == "homograft")
        day = next(point for point in ath["points"] if point["hour"] == 24)
        self.assertEqual(day["n"], 2)
        rows = expression_timecourse.comparisons_from(series, 48, 3)
        self.assertEqual(len(rows), 1)
        pair = rows[0]
        self.assertEqual(pair["shared"], [24.0, 48.0, 72.0])
        self.assertEqual(pair["filled_a"], [36.0])
        self.assertEqual(pair["filled_b"], [])
        self.assertNotIn(240.0, pair["filled_b"])
        self.assertNotIn(120.0, pair["filled_a"])
        self.assertGreater(pair["spearman"], 0)
        plan = [
            {"study_id": "melnyk2018", "citation": "Melnyk et al. 2018"},
            {"study_id": "tomato_timecourse", "citation": "Tomato graft-formation time course"},
        ]
        html = expression_timecourse.render(series, rows, plan, 48, 3)
        self.assertIn("Arabidopsis thaliana self-graft", html)
        self.assertIn("Solanum lycopersicum self-graft", html)
        self.assertIn("Melnyk et al. 2018", html)
        self.assertIn("not in the correlation", html)
        self.assertIn('href="timecourse.html" aria-current="page"', html)
        self.assertIn(">Time courses</a>", html)
        self.assertLess(html.index(">Expression</a>"), html.index(">Time courses</a>"))
        self.assertLess(html.index(">Time courses</a>"), html.index(">Spearman</a>"))
        empty = expression_timecourse.render([], [], [], 48, 3)
        self.assertIn("time_value and time_unit", empty)

    def test_single_species_profiles_render_without_a_second_species(self) -> None:
        ath = ("Arabidopsis thaliana", "Arabidopsis thaliana")
        sheet = [
            {"sample": "i0", "study_id": "melnyk2018", "species_id": "Ath", "control_class": "intact",
             "sampled_side": "both", "time_value": "0", "time_unit": "HAG", "scion": ath[0], "rootstock": ath[1]},
            {"sample": "g6t", "study_id": "melnyk2018", "species_id": "Ath", "control_class": "homograft",
             "sampled_side": "scion", "time_value": "6", "time_unit": "HAG", "scion": ath[0], "rootstock": ath[1]},
            {"sample": "g24t", "study_id": "melnyk2018", "species_id": "Ath", "control_class": "homograft",
             "sampled_side": "scion", "time_value": "24", "time_unit": "HAG", "scion": ath[0], "rootstock": ath[1]},
            {"sample": "g24b", "study_id": "melnyk2018", "species_id": "Ath", "control_class": "homograft",
             "sampled_side": "rootstock", "time_value": "24", "time_unit": "HAG", "scion": ath[0], "rootstock": ath[1]},
            {"sample": "g72b", "study_id": "melnyk2018", "species_id": "Ath", "control_class": "homograft",
             "sampled_side": "rootstock", "time_value": "72", "time_unit": "HAG", "scion": ath[0], "rootstock": ath[1]},
            {"sample": "z24", "study_id": "zhang2022", "species_id": "Ath", "control_class": "homograft",
             "sampled_side": "both", "time_value": "24", "time_unit": "HAG", "scion": ath[0], "rootstock": ath[1]},
        ]
        samples = [row["sample"] for row in sheet]
        counts = {
            "AT1G46480": {"i0": 50.0, "g6t": 150.0, "g24t": 600.0, "g24b": 100.0, "g72b": 250.0, "z24": 80.0},
            "LIB": {name: 1_000_000.0 for name in samples},
        }
        targets = [{"Orthogroup": "OG0001842", "gene": "WOX4", "species_id": "Ath", "locus_id": "AT1G46480"}]
        series = expression_timecourse.profiles_from(counts, samples, sheet, targets)
        rows = expression_timecourse.comparisons_from(series, 48, 3)
        self.assertEqual(rows, [])
        html = expression_timecourse.render(series, rows, [{"study_id": "melnyk2018", "citation": "Melnyk et al. 2018"}], 48, 3)
        self.assertIn("Single-species profiles", html)
        self.assertIn("Showing single-species mean log2(CPM + 1) profiles below", html)
        self.assertIn("OG0001842 · WOX4", html)
        self.assertIn("homograft · scion", html)
        self.assertIn("homograft · rootstock", html)
        self.assertIn('stroke-dasharray="5,3"', html)
        self.assertIn("<svg ", html)
        # zhang2022 only has 1 measured hour, so it is omitted from the time-course panels.
        self.assertNotIn("zhang2022", html)


if __name__ == "__main__":
    unittest.main()
