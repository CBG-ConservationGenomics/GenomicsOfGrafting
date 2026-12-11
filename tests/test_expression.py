#!/usr/bin/env python3
"""Catalog, study plan, and the three expression analyses."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import expression_common as common  # noqa: E402
import expression_de  # noqa: E402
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
import expression_wgcna  # noqa: E402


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
        self.assertEqual(resumed[:10], fresh[:10])
        self.assertEqual(
            fresh[:10],
            ["curl", "-4", "-L", "--fail", "--retry", "3", "--retry-delay", "5", "--connect-timeout", "20"],
        )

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
        self.assertIn('href="expression_qc.html"', html)
        self.assertIn('href="network.html"', html)


class ReadQcPageTest(unittest.TestCase):
    def test_wrapper_points_at_the_multiqc_report(self) -> None:
        html = expression_qc_page.render(expression_qc_page.LOCAL_IFRAME)
        self.assertIn('src="multiqc_report.html"', html)
        self.assertIn('href="expression_qc.html" aria-current="page"', html)
        self.assertIn('href="expression.html"', html)
        self.assertNotIn("percent_mapped", html)
        curated = expression_qc_page.render(expression_qc_page.CURATED_IFRAME)
        self.assertIn('src="../12_expression/multiqc_report.html"', curated)

    def test_report_copy_adds_the_qc_link(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "11_curated"
            report.mkdir()
            (report / "index.html").write_text(
                '<nav class="nav" aria-label="Summary pages"><a href="index.html">Families</a></nav>'
            )
            out = root / "expression_qc.html"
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
            self.assertIn('src="../12_expression/multiqc_report.html"', copied)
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
        self.assertIn(">Neighborhood</option>", html)
        self.assertIn('id="limit"', html)

    def test_empty_tables_still_render(self) -> None:
        html = expression_network_view.render([], [], [], [])
        self.assertIn("No coexpression edges were written", html)
        self.assertEqual(_network_payload(html)["studies"], [])

    def test_report_copy_adds_the_network_link(self) -> None:
        edges, modules, targets, plan = self._rows()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "11_curated"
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
            report = root / "11_curated"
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
            self.assertIn("Melnyk 2018", html)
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


if __name__ == "__main__":
    unittest.main()
