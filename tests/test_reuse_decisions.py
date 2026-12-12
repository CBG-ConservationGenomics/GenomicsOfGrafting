#!/usr/bin/env python3
"""Published steps are reused only when their inputs still match."""

from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import reuse_decisions as reuse  # noqa: E402


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def _result(outdir: Path, name: str, species: list[str], *, marker: bool = True, complete: bool = True) -> Path:
    result = outdir / "03_orthofinder" / "OrthoFinder" / name
    header = "Orthogroup\t" + "\t".join(f"{sid}.clean.faa" for sid in species) + "\n"
    _write(result / "Orthogroups" / "Orthogroups.tsv", header + "OG0001\tgene\n")
    (result / "MultipleSequenceAlignments").mkdir(parents=True, exist_ok=True)
    if complete:
        _write(result / "Species_Tree" / "SpeciesTree_rooted.txt", "(Ath,Sly);\n")
    if marker:
        _write(result / ".species_ids_short", "short\n")
    return result


def _busco(outdir: Path, species_id: str, verdict: str) -> None:
    _write(outdir / "02b_busco" / species_id / f"{species_id}.busco_status.txt", verdict + "\n")


def _stamp(path: Path, source: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    reuse.write_stamp(source, path)


class ReuseDecisionTest(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = Path(self.id().replace(".", "_"))
        # unittest runs from the repo when invoked as a module; keep temps under the test file's parent via TemporaryDirectory
        import tempfile
        self._hold = tempfile.TemporaryDirectory()
        self.root = Path(self._hold.name)
        self.genes = self.root / "genes.txt"
        self.matrix = self.root / "graft.tsv"
        _write(self.genes, "WOX4\tArabidopsis thaliana\n")
        _write(self.matrix, "Rootstock\tScion\tsuccess\nAth\tSly\tTRUE\n")
        self.outdir = self.root / "out"

    def tearDown(self) -> None:
        self._hold.cleanup()

    def plan(self, **overrides):
        args = dict(
            reuse_outputs=True,
            reuse_downloads=True,
            reuse_proteome_qc=True,
            reuse_cds_qc=True,
            reuse_busco=True,
            run_busco=True,
            run_patterns=True,
        )
        args.update(overrides)
        return reuse.build_plan(
            self.outdir,
            ["Ath", "Sly"],
            self.genes,
            self.matrix,
            **args,
        )

    def _ready(self, species: list[str] | None = None) -> None:
        species = species or ["Ath", "Sly"]
        for sid in species:
            _busco(self.outdir, sid, "pass")
        result = _result(self.outdir, "Results_older", species)
        os.utime(result, (1_700_000_000, 1_700_000_000))
        newer = _result(self.outdir, "Results_A", species)
        os.utime(newer, (1_800_000_000, 1_800_000_000))
        _write(
            self.outdir / "05_selected_orthogroups" / "selected_orthogroups.tsv",
            "Orthogroup\tgenes_of_interest\nOG0001\tWOX4\n",
        )
        _stamp(self.outdir / reuse.GENE_STAMP, self.genes)
        _write(
            self.outdir / reuse.RANKING,
            "Orthogroup\tpriority_score\nOG0001\t1\n",
        )
        _stamp(self.outdir / reuse.GRAFT_STAMP, self.matrix)

    def test_newest_complete_result_wins_over_directory_order(self) -> None:
        self._ready()
        # Results_Z sorts after Results_A but is older.
        older = _result(self.outdir, "Results_Z", ["Ath", "Sly"])
        os.utime(older, (1_600_000_000, 1_600_000_000))
        plan = self.plan()
        self.assertTrue(plan["orthofinder_dir"].endswith("Results_A"))
        self.assertTrue(plan["orthofinder_current"])
        self.assertTrue(plan["selection_current"])
        self.assertTrue(plan["ranking_current"])

    def test_an_incomplete_newer_directory_is_not_the_result(self) -> None:
        for sid in ("Ath", "Sly"):
            _busco(self.outdir, sid, "pass")
        complete = _result(self.outdir, "Results_old", ["Ath", "Sly"])
        os.utime(complete, (1_700_000_000, 1_700_000_000))
        partial = self.outdir / "03_orthofinder" / "OrthoFinder" / "Results_new"
        _write(partial / "Orthogroups" / "Orthogroups.tsv", "Orthogroup\tAth.clean.faa\nOG1\tx\n")
        os.utime(partial, (1_900_000_000, 1_900_000_000))
        plan = self.plan()
        self.assertTrue(plan["orthofinder_dir"].endswith("Results_old"))

    def test_a_result_without_the_short_id_marker_is_not_current(self) -> None:
        for sid in ("Ath", "Sly"):
            _busco(self.outdir, sid, "pass")
        result = _result(self.outdir, "Results_Dec", ["Ath", "Sly"], marker=False)
        os.utime(result, (1_800_000_000, 1_800_000_000))
        _write(
            self.outdir / "05_selected_orthogroups" / "selected_orthogroups.tsv",
            "Orthogroup\tgenes_of_interest\nOG0001\tWOX4\n",
        )
        plan = self.plan()
        self.assertTrue(plan["orthofinder_dir"].endswith("Results_Dec"))
        self.assertFalse(plan["orthofinder_current"])
        self.assertFalse(plan["selection_current"])

    def test_missing_orthofinder_does_not_reuse_downstream(self) -> None:
        _write(
            self.outdir / "05_selected_orthogroups" / "selected_orthogroups.tsv",
            "Orthogroup\tgenes_of_interest\nOG0001\tWOX4\n",
        )
        _write(self.outdir / "11_curated" / "index.html", "<html></html>\n")
        plan = self.plan()
        self.assertIsNone(plan["orthofinder_dir"])
        self.assertFalse(plan["orthofinder_current"])
        self.assertFalse(plan["selection_current"])
        self.assertFalse(plan["ranking_current"])
        self.assertIn("not in the output directory", plan["orthofinder_reason"])

    def test_download_flag_cascades_to_qc_busco_and_orthofinder(self) -> None:
        self._ready()
        _write(self.outdir / "02_clean_proteomes" / "Ath.clean.faa", ">a\nM\n")
        plan = self.plan(reuse_downloads=False)
        self.assertFalse(plan["proteome_qc"])
        self.assertFalse(plan["cds_qc"])
        self.assertFalse(plan["busco"])
        self.assertIsNone(plan["orthofinder_dir"])
        self.assertFalse(plan["selection_current"])
        self.assertIn("Downloads are being fetched again", plan["early_reason"])

    def test_proteome_qc_flag_cascades_but_a_first_run_stays_quiet(self) -> None:
        plan = self.plan(reuse_proteome_qc=False)
        self.assertFalse(plan["proteome_qc"])
        self.assertFalse(plan["busco"])
        self.assertEqual(plan["early_reason"], "")

    def test_an_id_map_from_before_one_protein_per_gene_reruns_protein_qc(self) -> None:
        self._ready()
        _write(
            self.outdir / "02_clean_proteomes" / "Ath.id_map.tsv",
            "species_id\tgenus_species\toriginal_id\tgene_key\tnew_id\tlength\n",
        )
        plan = self.plan()
        self.assertFalse(plan["proteome_qc"])
        self.assertFalse(plan["cds_qc"])
        self.assertFalse(plan["busco"])
        self.assertIsNone(plan["orthofinder_dir"])
        self.assertFalse(plan["selection_current"])
        self.assertIn("one protein per gene", plan["early_reason"])

        _write(
            self.outdir / "02_clean_proteomes" / "Ath.id_map.tsv",
            "species_id\tgenus_species\toriginal_id\tgene_key\tgene_source\tnew_id\tlength\n",
        )
        plan = self.plan()
        self.assertTrue(plan["proteome_qc"])
        self.assertEqual(plan["early_reason"], "")

    def test_busco_flag_cascades_to_orthofinder(self) -> None:
        self._ready()
        plan = self.plan(reuse_busco=False)
        self.assertFalse(plan["busco"])
        self.assertIsNone(plan["orthofinder_dir"])
        self.assertIn("BUSCO is running again", plan["early_reason"])

    def test_species_list_change_reruns_orthofinder(self) -> None:
        self._ready(["Ath"])
        _busco(self.outdir, "Sly", "pass")
        plan = self.plan()
        self.assertIsNone(plan["orthofinder_dir"])
        self.assertIn("this run includes", plan["orthofinder_reason"])
        self.assertFalse(plan["selection_current"])

    def test_a_species_without_busco_does_not_reuse_orthofinder(self) -> None:
        self._ready(["Ath", "Sly"])
        (self.outdir / "02b_busco" / "Sly" / "Sly.busco_status.txt").unlink()
        plan = self.plan()
        self.assertIsNone(plan["orthofinder_dir"])
        self.assertIn("no BUSCO result", plan["orthofinder_reason"])

    def test_a_failed_busco_species_is_not_required_in_orthofinder(self) -> None:
        self._ready(["Ath"])
        _busco(self.outdir, "Sly", "fail")
        plan = self.plan()
        self.assertTrue(plan["orthofinder_current"])

    def test_missing_gene_stamp_reruns_selection(self) -> None:
        self._ready()
        (self.outdir / reuse.GENE_STAMP).unlink()
        plan = self.plan()
        self.assertTrue(plan["orthofinder_current"])
        self.assertFalse(plan["selection_current"])
        self.assertFalse(plan["candidate_cds_current"])
        self.assertFalse(plan["ranking_current"])
        self.assertIn("no record of the gene list", plan["selection_reason"])

    def test_changed_gene_list_reruns_selection(self) -> None:
        self._ready()
        self.genes.write_text("PXY\tArabidopsis thaliana\n")
        plan = self.plan()
        self.assertFalse(plan["selection_current"])
        self.assertIn("gene list changed", plan["selection_reason"])

    def test_candidate_check_follows_selection_and_cds(self) -> None:
        self._ready()
        _write(self.outdir / reuse.CANDIDATE_SUMMARY, "pass\n")
        _write(self.outdir / "02_clean_cds" / "Ath.cds_qc_report.tsv", "n_cds_kept\n1\n")
        matched = self.plan()
        self.assertTrue(matched["candidate_cds_current"])
        rerun = self.plan(reuse_cds_qc=False)
        self.assertFalse(rerun["candidate_cds_current"])
        self.assertFalse(rerun["codon_current"])
        self.assertIn("candidate CDS check", rerun["candidate_reason"])

    def test_changed_graft_table_reruns_ranking(self) -> None:
        self._ready()
        self.matrix.write_text("Rootstock\tScion\tsuccess\nAth\tNbe\tFALSE\n")
        plan = self.plan()
        self.assertTrue(plan["selection_current"])
        self.assertFalse(plan["ranking_current"])
        self.assertIn("graft table changed", plan["ranking_reason"])
        self.assertIn("handoff", plan["ranking_reason"])

    def test_missing_graft_stamp_reruns_ranking(self) -> None:
        self._ready()
        (self.outdir / reuse.GRAFT_STAMP).unlink()
        plan = self.plan()
        self.assertFalse(plan["ranking_current"])
        self.assertIn("no record of the graft table", plan["ranking_reason"])

    def test_ranking_superset_is_not_reused(self) -> None:
        self._ready()
        _write(
            self.outdir / reuse.RANKING,
            "Orthogroup\tpriority_score\nOG0001\t1\nOG0002\t0\n",
        )
        plan = self.plan()
        self.assertFalse(plan["ranking_current"])
        self.assertIn("different set of orthogroups", plan["ranking_reason"])

    def test_missing_selected_table_is_not_a_match(self) -> None:
        self.assertFalse(reuse.same_orthogroups({"OG0001"}, None))
        self.assertFalse(reuse.same_orthogroups({"OG0001", "OG0002"}, {"OG0001"}))
        self.assertIsNone(reuse.orthogroup_ids(self.outdir / "missing.tsv"))

    def test_reuse_outputs_false_is_quiet(self) -> None:
        self._ready()
        plan = self.plan(reuse_outputs=False)
        self.assertFalse(plan["proteome_qc"])
        self.assertFalse(plan["orthofinder_current"])
        self.assertEqual(plan["early_reason"], "")
        self.assertEqual(plan["orthofinder_reason"], "")


if __name__ == "__main__":
    unittest.main()
