import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import expression_common as common  # noqa: E402
import expression_wgcna_compare as cmp  # noqa: E402


def _signal(seed: int, n: int) -> list[float]:
    return [math.sin(seed * 1.7 + i * 0.9) * 2.0 + 5.0 for i in range(n)]


def _write_dataset(root: Path, study: str, species: str, genes: dict[str, tuple[str, int]], n: int = 16) -> None:
    folder = root / "groups" / f"{study}__{species}"
    folder.mkdir(parents=True)
    samples = [f"{species}_s{i}" for i in range(n)]
    rows = []
    for idx, (gene, (_module, seed)) in enumerate(sorted(genes.items())):
        base = _signal(seed, n)
        row = {"gene_id": gene}
        for j, sample in enumerate(samples):
            row[sample] = f"{base[j] + 0.05 * math.cos(idx + j):.5f}"
        rows.append(row)
    common.write_tsv(folder / "matrix.tsv", rows, ["gene_id", *samples])
    common.write_tsv(
        folder / "samples.tsv",
        [{"sample": s, "control_class": "heterograft" if i % 2 else "homograft"} for i, s in enumerate(samples)],
        ("sample", "control_class"),
    )
    common.write_tsv(
        folder / "meta.tsv",
        [{"study_id": study, "species_id": species, "n_samples": str(n), "n_genes": str(len(genes))}],
        ("study_id", "species_id", "n_samples", "n_genes"),
    )


class WgcnaCompareTest(unittest.TestCase):
    def test_orthogroup_overlap_candidates_panels_and_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 40 single-copy orthogroups: OG00-19 module "A" in Ath / "turquoise" in Sly; OG20-39 "B" / "blue".
            # OG40 is multicopy in Sly with paralogs split across modules. OG41 has no Sly gene (absent).
            ath, sly = {}, {}
            og_rows = []
            for i in range(40):
                og = f"OG{i:07d}"
                mod_a, mod_s, seed = ("brown", "turquoise", 1) if i < 20 else ("yellow", "blue", 2)
                ath[f"AT{i}G0"] = (mod_a, seed)
                sly[f"Solyc{i}g0"] = (mod_s, seed)
                og_rows.append(f"{og}\tAth|Arabidopsis_thaliana|AT{i}G0.1\tSly|Solanum_lycopersicum|Solyc{i}g0.1")
            ath["AT40G0"] = ("brown", 1)
            sly["Solyc40g0"] = ("turquoise", 1)
            sly["Solyc40g1"] = ("blue", 2)
            og_rows.append(
                "OG0000040\tAth|Arabidopsis_thaliana|AT40G0.1\t"
                "Sly|Solanum_lycopersicum|Solyc40g0.1, Sly|Solanum_lycopersicum|Solyc40g1.1"
            )
            ath["AT41G0"] = ("brown", 1)
            og_rows.append("OG0000041\tAth|Arabidopsis_thaliana|AT41G0.1\t")
            ath["XM_999.1.1"] = ("grey", 3)  # transcript-like unmatched id
            (root / "Orthogroups.tsv").write_text(
                "Orthogroup\tAth.clean\tSly.clean\n" + "\n".join(og_rows) + "\n"
            )
            _write_dataset(root, "melnyk2018", "Ath", ath)
            _write_dataset(root, "tomato_tc", "Sly", sly)
            modules = []
            for study, species, genes in (("melnyk2018", "Ath", ath), ("tomato_tc", "Sly", sly)):
                for gene, (module, _seed) in sorted(genes.items()):
                    modules.append(
                        {"study_id": study, "species_id": species, "gene_id": gene, "module": module,
                         "kME": "0.9" if module != "grey" else "0.1",
                         "is_target": "yes" if gene in ("AT40G0", "Solyc40g0", "Solyc40g1") else "no"}
                    )
            common.write_tsv(root / "modules.tsv", modules, ("study_id", "species_id", "gene_id", "module", "kME", "is_target"))
            common.write_tsv(
                root / "groups.tsv",
                [
                    {"study_id": "melnyk2018", "species_id": "Ath", "n_samples": "16", "min_samples": "15", "n_genes": "43", "status": "run", "reason": ""},
                    {"study_id": "tomato_tc", "species_id": "Sly", "n_samples": "16", "min_samples": "15", "n_genes": "42", "status": "run", "reason": ""},
                ],
                ("study_id", "species_id", "n_samples", "min_samples", "n_genes", "status", "reason"),
            )
            common.write_tsv(
                root / "power.tsv",
                [
                    {"study_id": "melnyk2018", "species_id": "Ath", "n_samples": "16", "n_genes": "43", "power": "6", "scale_free_r2": "0.85", "mean_connectivity": "3", "power_note": ""},
                    {"study_id": "tomato_tc", "species_id": "Sly", "n_samples": "16", "n_genes": "42", "power": "8", "scale_free_r2": "0.82", "mean_connectivity": "3", "power_note": ""},
                ],
                ("study_id", "species_id", "n_samples", "n_genes", "power", "scale_free_r2", "mean_connectivity", "power_note"),
            )
            common.write_tsv(
                root / "targets.tsv",
                [{"Orthogroup": "OG0000040", "gene": "DOF5.6", "species_id": "Ath", "binomial": "", "locus_id": "AT40G0", "protein_id": "AT40G0.1", "sequence_id": ""}],
                common.TARGET_FIELDS,
            )
            out = root / "out"
            argv = [
                "expression_wgcna_compare.py", "prepare",
                "--modules", str(root / "modules.tsv"),
                "--groups", str(root / "groups.tsv"),
                "--power", str(root / "power.tsv"),
                "--matrices", str(root / "groups"),
                "--targets", str(root / "targets.tsv"),
                "--orthogroups", str(root / "Orthogroups.tsv"),
                "--out-dir", str(out),
            ]
            old = sys.argv
            sys.argv = argv
            try:
                cmp.main()
            finally:
                sys.argv = old

            datasets = {r["dataset"]: r for r in common.read_tsv(out / cmp.OUTPUTS["datasets"])}
            self.assertEqual(datasets["melnyk2018:Ath"]["genes_in_orthogroups"], "42")
            self.assertEqual(datasets["melnyk2018:Ath"]["transcript_like_ids"], "1")

            pair = common.read_tsv(out / cmp.OUTPUTS["pairs"])[0]
            self.assertEqual(pair["relation"], "cross-species")
            self.assertEqual(pair["shared_universe"], "41")
            self.assertEqual(pair["shared_single_copy"], "40")
            self.assertEqual(pair["paralog_split_b"], "1")
            self.assertEqual(pair["absent_in_b"], "1")

            overlap = {(r["module_a"], r["module_b"]): r for r in common.read_tsv(out / cmp.OUTPUTS["overlap"])}
            self.assertEqual(overlap[("brown", "turquoise")]["significant"], "yes")
            self.assertEqual(overlap[("brown", "turquoise")]["shared"], "21")
            self.assertEqual(overlap[("brown", "blue")]["shared"], "1")
            self.assertEqual(overlap[("brown", "blue")]["significant"], "no")

            corr = {(r["dataset_a"], r["module_a"]): r for r in common.read_tsv(out / cmp.OUTPUTS["correspondence"])}
            self.assertEqual(corr[("melnyk2018:Ath", "brown")]["call"], "one_to_one")
            self.assertEqual(corr[("melnyk2018:Ath", "brown")]["best_partner"], "turquoise")

            cands = [r for r in common.read_tsv(out / cmp.OUTPUTS["candidates"]) if r["orthogroup"] == "OG0000040"]
            self.assertTrue(all(r["focal"] == "yes" for r in cands))
            sly_row = next(r for r in cands if r["species_id"] == "Sly")
            self.assertEqual(sly_row["paralog_divergence"], "yes")
            self.assertEqual(sly_row["copies_in_genome"], "2")
            self.assertIn("melnyk2018:Ath:brown ↔ tomato_tc:Sly:turquoise", sly_row["corresponding_modules"])

            panels = common.read_tsv(out / cmp.OUTPUTS["panels"])
            self.assertGreaterEqual(len(panels), 1)
            self.assertEqual(panels[0]["module_a"], "brown")
            nodes = common.read_tsv(out / cmp.OUTPUTS["panel_nodes"])
            p1 = [n for n in nodes if n["panel"] == "P1"]
            coords = {}
            for n in p1:
                coords.setdefault(n["orthogroup"], set()).add((n["x"], n["y"]))
            self.assertTrue(all(len(v) == 1 for v in coords.values()), "same coordinates in both datasets")
            missing = [n for n in p1 if n["orthogroup"] == "OG0000041" and n["dataset"] == "tomato_tc:Sly"]
            self.assertEqual(missing[0]["status"], "absent_from_genome")
            self.assertTrue(any(n["is_focal"] == "yes" and n["labelled"] == "yes" for n in p1))
            edges = common.read_tsv(out / cmp.OUTPUTS["panel_edges"])
            self.assertTrue(edges)

            plan = common.read_tsv(out / "preservation" / "preservation_plan.tsv")
            modes = {(r["ref_species"], r["test_species"], r["og_mode"]): r for r in plan}
            self.assertEqual(modes[("Ath", "Sly", "single_copy")]["n_shared_features"], "40")
            self.assertEqual(modes[("Ath", "Sly", "og_sum")]["n_shared_features"], "41")
            self.assertEqual(modes[("Ath", "Sly", "single_copy")]["skip_reason"], "")
            self.assertTrue((out / "preservation" / modes[("Ath", "Sly", "og_sum")]["ref_matrix"]).is_file())

            # Simulated modulePreservation output, then render.
            pres = []
            for mode, z in (("single_copy", "14.2"), ("og_sum", "1.5")):
                pres.append({
                    "ref_dataset": "melnyk2018", "ref_species": "Ath", "test_dataset": "tomato_tc", "test_species": "Sly",
                    "og_mode": mode, "module": "brown", "module_size": "21", "n_shared_features": "40",
                    "n_ref_samples": "16", "n_test_samples": "16", "z_summary": z, "z_density": "10",
                    "z_connectivity": "9", "median_rank": "1", "interpretation": "strong", "note": "",
                })
            common.write_tsv(out / cmp.OUTPUTS["preservation"], pres, list(pres[0]))
            traits = [
                {"study_id": "melnyk2018", "species_id": "Ath", "module": "brown", "control_class": "heterograft", "correlation": "0.6", "pvalue": "0.01", "n_samples": "16", "note": ""},
                {"study_id": "tomato_tc", "species_id": "Sly", "module": "turquoise", "control_class": "heterograft", "correlation": "-0.4", "pvalue": "0.1", "n_samples": "16", "note": ""},
            ]
            html = cmp.render(out, traits, [{"study_id": "melnyk2018", "citation": "Melnyk 2018"}])
            self.assertIn("Module overlap (main overview)", html)
            self.assertIn("Melnyk 2018 · Ath", html)
            self.assertIn("Aligned network panels", html)
            self.assertIn("stroke-dasharray", html)
            self.assertIn("Module preservation", html)
            self.assertIn("differs", html)
            self.assertIn("opposite sign", html)
            self.assertIn("DOF5.6", html)
            self.assertIn('href="wgcna_compare.html" aria-current="page"', html)

    def test_render_without_networks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            html = cmp.render(Path(tmp), [], [])
        self.assertIn("nothing to compare yet", html)


if __name__ == "__main__":
    unittest.main()
