import random
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import expression_common as common  # noqa: E402
import expression_regulation as reg  # noqa: E402

N_PAIRS = 60


def _genome_and_gff(root: Path, species: str, genes: list[str], rng: random.Random, names: dict[str, tuple[str, str]]) -> None:
    chrom = [rng.choice("ACGT") for _ in range(len(genes) * 2500 + 3000)]
    gff = ["##gff-version 3"]
    for i, gene in enumerate(genes):
        start = 2000 + i * 2500
        symbol, desc = names.get(gene, ("", ""))
        attrs = f"ID=gene-{gene};Name={symbol or gene};locus_tag={gene}"
        if desc:
            attrs += f";description={desc}"
        gff.append(f"Chr1\ttest\tgene\t{start}\t{start + 800}\t.\t+\t.\t{attrs}")
    (root / f"{species}.genome.fna").write_text(">Chr1\n" + "".join(chrom) + "\n")
    (root / f"{species}.gff3").write_text("\n".join(gff) + "\n")


class RegulationTest(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.root = root
        rng = random.Random(7)
        ath = [f"AT1G{i:05d}" for i in range(N_PAIRS)]
        sly = [f"Solyc01g{i:06d}" for i in range(N_PAIRS)]
        # WRKY40 (index 0) is named in Arabidopsis; its tomato ortholog only has a description.
        _genome_and_gff(root, "Ath", ath, rng, {ath[0]: ("WRKY40", "WRKY DNA-binding protein 40"), ath[1]: ("DOF5.6", "")})
        _genome_and_gff(root, "Sly", sly, rng, {sly[2]: ("", "probable WRKY transcription factor 70")})
        (root / "Orthogroups.tsv").write_text(
            "Orthogroup\tAth\tSly\n" + "".join(f"OG{i:07d}\t{a}\t{s}\n" for i, (a, s) in enumerate(zip(ath, sly)))
        )
        de = []
        for i, gene in enumerate(ath):
            if i < 25:
                lfc, q = 2.0 + i * 0.01, 1e-5
            elif i < 30:
                lfc, q = -1.5, 1e-4
            else:
                lfc, q = 0.05, 0.9
            de.append({"gene_id": gene, "locus_id": gene, "study_id": "s1", "species_id": "Ath",
                       "contrast": "incompatible_vs_compatible", "reference": "compatible_heterograft",
                       "condition": "incompatible_heterograft", "base_mean": f"{100 + i * 7}",
                       "log2_fold_change": f"{lfc}", "padj": f"{q}", "pvalue": f"{q}"})
        common.write_tsv(root / "de_all.tsv", de, ("gene_id", "locus_id", "study_id", "species_id", "contrast",
                                                    "reference", "condition", "base_mean", "log2_fold_change", "padj", "pvalue"))
        # Counts: Ath and Sly homografts, and three heterograft runs split into _Ath and _Sly partner columns.
        samples = []
        columns = {}
        for rep in range(3):
            columns[f"homoA{rep}"] = ("Ath", "homograft")
            columns[f"homoB{rep}"] = ("Sly", "homograft")
            columns[f"het{rep}_Ath"] = ("Ath", "incompatible_heterograft")
            columns[f"het{rep}_Sly"] = ("Sly", "incompatible_heterograft")
        for sample, (species, condition) in columns.items():
            samples.append({"sample": sample, "condition": condition, "study_id": "s1", "species_id": species,
                            "reference": "", "scion": "", "rootstock": ""})
        common.write_tsv(root / "samples.tsv", samples, ("sample", "condition", "study_id", "species_id", "reference", "scion", "rootstock"))
        rows = []
        for i in range(N_PAIRS):
            for gene, species in ((ath[i], "Ath"), (sly[i], "Sly")):
                row = {"gene_id": gene}
                for sample, (sp, condition) in columns.items():
                    if sp != species:
                        row[sample] = "0"
                        continue
                    base = 200.0
                    # Pairs 0-9: Ath copy 4x higher everywhere (cis). Pairs 10-19: higher only in homografts (trans).
                    if species == "Ath" and i < 10:
                        base *= 4
                    if species == "Ath" and 10 <= i < 20 and condition == "homograft":
                        base *= 4
                    row[sample] = f"{base * rng.uniform(0.9, 1.1):.0f}"
                rows.append(row)
        common.write_tsv(root / "counts.tsv", rows, ["gene_id", *columns])
        common.write_tsv(root / "targets.tsv", [{"Orthogroup": "OG0000001", "gene": "DOF5.6", "species_id": "Ath", "locus_id": ath[1]}],
                         common.TARGET_FIELDS)
        self.ath, self.sly = ath, sly

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _prepare(self) -> Path:
        out = self.root / "out"
        root = self.root
        argv = sys.argv
        sys.argv = [
            "expression_regulation.py", "prepare", "--de-all", str(root / "de_all.tsv"),
            "--counts", str(root / "counts.tsv"), "--samples", str(root / "samples.tsv"), "--targets", str(root / "targets.tsv"),
            "--genome", str(root / "Ath.genome.fna"), str(root / "Sly.genome.fna"),
            "--gff", str(root / "Ath.gff3"), str(root / "Sly.gff3"),
            "--orthogroups", str(root / "Orthogroups.tsv"), "--min-genes", "5", "--upstream", "500", "--out-dir", str(out),
        ]
        try:
            reg.main()
        finally:
            sys.argv = argv
        return out

    def test_prepare_sets_families_and_cistrans(self) -> None:
        out = self._prepare()
        sets = {r["set_id"]: r for r in common.read_tsv(out / "reg_sets.tsv")}
        up = sets["s1_Ath_incompatible_vs_compatible_up"]
        self.assertEqual(up["n_promoters"], "25")
        self.assertGreaterEqual(int(up["n_control"]), 5)
        control = (out / up["control"]).read_text()
        self.assertNotIn(f">{self.ath[0].lower()}", control.lower().replace("\n", " ").split(" ")[0])
        families = {(r["species_id"], r["gene_key"]): r for r in common.read_tsv(out / "families.tsv")}
        self.assertEqual(families[("Ath", common.locus_key(self.ath[0]))]["family"], "WRKY")
        self.assertEqual(families[("Sly", common.locus_key(self.sly[2]))]["source"], "annotation")
        self.assertTrue(families[("Sly", common.locus_key(self.sly[0]))]["source"].startswith("orthology"))
        self.assertEqual(families[("Ath", common.locus_key(self.ath[1]))]["family"], "Dof")
        ct = {r["gene_a"]: r for r in common.read_tsv(out / "regulation_cistrans.tsv")}
        self.assertEqual(len(ct), N_PAIRS)
        cis = ct[common.locus_key(self.ath[3])]
        self.assertEqual(cis["category"], "cis only")
        self.assertAlmostEqual(float(cis["cis_log2"]), 2.0, delta=0.3)
        trans = ct[common.locus_key(self.ath[12])]
        self.assertEqual(trans["category"], "trans only")
        self.assertAlmostEqual(float(trans["cis_log2"]), 0.0, delta=0.3)
        self.assertEqual(ct[common.locus_key(self.ath[40])]["category"], "conserved")
        self.assertEqual(ct[common.locus_key(self.ath[1])]["name"], "DOF5.6")
        self.assertIn(">p1__A", (out / "cistrans_promoters.fa").read_text())
        self.assertIn("MOTIF W-box W-box(WRKY)", (out / "known_elements.meme").read_text())

    def test_render_links_motif_to_tf_and_turnover(self) -> None:
        out = self._prepare()
        (out / "motifs.meme").write_text(
            (out / "known_elements.meme").read_text()
            + "MOTIF MA9999.1 WRKY40\nletter-probability matrix: alength= 4 w= 6 nsites= 50 E= 0\n"
            + " 0.01 0.01 0.01 0.97\n 0.01 0.01 0.01 0.97\n 0.01 0.01 0.97 0.01\n"
            + " 0.97 0.01 0.01 0.01\n 0.01 0.97 0.01 0.01\n 0.01 0.97 0.01 0.01\n"
        )
        (out / "sea").mkdir(exist_ok=True)
        (out / "sea" / "s1_Ath_incompatible_vs_compatible_up.tsv").write_text(
            "RANK\tDB\tID\tALT_ID\tCONSENSUS\tTP\tTP%\tFP\tFP%\tENR_RATIO\tSCORE_THR\tPVALUE\tLOG_PVALUE\tEVALUE\tLOG_EVALUE\tQVALUE\tLOG_QVALUE\n"
            "1\tmotifs.meme\tW-box\tW-box(WRKY)\tTTGACC\t18\t72.0\t40\t26.7\t2.7\t5\t1e-6\t-13.8\t4e-6\t-12\t2e-6\t-13\n"
            "2\tmotifs.meme\tMA9999.1\tWRKY40\tTTGACC\t15\t60.0\t30\t20.0\t3.0\t5\t1e-5\t-11\t4e-5\t-10\t3e-5\t-10\n"
            "# comment\n"
        )
        ct = common.read_tsv(out / "regulation_cistrans.tsv")
        fimo = ["motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value"]
        for row in ct:
            if row["scanned"] != "yes":
                continue
            if row["category"] == "cis only":
                fimo.append(f"W-box\tW-box\t{row['pair_id']}__A\t10\t15\t+\t12\t1e-5\t0.1")  # A is the higher ortholog
            fimo.append(f"G-box\tG-box\t{row['pair_id']}__A\t40\t45\t+\t12\t1e-5\t0.1")
            fimo.append(f"G-box\tG-box\t{row['pair_id']}__B\t40\t45\t+\t12\t1e-5\t0.1")
        (out / "fimo.tsv").write_text("\n".join(fimo) + "\n")
        html, tables = reg.render(out, common.read_tsv(self.root / "de_all.tsv"), [], out / "motifs.meme")
        sea = tables["sea"][0]
        self.assertEqual((sea["motif"], sea["family"]), ("W-box", "WRKY"))
        tf = {r["motif"]: r for r in tables["tf"]}
        # W-box names a family; the JASPAR-style WRKY40 motif also points at its own Arabidopsis gene.
        self.assertEqual(tf["W-box"]["tf_ortholog_best"], "")
        # AT1G00002 has no name, but its tomato ortholog is described as a WRKY, so it joins the family.
        self.assertEqual(tf["W-box"]["family_up"], "WRKY40;AT1G00002")
        self.assertIn("2 family genes up, 0 down", tf["W-box"]["support"])
        self.assertEqual(tf["MA9999.1"]["family"], "WRKY")
        self.assertEqual(tf["MA9999.1"]["tf_ortholog_best"], "WRKY40")
        self.assertEqual(tf["MA9999.1"]["tf_ortholog_padj"], "1e-05")
        self.assertIn("TF ortholog up (same direction as targets)", tf["MA9999.1"]["support"])
        turn = {r["motif"]: r for r in tables["turnover"]}
        self.assertEqual(turn["W-box"]["gain_in_higher"], 10)
        self.assertEqual(turn["W-box"]["gain_in_lower"], 0)
        self.assertLess(float(turn["W-box"]["direction_qvalue"]), 0.05)
        self.assertEqual(turn["G-box"]["cis_pairs_differ"], 0)
        self.assertIn('href="regulation.html" aria-current="page"', html)
        self.assertIn('class="ct-plot"', html)
        self.assertIn("W-box(WRKY)", html)
        self.assertIn('class="mini-logo"', html)
        self.assertIn("DOF5.6", html)

    def test_category_rules(self) -> None:
        self.assertEqual(reg.category(0.01, 0.01, 0.5, 1.0, -1.0), "cis x trans")
        self.assertEqual(reg.category(0.01, 0.01, 0.01, 1.0, 1.0), "cis + trans")
        self.assertEqual(reg.category(0.5, 0.5, 0.01, 0.0, 0.0), "ambiguous")
        self.assertEqual(reg.family_of("", "ethylene-responsive transcription factor ERF115"), "AP2/ERF")
        self.assertEqual(reg.family_of("DOF3.6"), "Dof")
        self.assertAlmostEqual(reg.binom_two_sided(10, 10), 2 / 1024, places=6)

    def test_candidate_module_sets_and_conservation(self) -> None:
        modules = [
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G00001", "module": "turquoise", "kME": "0.9"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G00002", "module": "turquoise", "kME": "0.8"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G00003", "module": "blue", "kME": "0.7"},
            {"study_id": "s1", "species_id": "Ath", "gene_id": "AT1G00004", "module": "grey", "kME": "0.1"},
        ]
        traits = [{"study_id": "s1", "species_id": "Ath", "module": "turquoise", "control_class": "homograft", "correlation": "0.65", "pvalue": "0.01"}]
        cand = {"Ath": {common.locus_key("AT1G00001"): "DOF5.6"}}
        sets = reg.candidate_module_sets(modules, traits, cand, "incompatible_heterograft", 0.5, 50, max_modules=10, scope="candidates")
        self.assertEqual([s["module"] for s in sets], ["turquoise"])
        self.assertIn("1 candidate", sets[0]["label"])
        all_sets = reg.candidate_module_sets(modules, traits, cand, "incompatible_heterograft", 0.5, 50, max_modules=10, scope="all")
        self.assertEqual({s["module"] for s in all_sets}, {"turquoise", "blue"})

        cand_seqs = [
            {"seq_id": "c1", "orthogroup": "OG1", "gene_label": "DOF5.6", "species_id": "Ath", "gene_key": common.locus_key("AT1G00001"), "is_candidate": "yes", "promoter_len": "1500"},
            {"seq_id": "c2", "orthogroup": "OG1", "gene_label": "DOF5.6", "species_id": "Sly", "gene_key": common.locus_key("Solyc01g000001"), "is_candidate": "no", "promoter_len": "1500"},
        ]
        fimo_hits = {
            "c1": {"W-box": [(1190, 1196, "+", 1e-5, 0.01)], "G-box": [(1000, 1006, "+", 2e-5, 0.02)]},
            "c2": {"W-box": [(1220, 1226, "+", 5e-6, 0.005)]},
        }
        sea_rows = [{"set_id": "s1_Ath_turquoise", "motif": "W-box", "qvalue": "0.001"}]
        net = {("s1", "Ath"): {common.locus_key("AT1G00001"): ("turquoise", 0.9)}}
        tsv_rows, groups = reg.motif_conservation(cand_seqs, fimo_hits, {"W-box": "W-box", "G-box": "G-box"}, lambda m: "WRKY" if m == "W-box" else "", sea_rows, sets, net)
        self.assertEqual(len(tsv_rows), 1)  # G-box only in 1 species and not module-enriched
        row = tsv_rows[0]
        self.assertEqual(row["motif"], "W-box")
        self.assertEqual(row["n_species_hit"], 2)
        self.assertEqual(row["in_module_enriched"], "yes")
        self.assertEqual(row["enriched_modules"], "Ath:turquoise")
        self.assertEqual(row["median_distance_bp"], "289")
        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0]["n_enr"], 1)


if __name__ == "__main__":
    unittest.main()
