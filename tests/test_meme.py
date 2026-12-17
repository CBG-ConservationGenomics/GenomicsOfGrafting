import random
import re
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import expression_common as common  # noqa: E402
import expression_meme as meme  # noqa: E402

MEME_TXT = """MEME version 5.5.5

********************************************************************************
MOTIF GCATGCAA MEME-1	width =   8  sites =   3  llr = 40  E-value = 1.2e-003
********************************************************************************
--------------------------------------------------------------------------------
	Motif GCATGCAA MEME-1 sites sorted by position p-value
--------------------------------------------------------------------------------
Sequence name            Strand  Start   P-value                 Site
-------------            ------  ----- ---------            --------
AT1G00010                    +     88  1.53e-05 TTGCATTTAC GCATGCAA CTTGAATAAA
AT1G00030                    -    412  3.10e-05 ATTTACAAAA GCATGCAA TTTTTGTTTT
AT1G00050                    +      1  4.00e-05            GCATGCAA TTTTTGTTTT
--------------------------------------------------------------------------------

--------------------------------------------------------------------------------
	Motif GCATGCAA MEME-1 position-specific probability matrix
--------------------------------------------------------------------------------
letter-probability matrix: alength= 4 w= 8 nsites= 3 E= 1.2e-003
 0.000000  0.000000  1.000000  0.000000
 0.000000  1.000000  0.000000  0.000000
 1.000000  0.000000  0.000000  0.000000
 0.000000  0.000000  0.000000  1.000000
 0.000000  0.000000  1.000000  0.000000
 0.000000  1.000000  0.000000  0.000000
 0.666667  0.000000  0.000000  0.333333
 0.333333  0.333333  0.000000  0.333333
--------------------------------------------------------------------------------
"""


class MemeTest(unittest.TestCase):
    def test_prepare_extracts_stranded_promoters_and_module_sets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(3)
            chrom = [rng.choice("ACGT") for _ in range(60000)]
            gff = ["##gff-version 3"]
            genes = []
            for i in range(20):
                start = 2000 + i * 2800
                end = start + 600
                strand = "+" if i % 2 == 0 else "-"
                gene = f"AT1G{i:05d}"
                genes.append(gene)
                if strand == "+":
                    chrom[start - 51 : start - 43] = list("GCATGCAA")
                else:
                    chrom[end + 42 : end + 50] = list("TTGCATGC")  # reverse complement of GCATGCAA
                gff.append(f"Chr1\ttest\tgene\t{start}\t{end}\t.\t{strand}\t.\tID=gene-{gene};Name={gene}")
            (root / "Ath.genome.fna").write_text(">Chr1\n" + "".join(chrom) + "\n")
            (root / "Ath.gff3").write_text("\n".join(gff) + "\n")
            targets = [{"Orthogroup": "OG1", "gene": f"G{i}", "species_id": "Ath", "locus_id": genes[i]} for i in range(8)]
            common.write_tsv(root / "targets.tsv", targets, common.TARGET_FIELDS)
            modules = [
                {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": g, "module": "brown",
                 "kME": f"{0.99 - i * 0.01:.2f}", "is_target": "yes" if i == 0 else "no"}
                for i, g in enumerate(genes[:12])
            ] + [
                {"study_id": "melnyk2018", "species_id": "Ath", "gene_id": g, "module": "blue", "kME": "0.9", "is_target": "no"}
                for g in genes[12:]
            ]
            common.write_tsv(root / "modules.tsv", modules, ("study_id", "species_id", "gene_id", "module", "kME", "is_target"))
            out = root / "out"
            old = sys.argv
            sys.argv = [
                "expression_meme.py", "prepare", "--targets", str(root / "targets.tsv"),
                "--genome", str(root / "Ath.genome.fna"), "--gff", str(root / "Ath.gff3"),
                "--modules", str(root / "modules.tsv"), "--upstream", "300", "--max-seqs", "10",
                "--min-seqs", "4", "--out-dir", str(out),
            ]
            try:
                meme.main()
            finally:
                sys.argv = old
            sets = {row["set_id"]: row for row in common.read_tsv(out / "sets.tsv")}
            self.assertIn("candidates_Ath", sets)
            self.assertIn("melnyk2018_Ath_brown", sets)
            self.assertNotIn("melnyk2018_Ath_blue", sets)  # no characterized gene in blue
            self.assertEqual(sets["candidates_Ath"]["n_promoters"], "8")
            self.assertEqual(sets["melnyk2018_Ath_brown"]["n_promoters"], "10")
            fasta = (out / sets["candidates_Ath"]["fasta"]).read_text()
            records = dict(re.findall(r">(\S+)\n([ACGTN\n]+)", fasta))
            for gene in genes[:8]:
                seq = records[gene].replace("\n", "")
                self.assertEqual(len(seq), 300)
                self.assertEqual(seq[250:258], "GCATGCAA", f"{gene} promoter on the transcribed strand")
            self.assertTrue((out / "sets" / "background_Ath.fa").stat().st_size > 0)

    def test_parse_meme_and_render_logo(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "meme_out" / "candidates_Ath").mkdir(parents=True)
            (root / "meme_out" / "candidates_Ath" / "meme.txt").write_text(MEME_TXT)
            (root / "tomtom" / "candidates_Ath").mkdir(parents=True)
            (root / "tomtom" / "candidates_Ath" / "tomtom.tsv").write_text(
                "Query_ID\tTarget_ID\tOptimal_offset\tp-value\tE-value\tq-value\tOverlap\tQuery_consensus\tTarget_consensus\tOrientation\n"
                "GCATGCAA\tMA1234.1\t0\t1e-05\t0.01\t0.002\t6\tGCATGCAA\tCATGCA\t+\n"
            )
            (root / "db.meme").write_text("MEME version 4\n\nMOTIF MA1234.1 RY-repeat\n")
            common.write_tsv(
                root / "sets.tsv",
                [{"set_id": "candidates_Ath", "label": "Characterized genes · Ath", "kind": "candidates",
                  "species_id": "Ath", "study_id": "", "module": "", "n_promoters": "8",
                  "candidates": "AT1G00010=DOF5.6;AT1G00020=WOX4", "fasta": "sets/x.fa", "background": "sets/b.fa"}],
                meme.SET_FIELDS,
            )
            motifs = meme.parse_meme(root / "meme_out" / "candidates_Ath" / "meme.txt")
            self.assertEqual(len(motifs), 1)
            self.assertEqual(motifs[0]["width"], 8)
            self.assertEqual([r["site"] for r in motifs[0]["site_rows"]], ["GCATGCAA"] * 3)
            self.assertEqual(motifs[0]["site_rows"][1]["strand"], "-")
            columns = meme.information(motifs[0]["matrix"], 3)
            self.assertEqual(columns[0][-1][0], "G")
            self.assertLess(sum(h for _l, h in columns[7]), sum(h for _l, h in columns[0]))
            known = [{"species_id": "Ath", "motif": "G-box", "gene": "WOX4"}]
            html, rows, sites = meme.render(root, known, meme.motif_db_names(str(root / "db.meme")))
        self.assertEqual(rows[0]["consensus"], "GCATGCAA")
        self.assertEqual(rows[0]["match_name"], "RY-repeat")
        self.assertEqual(rows[0]["candidate_genes_with_site"], "DOF5.6")
        self.assertEqual(sum(1 for s in sites if s["is_candidate"] == "yes"), 1)
        self.assertIn('class="meme-logo"', html)
        self.assertIn('fill="#F7B32B"', html)  # G in orange
        self.assertIn("RY-repeat", html)
        self.assertIn("3 of 8 promoters", html)
        self.assertIn("Known plant promoter elements", html)
        self.assertIn('href="promoter_motifs.html" aria-current="page"', html)


if __name__ == "__main__":
    unittest.main()
