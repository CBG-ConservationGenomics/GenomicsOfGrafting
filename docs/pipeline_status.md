# Pipeline status

Status note for the grafting gene-family analysis, 12 December 2026. This replaces the 7 December PDF. Commands and file layouts are in `README.md`. Expression details are in `expression.md`. Evolutionary-pattern details are in `graft_phenotype.md`.

The scientific question is which gene families carry sequence, structural, or expression differences that track graft compatibility. Compatibility is a property of an ordered scion-on-rootstock pair. A species is not labeled compatible or incompatible on its own, and a reciprocal graft is a different pair.

## What is in place

Fourteen species are in `conf/species.yaml`. The four focal species are tomato (Sly, ITAG4.0), *Nicotiana benthamiana* (Nbe, Niben101), *Arabidopsis thaliana* (Ath, GCF_000001735.4), and *Cucurbita pepo* (Cpe, GCF_002806865.2). Ten further NCBI assemblies are Zma, Mes, Cmo, Atr, Mdo, Tba, Jre, Pja, Llu, and Can. Ten GenBank assemblies from the same wider-test draw had a genome sequence and no annotated proteome. They were removed on 7 December 2026.

`main.nf` is the CPU workflow. It is run on curie with the hpc and conda profiles. A repeated run reuses a step whose published files still match the gene list, the species list, and the graft table. Deleting `05_orthofinder` also refreshes selection, identity, the family tables, the ranking, the handoff, and the curated report. The loaded server config sets the eggNOG, InterProScan, and SignalP paths, OrthoFinder threads, evolutionary patterns, and HyPhy. It also sets `graft_matrix` to `data/graft_outcomes.example.tsv`. The dated outcomes table is `data/graft_outcomes_11-09-2026.tsv`. Pass that path with `--graft_matrix` when the run should use it. The example table has three rows. The partial Mantel test needs four pairs, so that example leaves `partial_mantel_p` blank. Switching to the dated table in the same output directory calculates the ranking again.

Output folders are numbered in run order, from `01_raw_proteomes` to `15_curated`. The download publishes proteins, CDS, GFF, and chromosome FASTA (`*.genome.fna`). Protein QC keeps one protein per gene, the longest, with the gene taken from the GFF3, so OrthoFinder and every later step see one sequence per locus. Annotation and codon alignments sit beside orthogroup selection. The HTML report under `15_curated/` has families, genomes, protein alignments, codon alignments, structures, comparisons, and candidates.

Evolutionary patterns run before the AlphaFold handoff when they are switched on. A name matches a configured species only when the binomial is exact. Ancestral reconstruction records a phenotype-shift substitution on an internal branch. The branch that ends at a single species is not written, so a scion that is a tip does not raise the ASR count. HyPhy supports a claim of functional change. It does not by itself show a grafting link. `graft_candidate_ranking.tsv` is a rubric. It is not one opaque score.

Folding is a separate GPU workflow. Structure comparison on CPU reports RMSD, amino-acid differences, and TM-score.

## Expression

`workflows/expression.nf` does not run inside `main.nf`. It starts from the gene-id crosswalk and the selected-orthogroup table. Counts and promoter scans use the locus identifier. The study list is `data/graft_junction_rnaseq.tsv` (20 November 2026): 43 rows, of which 31 are RNA-seq, 2 are near-union RNA-seq, 3 are arrays, 3 are reviews, and 4 have no verified public mRNA cohort. The default keeps the RNA-seq rows. Studies are never merged.

| Step | What it does |
|------|----------------|
| Study plan | Writes which catalog rows can be tested with the current species and genes |
| Download | Optional. Follows a GEO series to its BioProject and fetches FASTQ from ENA. A URL is tried as https, then http, then ftp, and a partial file is continued. miRNA, ChIP, and whole-genome libraries are skipped. NGDC accessions are recorded and not fetched |
| Read QC | FastQC and MultiQC on the downloaded FASTQs. The navigation label is Read QC. STAR's uniquely mapped percent and the featureCounts assigned reads are included when quantification ran |
| Sample sheet | The generated manifest leaves control class, side, time, scion, and rootstock blank until someone sets the class. Scion and rootstock also choose the genomes each run is aligned to |
| Quantification | Optional. STAR aligns every run to the genome of each partner, and featureCounts counts uniquely mapped reads on the GFF3 exons. A heterograft's reads are assigned to a partner with EAGLE-RC and become one count column per species, so homografts and heterografts are counted the same way. Gene names for counts and candidates both come from the GFF3, so they share one locus id |
| Heatmap | One panel per experiment. Color is log2(CPM + 1), scaled inside that panel. A dot is a locus missing from the count matrix |
| Differential expression | Runs only after control class is filled. Each contrast the sheet can support is tested on its own. DESeq2 fits one `~ condition` model per study and species on all genes; results are reported for the characterized loci and for every gene |
| Spearman | Correlation neighborhood of each characterized gene. An edge is kept at absolute correlation of at least 0.7 with at least 6 samples. A neighborhood is a connected component of that graph. It is not a WGCNA module. The navigation label is Spearman |
| WGCNA | One study and one species at a time, when that group has at least 15 samples. A smaller group is listed and skipped. The page draws each module from the signed adjacency at the soft-threshold power chosen inside that study. Grey is unassigned and is not linked. Class correlation waits until `control_class` is filled; the modules are still written |
| Promoters | AuxRE, W-box, G-box, and GCC-box in 1,500 bp upstream, using the chromosome FASTA and the GFF from the same assembly |

`candidates.html` reads `expression_summary.tsv` when the structure-comparison page is already in the output directory. A family row can then show the strongest contrast, the Spearman neighborhood, and the promoter counts next to the sequence and structure columns.

A heterograft whose `scion` and `rootstock` name two configured species is aligned to both genomes. `quant_qc.tsv` lists the reads assigned to each partner and the ambiguous fraction. Same-genus pairs, where the partners differ mainly by SNPs, need an anchor genome with a SNP-substituted copy; that path is planned and not yet in the workflow.

## How to read a result

- A blank identity cell is a paralog that was left out, or a species with no retained member. It is not a failed graft.
- A candidate that is interesting on sequence still has to clear the phylogeny check before it is treated as graft-linked. With the loaded example graft table, that check does not have enough pairs to return a Mantel p-value.
- An expression heatmap is within one experiment. Panels do not share a color scale.
- An expression contrast appears only when both classes were filled and each side has at least two samples.
- The Spearman drawing and the WGCNA drawing are different graphs. One is a correlation neighborhood. The other is a WGCNA module.
- DeepTMHMM runs on BioLib from its own conda environment (`conf/deeptmhmm.yml`). The step fails, after two retries, when BioLib cannot be reached or returns no topologies, and a header-only table from an earlier run is not reused.

## Still separate from the current outputs

These would change the kind of claim the project can make. None of them is required for the pages that exist now.

1. A count model matched to a curated design, such as DESeq2 or edgeR, with the same contrasts kept separate.
2. A pass over structure comparisons whose model directory has an alignment and no coordinate file, and a check that the TM-score is stored for the intended chain order.
