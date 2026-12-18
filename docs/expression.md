# Graft-junction expression

`workflows/expression.nf` tests the characterized genes in public RNA-seq of graft junctions. It is separate from `main.nf`. The gene ids come from the crosswalk that pipeline already writes, and the studies come from `data/graft_junction_rnaseq.tsv`.

The catalog is one row per dataset, transcribed from the graft-junction transcriptome inventory (search date 20 November 2026). `use` records how that inventory treats the dataset:

| use | Meaning |
|-----|---------|
| `rna-seq` | Public mRNA from the union or its immediate flanks |
| `near` | Public mRNA sampled centimeters away from the union |
| `array` | Genome-wide array, not RNA-seq |
| `review` | An accession exists, but the run-to-sample mapping or the tissue still needs a check |
| `no` | No verified public mRNA cohort |

The default run keeps `rna-seq`. Add others with `--expression_use rna-seq,near`. Studies are never merged. A 3′-end library stays in its own `study_id`, and a hybrid rootstock is not assigned to either parent species.

## Run the study plan

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --outdir test_out8
```

`14_expression/expression_targets.tsv` is one row per characterized gene. The locus id (`AT1G…`, `Solyc…`) is the id used for counts and promoters. `14_expression/study_plan.tsv` says which catalog rows can be tested in this species set:

| status | Meaning |
|--------|---------|
| `ready` | A sequenced partner is in `conf/species.yaml` and has a characterized gene |
| `no_candidate` | The species is configured, but none of its characterized genes were resolved |
| `no_genome` | None of the sequenced partners is in `conf/species.yaml` |
| `deferred` | The row is outside `--expression_use`, or it has no accession |

## Download the runs

`--download_reads true` resolves each ready study to SRA run accessions and downloads the FASTQ files from ENA. A GEO series is followed to its BioProject. The same run listed under both a GSE and a PRJNA is downloaded once. miRNA, ChIP, and whole-genome libraries in a mixed project are left out. NGDC accessions (`CRA`, `PRJCA`, `OMIX`) are written to the manifest and not fetched. Each URL is tried as https, then http, then ftp, four times per scheme, and a partial gzip is continued with curl. A run whose FASTQs are already in `14_expression/reads` is copied from there and not downloaded again. STAR leaves out a mate whose gzip does not read, whose records are not four-line FASTQ, or whose separator line does not start with `+`, and aligns the remaining file as single-end.

Limit the download to specific studies with `--expression_studies`. Without that option, every ready study is fetched.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --outdir test_out8
```

`14_expression/sra_runs.tsv` is the run table (`fastq`, `no_fastq`, `skipped_library`, `not_on_ena`, `not_ready`, or `lookup_failed`). FASTQs land in `14_expression/reads/<study_id>/<run>/`. At most four runs download at once. The files are copied out of the work directory, so a study with many paired libraries needs that much free disk twice over until the task work is removed.

The same step writes `14_expression/sample_manifest.generated.tsv`. Each FASTQ from a union or flank study is marked `needs_curation`. The sampled side, time, scion, rootstock, and `control_class` are left blank. Fill `control_class` with one of `intact`, `wound`, `homograft`, `compatible_heterograft`, or `incompatible_heterograft`. Near-union libraries are `descriptive`. Runs that are not on SRA/ENA are `unavailable`. Do not treat an unlabeled run as a biological replicate.

## Quantification

`--quantify true` aligns each downloaded run to the genome of each partner with STAR and counts reads per gene with featureCounts. Homografts and heterografts are counted the same way, from genome alignments, so a partner's counts in a heterograft can be compared with that species' homograft. The first time this runs it creates a separate conda environment from `conf/expression.yml` (STAR, subread, samtools). FastQC and MultiQC use that same environment.

Each run is assigned its species in `14_expression/quant_plan.tsv`. The `scion` and `rootstock` columns of the sample sheet come first. When they are blank, the ENA organism is used, then the study's species when it has one, then `--quant_species`. A run whose species is unknown is not quantified, and the plan says why.

One STAR index is built for each species from `01_raw_proteomes/<species>.genome.fna` and `<species>.gff3`, with the GFF3 splice junctions. The index size settings follow the genome length and contig count. A tomato-sized genome needs about 32 GB of memory to index and to align (`process_high`). A species without a chromosome FASTA or GFF3 is not aligned, and the plan names it.

featureCounts counts the exons of each gene from a SAF file written from the same GFF3 (`<species>.saf`). The gene is named by `locus_tag`, then `gene`, then the gene the mRNA's parent chain leads to, the same rule protein QC uses. `expression_targets.tsv` reads the same GFF3 for each crosswalk protein, so a characterized gene and its counts share one locus id (`AT1G01010`, `LOC101263421`). Only uniquely mapped reads are counted, unstranded, and a read pair counts once. A read from an intron or an unannotated gene maps to the genome and is not forced onto a gene. STAR's `Log.final.out` for each run and species is in `14_expression/star/`, and the featureCounts tables and summaries are in `14_expression/featurecounts/`.

A heterograft run is aligned to both partner genomes. EAGLE-RC (`eagle-rc --ngi`) compares each read's alignment to the two genomes and assigns it to the one it fits better; a read that fits both equally, for example in a region with no difference between the partners, is ambiguous and counted for neither. Each partner's assigned reads are counted with that partner's annotation. The run becomes one column per species in `gene_counts.tsv`, `SRR…_Ath` and `SRR…_Sly`, so each column's library size is the reads assigned to that partner. The sample sheet (`gene_samples.tsv`) gets one row per column with that species id, and each analysis keeps those species apart. `14_expression/partners/<run>.partners.tsv` and `quant_qc.tsv` list the reads assigned to each partner (`reads_by_species`), the ambiguous reads, and the ambiguous fraction.

EAGLE-RC is not on bioconda. The first heterograft downloads the source at `--eagle_commit` from GitHub and compiles `eagle-rc` against the htslib in `conf/eagle.yml`, so that task needs internet access. The binary is kept in `14_expression/tools/` and reused. `--eagle_rc /path/to/eagle-rc` uses a binary you built instead.

This genome-to-genome assignment fits partners from different genera, such as Arabidopsis on tomato. Partners of the same genus share most of their sequence, and the SNP-based assignment for those pairs is not part of this release.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --quant_species Ath \
  --outdir test_out8
```

`gene_counts.tsv`, `gene_samples.tsv`, and `quant_qc.tsv` are written for every quantified run. Differential expression runs on those counts only for samples whose `control_class` is filled. Copy the generated manifest, fill the class, and pass it back:

```bash
nextflow run workflows/expression.nf -profile hpc,conda -resume \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --quant_species Ath \
  --sample_manifest test_out8/14_expression/sample_manifest.tsv \
  --outdir test_out8
```

A curated sheet produces only the contrasts that sheet can support: homograft versus intact, homograft versus a time-matched wound, compatible heterograft versus homograft, and incompatible versus compatible. Those comparisons are not pooled into one graft-versus-control test. A heterograft is aligned to both partners only when `scion` and `rootstock` name two configured species; until then it is aligned to the ENA organism alone.

## Read QC

FastQC and MultiQC run after `--download_reads true`, on the FASTQs staged for each run. They do not wait for `control_class`. FastQC is called with `--outdir` and `--threads`, one file at a time. A mate it cannot parse is left out of the report, and the other mate is still written. MultiQC writes `14_expression/multiqc_report.html`, with the per-sample FastQC HTML beside it in `14_expression/fastqc/` so those links still open. `14_expression/expression_qc.html` shows that report inside the shared navigation, and the same wrapper is copied to `15_curated/expression_qc.html` with its own copy of `multiqc_report.html` beside it. The navigation label is Read QC.

With `--quantify true`, MultiQC also reads the STAR logs and featureCounts summaries, so the report includes the uniquely mapped percent and the reads assigned to genes. A run that only passes `--counts` has no FASTQs here, and FastQC is not run.

## Heatmaps

When a count matrix is available, the workflow writes `14_expression/expression.html` and copies it to `15_curated/expression.html` so it sits with the other report pages. There is one heatmap per study and species. The heading names that species. Rows are the characterized genes for the species in that experiment. Color is log2(CPM + 1), scaled inside that experiment. A dot means the locus was not in the count matrix; it is not drawn as zero.

## Time courses

`14_expression/timecourse.html` compares those shapes across species and is copied to `15_curated/timecourse.html`. A series is one characterized gene in one study, one species, one control class, and one sampled side. The sample sheet supplies `time_value` and `time_unit` (`h` or `HAG`, `d` or `DAG`). Replicates at the same hour are averaged as log2(CPM + 1), then each series is z-scored on its own. The Spearman correlation uses only hours both species measured, and only when there are at least three. An hour measured in one species is filled in for the other by a straight line between neighboring samples when that gap is at most 48 hours. The page draws that point as an open circle and leaves it out of the correlation. A longer gap is not connected, and no value is added before the first sample or after the last. A range such as `6-240` is not a sample time. Counts stay inside their own study.

The same step writes `timecourse_profiles.tsv` and `timecourse_comparisons.tsv`. Each line is labeled with the scion and rootstock from the sample sheet. A self-graft is named once. On a quantified run the curated manifest's time, scion, and rootstock columns are copied onto `gene_samples.tsv`.

## Differential expression and coexpression

Provide a count matrix and a sample sheet. Genes are rows, samples are columns, and the first column is `gene_id`. Gene ids should be locus ids. The sample sheet has `sample`, `condition`, and optionally `study_id`, `species_id`, `reference`, `time_value`, `time_unit`, `sampled_side`, `scion`, and `rootstock`. `data/expression_samples.example.tsv` shows the columns. `time_value` is a single clock time and `time_unit` is `HAG` or `DAG`. `scion` and `rootstock` name the species in that graft. Mark the baseline condition with `reference=yes`. Otherwise the workflow uses a condition named intact, ungrafted, control, or self.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --counts counts.tsv \
  --samples data/expression_samples.example.tsv \
  --outdir test_out8
```

Differential expression uses DESeq2. Each study and species gets one model, `~ condition`, fitted on every gene with at least `--deseq_min_count` reads (default 10) in as many samples as the smallest condition has. Every condition in that study joins the model, so a condition with one sample still helps estimate dispersion even though it is not tested. When the sample sheet uses the control classes above, each supported graft contrast is a Wald test from that model. Otherwise each condition is compared with the intact or control samples inside that study. A contrast needs two samples on each side. `padj` is DESeq2's Benjamini-Hochberg value over all genes that passed independent filtering, so it accounts for the whole transcriptome, not only the characterized loci. An empty `padj` means DESeq2 filtered the gene out (low counts or an outlier). `14_expression/de_results.tsv` keeps the characterized loci, `de_results_all.tsv` has every tested gene, and `deseq_plan.tsv` lists the samples in each model and contrast. `log2_fold_change` is the unshrunken DESeq2 estimate, with its standard error in `lfc_se`.

`14_expression/de_heatmap.html` (also in `15_curated`, "DE heatmap" in the nav) draws `de_results.tsv` as one panel per species. Rows are that species' characterized genes grouped by orthogroup, and columns are its contrasts (condition vs control, study, and samples per side). Each cell shows the log2 fold change on a blue (lower than control) to red (higher) scale with `padj` printed under it. Cells with `padj` < 0.05 are outlined. A striped cell was filtered by DESeq2, and a grey dash means the gene has no result in that study. Hovering a cell shows the raw p-value.

The network correlates each characterized gene with every other gene in the same count matrix. An edge is kept at absolute Spearman correlation ≥ 0.7 with at least 6 samples (`--expression_min_correlation`, `--expression_min_samples`). A neighborhood is a connected component of that graph. It is not a WGCNA module.

`14_expression/network.html` draws that table, and the same page is copied to `15_curated/network.html`. The navigation calls it Spearman. The page states the absolute correlation cutoff and the sample minimum used to keep an edge. Choose one study, then one characterized gene or one neighborhood. The study menu and the caption under the figure name the species. The characterized gene is in the center and its strongest links are drawn around it. A slider sets how many of those links to show. Positive and negative correlations use different colors. The page stores the 80 strongest links for each characterized gene; `network_edges.tsv` keeps the full list. This page is written from the count matrix and does not wait for `control_class`.

## WGCNA

WGCNA runs on the same count matrix, one `(study_id, species_id)` group at a time. Samples from different studies or species are not pooled. A group needs at least 15 samples (`--wgcna_min_samples`). A smaller group is written to `14_expression/wgcna_groups.tsv` with status `skipped`, a line is logged, and the workflow continues.

The genes are the expressed genes in that group, after a median-of-ratios size factor and a log2 transform. Genes with near-zero variance are dropped. `pickSoftThreshold` chooses the soft-threshold power inside that dataset, and `wgcna_power.tsv` records the power. `wgcna_modules.tsv` has the module and kME for each kept gene, with `is_target` set on the characterized genes. `wgcna_eigengenes.tsv` has one value per sample and module.

When `control_class` is filled (or `condition` already holds one of the graft classes), each module eigengene is correlated with those classes and written to `wgcna_traits.tsv`. When the class is empty, the modules are still written and that table says the correlation waited for the sheet.

`14_expression/wgcna.html` lists the studies that ran, the studies skipped for too few samples, the module of each characterized gene, and the eigengene correlations. Under the module overview, a gene dendrogram (average linkage on 1 − TOM) is drawn for each study and species, and for each WGCNA block, above two color bars: the Dynamic Tree Cut modules and the merged modules (eigengene correlation above 0.75) used on the rest of the page. The study table has a species column. The module drawing's study menu and the caption under the figure name the species in that experiment. It draws each module: the characterized genes and the highest-kME genes, with edges that are the signed adjacency at the soft-threshold power. Grey is left unlinked. `wgcna_edges.tsv` is that edge list. The same page is copied to `15_curated/wgcna.html`. The Spearman neighborhood stays on `network.html`. The first WGCNA run builds `conf/wgcna.yml`.

### Cross-species comparison

`WGCNA_COMPARE` runs after WGCNA and writes `14_expression/wgcna_compare.html` (also copied to `15_curated/`) plus supplementary tables in `14_expression/wgcna_compare/`. Each study–species network stays a separate dataset. Genes are mapped to orthogroups through the GFF3 protein-to-gene map and the newest `05_orthofinder/OrthoFinder/Results_*/Orthogroups/Orthogroups.tsv` (set `--orthogroups` to choose another; without it, only `selected_orthogroups.tsv` is used).

| Table | Content |
|---|---|
| `wgcna_compare_genes.tsv` | Gene, orthogroup, module, kME, candidate status, and ID checks (unassigned singleton, not in orthogroup tables, transcript-like ID, in more than one orthogroup) |
| `wgcna_compare_datasets.tsv` | Samples, conditions, time points, genes kept, soft-threshold power, filtering, and ID-check counts per network |
| `wgcna_compare_orthogroups.tsv` | Per orthogroup and network: `in_network`, `excluded_from_expression` (the species has a gene but it was filtered out), or `absent_from_genome`; copies and paralog split |
| `wgcna_compare_pairs.tsv` | Shared universe, single-copy and multicopy counts, paralog splits, and excluded/absent counts for each network pair |
| `wgcna_compare_overlap.tsv` | Every module pair: unique-orthogroup sizes, shared count, Jaccard, hypergeometric p against the pairwise universe, BH FDR |
| `wgcna_compare_correspondence.tsv` | one-to-one, split, merge, or no correspondence for each module (FDR < 0.05, at least 3 shared orthogroups) |
| `wgcna_compare_candidates.tsv` | Candidate orthogroup × network: copies, modules, kME, paralog divergence, and corresponding module pairs. `--wgcna_focal_genes` (default `DOF5.6`) is listed first |
| `wgcna_compare_panels.tsv`, `_panel_nodes.tsv`, `_panel_edges.tsv` | Aligned panels for the top `--wgcna_compare_max_panels` correspondences: shared orthogroup coordinates, signed adjacency edges (top 3 partners per node, same rule in both networks), and missing nodes |
| `wgcna_compare_preservation.tsv` | `WGCNA::modulePreservation` Zsummary, Zdensity, Zconnectivity, and medianRank for each reference/test pair, with `single_copy` and `og_sum` feature sets (`--wgcna_preservation_permutations`, default 50; 0 skips) |

The page shows the module-overlap heatmap first, then the candidate table, aligned panels, the preservation heatmap with a single-copy versus summed-orthogroup sensitivity check, and an evidence table that keeps shared membership, preserved connectivity, and the experimental response separate.

## Promoters

The chromosome FASTA is downloaded with the proteome and published as `01_raw_proteomes/<species>.genome.fna`, next to `<species>.gff3`. NCBI species take it from the same Datasets package as the GFF. Tomato and N. benthamiana use the Sol Genomics assemblies named by their gene models. A proteome that was fetched before this file existed is left in place; the next `main.nf -resume` downloads only the chromosome FASTA.

The expression workflow scans every such pair. A characterized gene is matched to the FASTA of its own species. Pass `--genome` and `--gff` together only when the scan should use a different assembly than the one in `01_raw_proteomes`.

The scan takes 1,500 bp upstream of the gene (`--expression_upstream`) on the transcribed strand. It counts AuxRE (`TGTCTC`), W-box (`TTGACC`), G-box (`CACGTG`), and GCC-box (`GCCGCC`) on both strands. A position written `12-` is on the opposite strand of the oriented promoter.

### De novo motifs (MEME)

MEME looks for motifs nobody named in advance. It runs on two kinds of promoter sets from the same 1,500 bp windows:

- `candidates_<species>` holds the promoters of every characterized gene in that species.
- `<study>_<species>_<module>` holds a WGCNA module that contains a characterized gene. It uses the top `--meme_max_seqs` genes by kME (default 50), and the characterized genes are always included.

Sets with fewer than `--meme_min_seqs` promoters (default 6) are skipped, and at most `--meme_max_sets` run (default 12, candidate sets first). Each run uses `meme -dna -revcomp -mod zoops -nmotifs 3 -minw 6 -maxw 15` against a second-order background built by `fasta-get-markov` from 2,000 random promoters of the same species. That background keeps ordinary AT-rich promoter sequence from being reported as a motif. Pass a MEME-format database (for example JASPAR plants) with `--meme_db` and Tomtom names each motif by its closest known match. `--meme_db` takes one file or a folder; the MEME-format files in a folder are merged with `meme2meme`. The `hpc` profile points it at `/home/general/Databases/motifs/JASPAR_CORE/`, and a path without motifs only drops the names. `--run_meme false` turns the step off.

| Output | Contents |
| --- | --- |
| `14_expression/promoter_motifs.html` (copied to `15_curated`) | Grouped by promoter set. Each set opens with a HOMER-style table of the four named elements, listing element(family), logo, p-value, promoters with the element, background percentage, and fold. Then comes one MEME logo in bits per motif, with the E-value, sites found out of promoters searched, which characterized genes carry a site, and up to three closest database motifs drawn as named logos (`name/ID`, flipped when Tomtom matched the reverse complement). |
| `14_expression/promoter_meme/promoter_meme_known.tsv` | Per set and element: promoters with the element, background promoters with it, fold, and the one-sided Fisher exact p-value. |
| `14_expression/promoter_meme/promoter_meme_motifs.tsv` | Set, motif, consensus, width, sites, E-value, and the Tomtom match. |
| `14_expression/promoter_meme/promoter_meme_sites.tsv` | Every site: gene, strand, start in the oriented promoter, p-value, site sequence, and whether the gene is characterized. |
| `14_expression/promoter_meme/meme_out/<set>/` | The original MEME output, including `meme.html`. |

The element table counts exact matches on either strand in the set's promoters and in the 2,000 random promoters of the same species used for the MEME background. The families are ARF for AuxRE, WRKY for W-box, bZIP/bHLH for G-box, and AP2/ERF for GCC-box.

A motif with E-value above 0.05 is labeled "not significant at 0.05" and should be read as a weak signal.

## Promoters and expression together

`14_expression/regulation.html` ("Regulation" in the nav) asks which regulators could drive the incompatible-graft response, and which expression differences between graft partners come from each gene's own promoter. It runs after DESeq2 and WGCNA in the MEME environment (`--run_regulation false` turns it off).

**1. Motifs enriched in responding promoters.** For each DESeq2 contrast in `--regulation_contrasts` (default `incompatible_vs_compatible,heterograft_vs_homograft`, or `all`), the genes up and the genes down (padj < 0.05, |log2FC| ≥ 1, up to 500 each) form two promoter sets. Each set gets a control of unchanged genes (padj > 0.5, |log2FC| < 0.25) matched on mean expression decile. WGCNA modules whose eigengene correlates with `--regulation_traits` (default `incompatible_heterograft`, |r| ≥ 0.5, p < 0.05) are also tested, against the rest of that network. SEA tests every known motif (the four named elements plus `--meme_db`) against the control, and STREME looks for new motifs, which Tomtom names. Each enriched motif (q < 0.05) is drawn as a named logo.

**2. Does the TF family respond?** Every gene gets a transcription-factor family from its GFF3 symbol or description (WRKY, Dof, AP2/ERF, bZIP, bHLH, MYB, NAC, ARF, HSF, and others), and the family is shared with unnamed genes in the same orthogroup. A JASPAR motif named after an Arabidopsis TF (for example `WRKY40`) is also traced to that TF's orthologs in the tested species. For each enriched motif the page reports whether the TF's ortholog is DE in the same contrast and in which direction, how many family members are up or down, and whether a family member sits in the module with kME ≥ 0.7. Rows with support are shaded. A motif whose TF responds in the same direction as its targets is the strongest lead.

**3. cis and trans between graft partners.** This needs a study with at least two heterograft runs whose reads EAGLE-RC split between the partners, plus at least two homografts (or, failing that, intact plants) of each partner. For each 1:1 orthogroup:
- the log2 ratio of the two orthologs inside the same heterograft estimates the cis part, because both partners share the junction;
- the log2 ratio between the two homografts is cis + trans;
- trans is the difference between the two.

Each species is normalized by median-of-ratios size factors over its homograft and assigned-partner columns, and pairs need a mean normalized count ≥ 10. cis is tested with a one-sample t-test across heterograft runs. trans is tested with a Welch t-test using the combined variance. Both use BH correction within the design. Pairs are classed as cis only, trans only, cis + trans (same direction), cis x trans (opposite directions that cancel), conserved, or ambiguous. Scion and rootstock contribute different tissues to a junction sample, so this cis estimate also carries tissue-of-origin effects.

**4. Motif gains and losses.** FIMO (p < 1e-4) scans both promoters of every cis-divergent pair (|cis| ≥ 1, q < 0.05) and of conserved pairs, up to `--regulation_max_pairs` (default 3000). For each motif, the page counts cis-divergent pairs where the motif is present only in the higher-expressed ortholog or only in the lower one (two-sided binomial test, BH). It also asks whether the motif differs between orthologs more often in cis-divergent pairs than in conserved ones (Fisher exact test).

| Output (`14_expression/regulation/`) | Contents |
| --- | --- |
| `regulation_sea.tsv` | Every SEA result per promoter set |
| `regulation_tf_support.tsv` | Each enriched motif with its family, TF ortholog DE, family members up/down, and module membership |
| `regulation_cistrans.tsv` | cis, trans, and homograft log2 ratios with p, q, and class per 1:1 ortholog pair |
| `regulation_turnover.tsv` | Per motif: gains in the higher vs lower ortholog among cis-divergent pairs, and the cis-vs-conserved comparison |
| `reg_sets.tsv`, `families.tsv`, `sea/`, `streme/` | The promoter sets, gene families, and raw MEME-suite output |

A gene with several kinds of evidence at once is the best candidate cause of incompatibility: cis-divergent, carrying a motif enriched among incompatibility-induced genes, and with that motif's TF responding. All of these are associations to test with reporter assays, DAP-seq, or promoter swaps.

## Summary

`14_expression/expression_summary.tsv` has one row per characterized gene. It records how many catalog studies are ready for that species, the contrast with the smallest adjusted p-value, the Spearman neighborhood, and the promoter motifs. Columns stay empty when that analysis was not given an input.

`15_curated/candidates.html` reads that file. Each family row shows the strongest contrast, its log2 fold change and adjusted p-value, the Spearman neighborhood, and the promoter counts, next to the sequence differences and the structure comparison. Opening the orthogroup lists every characterized gene in the family. The page is rewritten at the end of this workflow when `pair_site_differences.tsv` and the family table are already in the output directory. A structure comparison run after the summary exists reads the same file.
