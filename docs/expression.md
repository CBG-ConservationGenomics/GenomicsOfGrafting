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
  --crosswalk test_out8/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/05_selected_orthogroups/selected_orthogroups.tsv \
  --outdir test_out8
```

`12_expression/expression_targets.tsv` is one row per characterized gene. The locus id (`AT1G…`, `Solyc…`) is the id used for counts and promoters. `12_expression/study_plan.tsv` says which catalog rows can be tested in this species set:

| status | Meaning |
|--------|---------|
| `ready` | A sequenced partner is in `conf/species.yaml` and has a characterized gene |
| `no_candidate` | The species is configured, but none of its characterized genes were resolved |
| `no_genome` | None of the sequenced partners is in `conf/species.yaml` |
| `deferred` | The row is outside `--expression_use`, or it has no accession |

## Download the runs

`--download_reads true` resolves each ready study to SRA run accessions and downloads the FASTQ files from ENA. A GEO series is followed to its BioProject. The same run listed under both a GSE and a PRJNA is downloaded once. miRNA, ChIP, and whole-genome libraries in a mixed project are left out. NGDC accessions (`CRA`, `PRJCA`, `OMIX`) are written to the manifest and not fetched. Each URL is tried as https, then http, then ftp, four times per scheme, and a partial gzip is continued with curl. A run whose FASTQs are already in `12_expression/reads` is copied from there and not downloaded again. Salmon leaves out a mate whose gzip does not read, whose records are not four-line FASTQ, or whose separator line does not start with `+`, and quantifies the remaining file as single-end.

Limit the download to specific studies with `--expression_studies`. Without that option, every ready study is fetched.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/05_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --outdir test_out8
```

`12_expression/sra_runs.tsv` is the run table (`fastq`, `no_fastq`, `skipped_library`, `not_on_ena`, `not_ready`, or `lookup_failed`). FASTQs land in `12_expression/reads/<study_id>/<run>/`. At most four runs download at once. The files are copied out of the work directory, so a study with many paired libraries needs that much free disk twice over until the task work is removed.

The same step writes `12_expression/sample_manifest.generated.tsv`. Each FASTQ from a union or flank study is marked `needs_curation`. The sampled side, time, scion, rootstock, and `control_class` are left blank. Fill `control_class` with one of `intact`, `wound`, `homograft`, `compatible_heterograft`, or `incompatible_heterograft`. Near-union libraries are `descriptive`. Runs that are not on SRA/ENA are `unavailable`. Do not treat an unlabeled run as a biological replicate.

## Quantification

`--quantify true` quantifies each downloaded run with Salmon. The count matrix is the sum of Salmon `NumReads` for transcripts of the same locus. TPM is not passed to the model. The first time this runs it creates a separate conda environment from `conf/expression.yml`. FastQC and MultiQC use that same environment.

Each run is assigned its species in `12_expression/quant_plan.tsv`. The `scion` and `rootstock` columns of the sample sheet come first. When they are blank, the ENA organism is used, then the study's species when it has one, then `--quant_species`. A run whose species is unknown is not quantified, and the plan says why.

One Salmon index is built for each species set: `salmon_index_Ath` for an Arabidopsis self-graft, `salmon_index_Ath_Sly` for Arabidopsis on tomato. The transcripts are `01_raw_proteomes/<species>.cds.fna`; `--transcripts` replaces that file for `--quant_species`. Each name in the index is `species|transcript|gene`, and `salmon_index_<key>.transcripts.tsv` lists them. The gene comes from `01_raw_proteomes/<species>.gff3`: the CDS row names the protein, and `locus_tag`, `gene`, or the mRNA's parent names the gene. `expression_targets.tsv` reads the same GFF3 for each crosswalk protein, so a characterized gene and its counts share one locus id (`AT1G01010`, `LOC101263421`). The chromosome FASTA of each species (`01_raw_proteomes/<species>.genome.fna`) is appended as decoy sequence, so a read from an intron, an untranslated end, or an unannotated gene is not forced onto a transcript. A species without that file is indexed without decoys, and the log names it. `--salmon_decoys false` leaves the genomes out.

A heterograft run becomes one column per species in `salmon_counts.tsv`, `SRR…_Ath` and `SRR…_Sly`. Each column holds only that partner's genes, so its library size is the reads assigned to that partner. The sample sheet gets one row per column with that species id, and each analysis keeps those species apart. `salmon_qc.tsv` lists the reads assigned to each species in `reads_by_species`.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/05_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --transcripts test_out8/01_raw_proteomes/Ath.cds.fna \
  --quant_species Ath \
  --outdir test_out8
```

`salmon_counts.tsv` and `salmon_qc.tsv` are written for every quantified run. Differential expression runs on those counts only for samples whose `control_class` is filled. Copy the generated manifest, fill the class, and pass it back:

```bash
nextflow run workflows/expression.nf -profile hpc,conda -resume \
  --crosswalk test_out8/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/05_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --transcripts test_out8/01_raw_proteomes/Ath.cds.fna \
  --quant_species Ath \
  --sample_manifest test_out8/12_expression/sample_manifest.tsv \
  --outdir test_out8
```

A curated sheet produces only the contrasts that sheet can support: homograft versus intact, homograft versus a time-matched wound, compatible heterograft versus homograft, and incompatible versus compatible. Those comparisons are not pooled into one graft-versus-control test. A heterograft is quantified against both partners only when `scion` and `rootstock` name two configured species; until then it is quantified against the ENA organism alone.

## Read QC

FastQC and MultiQC run after `--download_reads true`, on the FASTQs staged for each run. They do not wait for `control_class`. FastQC is called with `--outdir` and `--threads`, one file at a time. A mate it cannot parse is left out of the report, and the other mate is still written. MultiQC writes `12_expression/multiqc_report.html`, with the per-sample FastQC HTML beside it in `12_expression/fastqc/` so those links still open. `12_expression/expression_qc.html` shows that report inside the shared navigation, and the same wrapper is copied to `11_curated/expression_qc.html` with its own copy of `multiqc_report.html` beside it. The navigation label is Read QC.

With `--quantify true`, MultiQC also reads the Salmon quant directories, so the report includes percent mapped and assigned reads. A run that only passes `--counts` has no FASTQs here, and FastQC is not run.

## Heatmaps

When a count matrix is available, the workflow writes `12_expression/expression.html` and copies it to `11_curated/expression.html` so it sits with the other report pages. There is one heatmap per study and species. The heading names that species. Rows are the characterized genes for the species in that experiment. Color is log2(CPM + 1), scaled inside that experiment. A dot means the locus was not in the count matrix; it is not drawn as zero.

## Time courses

`12_expression/timecourse.html` compares those shapes across species and is copied to `11_curated/timecourse.html`. A series is one characterized gene in one study, one species, one control class, and one sampled side. The sample sheet supplies `time_value` and `time_unit` (`h` or `HAG`, `d` or `DAG`). Replicates at the same hour are averaged as log2(CPM + 1), then each series is z-scored on its own. The Spearman correlation uses only hours both species measured, and only when there are at least three. An hour measured in one species is filled in for the other by a straight line between neighboring samples when that gap is at most 48 hours. The page draws that point as an open circle and leaves it out of the correlation. A longer gap is not connected, and no value is added before the first sample or after the last. A range such as `6-240` is not a sample time. Counts stay inside their own study.

The same step writes `timecourse_profiles.tsv` and `timecourse_comparisons.tsv`. Each line is labeled with the scion and rootstock from the sample sheet. A self-graft is named once. On a quantified run the curated manifest's time, scion, and rootstock columns are copied onto `salmon_samples.tsv`.

## Differential expression and coexpression

Provide a count matrix and a sample sheet. Genes are rows, samples are columns, and the first column is `gene_id`. Gene ids should be locus ids. The sample sheet has `sample`, `condition`, and optionally `study_id`, `species_id`, `reference`, `time_value`, `time_unit`, `sampled_side`, `scion`, and `rootstock`. `data/expression_samples.example.tsv` shows the columns. `time_value` is a single clock time and `time_unit` is `HAG` or `DAG`. `scion` and `rootstock` name the species in that graft. Mark the baseline condition with `reference=yes`. Otherwise the workflow uses a condition named intact, ungrafted, control, or self.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/05_selected_orthogroups/selected_orthogroups.tsv \
  --counts counts.tsv \
  --samples data/expression_samples.example.tsv \
  --outdir test_out8
```

Counts are normalized by the median-of-ratios size factor. When the sample sheet uses the control classes above, each supported graft contrast is estimated on its own. Otherwise each condition is compared with the intact or control samples inside that study. The test is a two-sided Welch t-test on log2(normalized count + 1), and p-values are adjusted across genes in that contrast. This is a screen of the candidate loci, not a substitute for a DESeq2 or edgeR model of a whole experiment.

The network correlates each characterized gene with every other gene in the same count matrix. An edge is kept at absolute Spearman correlation ≥ 0.7 with at least 6 samples (`--expression_min_correlation`, `--expression_min_samples`). A neighborhood is a connected component of that graph. It is not a WGCNA module.

`12_expression/network.html` draws that table, and the same page is copied to `11_curated/network.html`. The navigation calls it Spearman. The page states the absolute correlation cutoff and the sample minimum used to keep an edge. Choose one study, then one characterized gene or one neighborhood. The study menu and the caption under the figure name the species. The characterized gene is in the center and its strongest links are drawn around it. A slider sets how many of those links to show. Positive and negative correlations use different colors. The page stores the 80 strongest links for each characterized gene; `network_edges.tsv` keeps the full list. This page is written from the count matrix and does not wait for `control_class`.

## WGCNA

WGCNA runs on the same count matrix, one `(study_id, species_id)` group at a time. Samples from different studies or species are not pooled. A group needs at least 15 samples (`--wgcna_min_samples`). A smaller group is written to `12_expression/wgcna_groups.tsv` with status `skipped`, a line is logged, and the workflow continues.

The genes are the expressed genes in that group, after a median-of-ratios size factor and a log2 transform. Genes with near-zero variance are dropped. `pickSoftThreshold` chooses the soft-threshold power inside that dataset, and `wgcna_power.tsv` records the power. `wgcna_modules.tsv` has the module and kME for each kept gene, with `is_target` set on the characterized genes. `wgcna_eigengenes.tsv` has one value per sample and module.

When `control_class` is filled (or `condition` already holds one of the graft classes), each module eigengene is correlated with those classes and written to `wgcna_traits.tsv`. When the class is empty, the modules are still written and that table says the correlation waited for the sheet.

`12_expression/wgcna.html` lists the studies that ran, the studies skipped for too few samples, the module of each characterized gene, and the eigengene correlations. The study table has a species column. The module drawing's study menu and the caption under the figure name the species in that experiment. It draws each module: the characterized genes and the highest-kME genes, with edges that are the signed adjacency at the soft-threshold power. Grey is left unlinked. `wgcna_edges.tsv` is that edge list. The same page is copied to `11_curated/wgcna.html`. The Spearman neighborhood stays on `network.html`. The first WGCNA run builds `conf/wgcna.yml`.

## Promoters

The chromosome FASTA is downloaded with the proteome and published as `01_raw_proteomes/<species>.genome.fna`, next to `<species>.gff3`. NCBI species take it from the same Datasets package as the GFF. Tomato and N. benthamiana use the Sol Genomics assemblies named by their gene models. A proteome that was fetched before this file existed is left in place; the next `main.nf -resume` downloads only the chromosome FASTA.

The expression workflow scans every such pair. A characterized gene is matched to the FASTA of its own species. Pass `--genome` and `--gff` together only when the scan should use a different assembly than the one in `01_raw_proteomes`.

The scan takes 1,500 bp upstream of the gene (`--expression_upstream`) on the transcribed strand. It counts AuxRE (`TGTCTC`), W-box (`TTGACC`), G-box (`CACGTG`), and GCC-box (`GCCGCC`) on both strands. A position written `12-` is on the opposite strand of the oriented promoter.

## Summary

`12_expression/expression_summary.tsv` has one row per characterized gene. It records how many catalog studies are ready for that species, the contrast with the smallest adjusted p-value, the Spearman neighborhood, and the promoter motifs. Columns stay empty when that analysis was not given an input.

`11_curated/candidates.html` reads that file. Each family row shows the strongest contrast, its log2 fold change and adjusted p-value, the Spearman neighborhood, and the promoter counts, next to the sequence differences and the structure comparison. Opening the orthogroup lists every characterized gene in the family. The page is rewritten at the end of this workflow when `pair_site_differences.tsv` and the family table are already in the output directory. A structure comparison run after the summary exists reads the same file.
