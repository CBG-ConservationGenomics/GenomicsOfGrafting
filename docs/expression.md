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
  --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
  --outdir test_out03
```

`12_expression/expression_targets.tsv` is one row per characterized gene. The locus id (`AT1G…`, `Solyc…`) is the id used for counts and promoters. `12_expression/study_plan.tsv` says which catalog rows can be tested in this species set:

| status | Meaning |
|--------|---------|
| `ready` | A sequenced partner is in `conf/species.yaml` and has a characterized gene |
| `no_candidate` | The species is configured, but none of its characterized genes were resolved |
| `no_genome` | None of the sequenced partners is in `conf/species.yaml` |
| `deferred` | The row is outside `--expression_use`, or it has no accession |

## Download the runs

`--download_reads true` resolves each ready study to SRA run accessions and downloads the FASTQ files from ENA. A GEO series is followed to its BioProject. The same run listed under both a GSE and a PRJNA is downloaded once. miRNA, ChIP, and whole-genome libraries in a mixed project are left out. NGDC accessions (`CRA`, `PRJCA`, `OMIX`) are written to the manifest and not fetched.

Limit the download to specific studies with `--expression_studies`. Without that option, every ready study is fetched.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --outdir test_out03
```

`12_expression/sra_runs.tsv` is the run table (`fastq`, `no_fastq`, `skipped_library`, `not_on_ena`, `not_ready`, or `lookup_failed`). FASTQs land in `12_expression/reads/<study_id>/<run>/`. At most four runs download at once. The files are copied out of the work directory, so a study with many paired libraries needs that much free disk twice over until the task work is removed.

The same step writes `12_expression/sample_manifest.generated.tsv`. Each FASTQ from a union or flank study is marked `needs_curation`. The sampled side, time, scion, rootstock, and `control_class` are left blank. Fill `control_class` with one of `intact`, `wound`, `homograft`, `compatible_heterograft`, or `incompatible_heterograft`. Near-union libraries are `descriptive`. Runs that are not on SRA/ENA are `unavailable`. Do not treat an unlabeled run as a biological replicate.

## Quantification

`--quantify true` builds a Salmon index from `--transcripts` and quantifies each downloaded run. The count matrix is the sum of Salmon `NumReads` for transcripts of the same locus. TPM is not passed to the model. The first time this runs it creates a separate conda environment from `conf/expression.yml`.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --transcripts test_out03/01_raw_proteomes/Ath.cds.fna \
  --quant_species Ath \
  --outdir test_out03
```

`salmon_counts.tsv` and `salmon_qc.tsv` are written for every quantified run. Differential expression runs on those counts only for samples whose `control_class` is filled. Copy the generated manifest, fill the class, and pass it back:

```bash
nextflow run workflows/expression.nf -profile hpc,conda -resume \
  --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --transcripts test_out03/01_raw_proteomes/Ath.cds.fna \
  --quant_species Ath \
  --sample_manifest test_out03/12_expression/sample_manifest.tsv \
  --outdir test_out03
```

A curated sheet produces only the contrasts that sheet can support: homograft versus intact, homograft versus a time-matched wound, compatible heterograft versus homograft, and incompatible versus compatible. Those comparisons are not pooled into one graft-versus-control test. A mixed junction quantified against one species' CDS assigns the other partner's reads as well as it can; the mapping rate in `salmon_qc.tsv` is the check, and a combined two-species transcriptome is the reference to use when the partners were sequenced together.

## Heatmaps

When a count matrix is available, the workflow writes `12_expression/expression.html` and copies it to `11_curated/expression.html` so it sits with the other report pages. There is one heatmap per experiment. Rows are the characterized genes for the species in that experiment. Color is log2(CPM + 1), scaled inside that experiment. A dot means the locus was not in the count matrix; it is not drawn as zero.

## Differential expression and coexpression

Provide a count matrix and a sample sheet. Genes are rows, samples are columns, and the first column is `gene_id`. Gene ids should be locus ids. The sample sheet has `sample`, `condition`, and optionally `study_id`, `species_id`, and `reference`. `data/expression_samples.example.tsv` shows the columns. Mark the baseline condition with `reference=yes`. Otherwise the workflow uses a condition named intact, ungrafted, control, or self.

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
  --counts counts.tsv \
  --samples data/expression_samples.example.tsv \
  --outdir test_out03
```

Counts are normalized by the median-of-ratios size factor. When the sample sheet uses the control classes above, each supported graft contrast is estimated on its own. Otherwise each condition is compared with the intact or control samples inside that study. The test is a two-sided Welch t-test on log2(normalized count + 1), and p-values are adjusted across genes in that contrast. This is a screen of the candidate loci, not a substitute for a DESeq2 or edgeR model of a whole experiment.

The network correlates each characterized gene with every other gene in the same count matrix. An edge is kept at absolute Spearman correlation ≥ 0.7 with at least 6 samples (`--expression_min_correlation`, `--expression_min_samples`). Modules are the connected components of that neighborhood.

## Promoters

The genome FASTA has to be the same assembly as the GFF. The main pipeline stores the GFF and the CDS, not the chromosome sequence. Download that assembly (the accession is already in `conf/species.yaml`) and pass both files:

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
  --genome Ath.genomic.fna \
  --gff test_out03/01_raw_proteomes/Ath.gff3 \
  --outdir test_out03
```

The scan takes 1,500 bp upstream of the gene (`--expression_upstream`) on the transcribed strand. It counts AuxRE (`TGTCTC`), W-box (`TTGACC`), G-box (`CACGTG`), and GCC-box (`GCCGCC`) on both strands. A position written `12-` is on the opposite strand of the oriented promoter.

## Summary

`12_expression/expression_summary.tsv` has one row per characterized gene. It records how many catalog studies are ready for that species, the contrast with the smallest adjusted p-value, the coexpression module, and the promoter motifs. Columns stay empty when that analysis was not given an input.
