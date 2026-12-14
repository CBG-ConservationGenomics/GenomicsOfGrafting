# GraftingGeneFamilies

Nextflow pipeline for **plant gene-family analysis** in a grafting / scion–rootstock context.

It downloads proteomes and CDS for a set of species, QC’s them, gates annotation quality with BUSCO, builds orthogroups with OrthoFinder, pulls out families containing genes of interest, annotates those proteins, and computes protein % identity. Optionally it then links a bidirectional graft-outcome matrix to candidate sequence changes via ancestral reconstruction, selection, convergence, and divergence tests. The AlphaFold handoff is the last CPU step, so the GPU queue can be limited to families that ranking (or % identity, when evolutionary patterns are off) actually selects.

**Status:** v0.1 — the core workflow is implemented and has been run on the HPC (`curie`). `conf/server.config.example` is loaded on every run and already sets the eggNOG, InterProScan, and SignalP paths, 40 OrthoFinder threads, evolutionary patterns, and HyPhy. A finished production run through the AlphaFold handoff is still ahead.

---

## Goal (scientific)

Given:

1. A list of plant species  
2. Genes of interest (any of those species’ locus IDs)  
3. Optionally, a scion × rootstock graft-outcome matrix  

Produce:

- Clean, comparable proteomes and orthogroups  
- Gene families of interest with annotations and % identity  
- Codon alignments for selection tests  
- Ranked candidate sites/families associated with graft compatibility  
- A selective AlphaFold handoff, written last, for structure comparison on a GPU server  
- Expression of those genes in public graft-junction RNA-seq, kept as a separate workflow  

---

## Where we are

### Implemented

| Area | What’s in place |
|------|-----------------|
| **Engine** | Nextflow DSL2 (`main.nf`), conda env, `hpc` / `slurm` / `gpu` profiles |
| **Species config** | `conf/species.yaml` — Sly, Nbe, Ath, and Cpe, plus ten wider-test NCBI assemblies. `conf/local_genomes.yaml` maps ids to files already on the server |
| **Download** | NCBI Datasets or URL/local; proteins, CDS, GFF, and chromosome FASTA; auto-decompress gzip; reject HTML/empty files |
| **Protein QC** | One protein per gene (the longest), with the gene taken from the GFF3; haplotig filters; rename to `Sly\|Genus_species\|origID` + id map |
| **CDS QC** | Match retained proteins; trim transcript ORFs to protein sequence |
| **BUSCO gate** | Protein mode (`embryophyta_odb10`); exclude species below Complete % threshold (default 90%) |
| **OrthoFinder** | MSA mode; emits OGs, alignments, species tree, gene trees |
| **GOI selection** | Gene symbol or locus id, optionally with genus and species. A bare AGI, Solyc, Niben, or Cp locus names its species |
| **Candidate CDS check** | Optional characterized CDS FASTA. A resolved gene missing from that file is looked up in the CDS downloaded with the genome |
| **Codon MSAs** | Protein-alignment-guided projection of CDS (pal2nal-style) → `07_codon_alignments/` |
| **Annotation** | eggNOG-mapper, InterProScan, SignalP, DeepTMHMM on selected OG proteins |
| **% identity** | From OrthoFinder MSAs; reference = matched GOI (`auto`) or fixed species |
| **Report tables** | Polished family table + wide %ID-by-species |
| **Evolutionary patterns** | Graft outcomes plus selection, convergence, ancestral reconstruction, divergence, and candidate ranking |
| **AlphaFold** | Last CPU step: handoff limited to prioritized families; separate GPU ColabFold workflow; CPU structure comparison |
| **Expression** | Separate workflow. Study plan for public graft-junction RNA-seq, optional SRA download with FastQC/MultiQC, STAR alignment to each partner's genome with featureCounts gene counts (a heterograft's reads are assigned to a partner with EAGLE-RC and split into one column per species; gene names come from the GFF3), one heatmap and one Spearman neighborhood per experiment, and WGCNA when a study has at least 15 samples. Promoter motifs use the chromosome FASTA. Pages are copied into the curated report |

### Run / debug notes so far (HPC)

- Fixed Nextflow parse error: `emit: package` → `emit: handoff` (Groovy reserved word).  
- Fixed N. benthamiana 404: use Niben101 proteins under Sol Genomics `annotation/Niben101/`.  
- Fixed gzip-as-FASTA bug: decompress by magic bytes, not by staging filename.  
- Use **`-profile`** (one dash), not `--profile`.  
- Prefer **`-resume`** after module fixes so only invalidated steps re-run.

### Still to do / harden

- Finish a production run on `curie` with `-resume` through the curated report
- The loaded config uses `data/graft_outcomes.example.tsv`. Point `graft_matrix` at `data/graft_outcomes_11-09-2026.tsv` for a run that should use the dated outcomes table
- Set `--busco_download_path` when BUSCO should use the shared lineage cache
- Confirm the compute nodes reach biolib.com, where DeepTMHMM runs
- Check CDS completeness for Sly, Nbe, Ath, and Cpe from the QC reports
- AlphaFold: on the GPU box, run `workflows/alphafold.nf`. It uses a local `colabfold_batch` or pulls the ColabFold image. Tune `conf/gpu.config` for the queue
- Optional: ChimeraX/PyMOL scripts for structure differences

---

## Architecture overview

```text
┌───────────────────────────────── main.nf (CPU / HPC) ──────────────────────────────────┐
│                                                                                        │
│  species.yaml ──► DOWNLOAD (protein + CDS + GFF + chromosome FASTA)                    │
│                      │                                                                 │
│                      ├─► QC proteins ──► BUSCO gate ──► pass proteomes                 │
│                      └─► QC CDS (match protein IDs / trim ORFs)                        │
│                                      │                                                 │
│                                      ▼                                                 │
│                               OrthoFinder (-M msa)                                     │
│                                      │                                                 │
│                    ┌─────────────────┼─────────────────┐                               │
│                    ▼                 ▼                 ▼                               │
│              Select GOI OGs    Species tree      Protein MSAs                          │
│                    │                                   │                               │
│                    ├─► optional characterized CDS check                                │
│                    ├─► Codon MSAs (CDS ⊕ protein MSA)                                  │
│                    ├─► Annotate (eggNOG / IPS / SignalP / DeepTMHMM)                   │
│                    └─► % identity + tables                                             │
│                                      │                                                 │
│                                      ▼                                                 │
│                    optional evolutionary patterns (selection, ASR, convergence)        │
│                                      │                                                 │
│                                      ▼                                                 │
│                    AlphaFold handoff (fold_rank from ranking)                          │
│                                      │                                                 │
│                                      ▼                                                 │
│                    15_curated/index.html  ← browsable report of the tables             │
└────────────────────────────────────────────────────────────────────────────────────────┘
                    │                                      │
                    ▼                                      ▼
     workflows/alphafold.nf (GPU)           workflows/compare_structures.nf (CPU)
     ColabFold (high fold_rank first)       RMSD, substitutions, superimposed PDBs

   06_selected_orthogroups/gene_id_crosswalk.tsv + 01_raw_proteomes (CDS, GFF3, genome)
                                      │
                                      ▼
┌───────────────────────── workflows/expression.nf (CPU / HPC) ──────────────────────────┐
│                                                                                        │
│  graft_junction_rnaseq.tsv ──► study plan (ready / no_candidate / no_genome)           │
│                                      │                                                 │
│                                      ▼                                                 │
│               optional SRA/ENA download ──► FastQC + MultiQC (Read QC)                 │
│                                      │                                                 │
│                                      ▼                                                 │
│        quant plan: species per run (scion / rootstock, ENA organism)                   │
│                                      │                                                 │
│                                      ▼                                                 │
│        STAR index per species: genome + GFF3; every run aligned to each partner        │
│                                      │                                                 │
│                                      ▼                                                 │
│        heterograft: EAGLE-RC assigns each read to the partner genome it fits           │
│                                      │                                                 │
│                                      ▼                                                 │
│        featureCounts ──► counts by locus (heterograft: one column per species)         │
│                                      │                                                 │
│                    ┌─────────────────┼─────────────────┬────────────────┐              │
│                    ▼                 ▼                 ▼                ▼              │
│                Heatmaps       Spearman / WGCNA    Time courses    DE (after            │
│                                                                 control_class)         │
│                                      │                                                 │
│        promoter motifs (genome + GFF3) ──► expression_summary.tsv                      │
│                                      │                                                 │
│                                      ▼                                                 │
│        15_curated/  expression, Read QC, Spearman, WGCNA, time courses,                │
│                     and expression columns on candidates.html                          │
└────────────────────────────────────────────────────────────────────────────────────────┘
```

Secondary entrypoints:

| Workflow | Role |
|----------|------|
| `main.nf` | Full CPU pipeline |
| `workflows/graft_phenotype.nf` | Evolutionary patterns only (after OrthoFinder exists) |
| `workflows/alphafold.nf` | GPU folding |
| `workflows/compare_structures.nf` | Post-AF structure comparison |
| `workflows/expression.nf` | Public graft-junction RNA-seq (after the crosswalk exists): study plan, download, FastQC/MultiQC, STAR + featureCounts, heatmaps, Spearman, WGCNA, time courses, promoters |

Expression reads the characterized genes from `gene_id_crosswalk.tsv` and the public junction datasets in `data/graft_junction_rnaseq.tsv`. `--download_reads true` fetches the SRA FASTQs and runs FastQC and MultiQC. `--quantify true` aligns the reads to the genomes with STAR and counts them with featureCounts. The heatmap, Spearman network, Read QC page, and WGCNA page are copied to `15_curated/`. See [`docs/expression.md`](docs/expression.md).

---

## Default species

Configured in [`conf/species.yaml`](conf/species.yaml):

| ID | Species | Proteins | CDS |
|----|---------|----------|-----|
| **Sly** | *Solanum lycopersicum* | ITAG4.0 (Sol Genomics) | ITAG4.0_CDS.fasta |
| **Nbe** | *Nicotiana benthamiana* | Niben101 proteins (gzip) | Niben101 transcripts (ORF-trimmed in QC) |
| **Ath** | *Arabidopsis thaliana* | NCBI `GCF_000001735.4` | NCBI cds_from_genomic |
| **Cpe** | *Cucurbita pepo* | NCBI `GCF_002806865.2` | NCBI cds_from_genomic |

The same file also lists ten wider-test assemblies from NCBI: Zma, Mes, Cmo, Atr, Mdo, Tba, Jre, Pja, Llu, and Can.

IDs are renamed to:

```text
Sly|Solanum_lycopersicum|Solyc01g000570.3.1
```

so OrthoFinder and downstream tools keep species identity in the sequence header. Original IDs are retained in `*.id_map.tsv`. Every published file is named by that id (`Ath.proteins.faa`, `Ath.gff3`), so each id in `conf/species.yaml` and `conf/local_genomes.yaml` must be unique. A repeated id stops the run at startup and names the lines.

To read files that are already on the server, copy `conf/local_genomes.example.yaml` to `conf/local_genomes.yaml` and list each species id with its protein, CDS, and optional GFF path. The pipeline uses that file when it is present. It is not committed. A species in the file is staged from those paths. A species that is not listed is still downloaded from `conf/species.yaml`. An id that is not already in `conf/species.yaml` needs `genus` and `species` in the local file. If that species is already in the output directory, pass `--reuse_downloads false` once so the local files replace the earlier copy. Protein QC, BUSCO, and OrthoFinder run again with that download.

```yaml
- id: Nbe
  proteins: /data/proteomes/Niben.proteins.fasta
  cds: /data/proteomes/Niben.transcripts.fasta
  gff: /data/proteomes/Niben.gene_models.gff
```

---

## Pipeline stages (detail)

### 1–2. Download and protein QC

- Sources: `ncbi` | `url` | `local`  
- Each download writes `<species>.provenance.tsv`: the accession or URL, the file taken from the package, the organism and annotation the source reported, the protein count, and an MD5  
- An NCBI package whose organism does not match the configured genus stops the download  
- Gzip/bzip2 detected by magic bytes and decompressed  
- Keep one protein per gene, the longest. OrthoFinder and every later step read only that protein. The gene comes from the GFF3 CDS rows that name each protein (NCBI `XP_`/`NP_` ids), then from a gene or locus tag in the FASTA header, then from the protein id (`Solyc…`, `Niben…`). `id_map.tsv` records that gene in `gene_key` and where it came from in `gene_source`  
- Optionally drop alt-haplotig proteins (GFF/ID patterns)  
- Output: `results/01_raw_proteomes/`, `results/02_clean_proteomes/`
- If `<species>.proteins.faa`, `.cds.fna`, `.gff3`, and `.provenance.tsv` are already in `01_raw_proteomes/`, that species is not downloaded again. The chromosome FASTA is `<species>.genome.fna` in the same folder. When that file is missing, the next run fetches it without repeating the proteome download. `--reuse_downloads false` fetches them again and also re-runs protein QC, CDS QC, BUSCO, and OrthoFinder.
- If `<species>.clean.faa` and `<species>.id_map.tsv` are already in `02_clean_proteomes/`, protein QC is skipped. `--reuse_proteome_qc false` runs it again, and BUSCO, CDS QC, and OrthoFinder with it. An `id_map.tsv` without a `gene_source` column was written before one protein per gene used the GFF, so protein QC, CDS QC, BUSCO, and OrthoFinder run again.

### 3. CDS QC

- Retain CDS matching cleaned proteins via id map  
- If the download is cDNA/transcript (Nben), find the ORF that translates to the protein  
- Output: `results/03_clean_cds/`
- If `<species>.cds_qc_report.tsv` is already in `03_clean_cds/`, CDS QC is skipped and `<species>.clean.cds.fna` is reused when it exists. `--reuse_cds_qc false` runs it again, and the candidate CDS check and codon alignments with it.

### 4. BUSCO gate

- Mode: proteins; default lineage `embryophyta_odb10` (overridable per species)  
- Metric: **Complete %** = Single + Duplicated  
- Default threshold: **90%** (`--busco_min_complete`)  
- Failing species are excluded from OrthoFinder onward  
- Pipeline errors if fewer than `--busco_min_species` (default 2) pass  
- Output: `results/04_busco/`
- If `04_busco/<species>/<species>.busco_metrics.tsv` and `busco_status.txt` are already present, BUSCO is not run again for that species. The saved pass/fail is reused, so change `--busco_min_complete` only with `--reuse_busco false`. That flag also runs OrthoFinder again.
- A later step is skipped only when its published files are already in `--outdir` and still match the inputs of this run. OrthoFinder is reused from the newest complete `05_orthofinder/OrthoFinder/Results_*` directory, and only when that directory lists the species this run will include. Selection is reused only when it recorded the current gene list. The evolutionary-pattern ranking is reused only when it recorded the current graft table and the same orthogroups. Percent identity, the family tables, the selected proteins, annotations, the AlphaFold handoff, and the curated report are reused only for that same orthogroup set. A removed family is not kept, and a missing selected-orthogroup table is not treated as a match. The candidate CDS check is reused only when selection and CDS QC are reused and its first line is `pass`. Deleting `05_orthofinder` runs OrthoFinder again and does not keep selection, identity, the family tables, the ranking, the handoff, or the curated report from the previous orthogroup ids. The first resume after these checks were added selects orthogroups again and, when evolutionary patterns are on, calculates the ranking again, so those steps can record the gene list and the graft table. `--reuse_outputs false` runs every step again.

### 5. OrthoFinder

- `-M msa` so MSAs exist for %ID and codon projection  
- Emits orthogroups, MSAs, rooted species tree, gene trees  
- Output: `results/05_orthofinder/`

### 6. Genes of interest → orthogroups

Input file (`data/genes_of_interest.txt` or your list). Each line is the functionally characterized gene and the species it was described in:

```text
WOX4	Solanum lycopersicum
AT1G46480	Arabidopsis thaliana
IAA12 (AT1G04550)	Arabidopsis thaliana
XP_023545678.1	Cucurbita pepo
```

| Column | Meaning |
|--------|---------|
| 1 | Gene symbol (`WOX4`), locus ID (`Solyc04g078650`, `AT1G46480`), or a symbol with its locus in parentheses (`IAA12 (AT1G04550)`). The locus in parentheses is used as written, and the symbol becomes the display name |
| 2 | Genus and species (`Solanum lycopersicum`). A short id such as `Sly` is also accepted. A gene symbol after the species is ignored |

A locus id can stand alone. `At1g46480` is Arabidopsis, `Solyc04g078650` is tomato, a `Niben` id is *N. benthamiana*, and a locus that starts with `Cp` is *C. pepo*. `data/genes_of_interest.txt` is the file the pipeline reads. `data/genes_of_interest_11-09-2026.tsv` is a dated copy with a species on every line. `data/genes_of_interest_12-12-2026.txt` is 65 Arabidopsis genes, as `SYMBOL (AGI)<TAB>Arabidopsis thaliana`; pass it with `--genes_of_interest`.

Symbols and locus IDs are normalized before they are compared with the annotation. `Solyc04g078650` matches the protein `Solyc04g078650.4.1`. A dotted BAC gene name such as `F8D20.60` stays whole, so the clone name is not shared by every gene on that BAC. An AGI id such as `AT4G35550` stays on the gene whose `locus_tag` is that id. A species prefix is removed (`SlWOX4` is searched as `WOX4`, and `GH9B3` matches the synonym `ATGH9B3`). A symbol matches a GFF gene symbol when the annotation has one. It also matches a functional description that uses the expanded family name and the same number: ITAG stores tomato WOX4 as “wuschel related homobox 4”, with no `WOX4` token. A `-like` name is not matched to a different number (`WRKY70-like` does not become WRKY80). The protein that matched is stored as `reference_member` and is the reference for % identity, the family table, and AlphaFold pairs. How each name resolved is written to `gene_id_crosswalk.tsv`. If several literature genes fall in one orthogroup, the first one in this file is the reference. A characterized gene that OrthoFinder left unassigned is still selected, under an `UNASSIGNED_` id, so annotation can run on that protein.

#### Optional characterized CDS check

Gene names can resolve to the wrong locus. To check that, pass a FASTA of the CDS that was characterized, one sequence per candidate, from the species it was described in:

```text
>WOX13	Arabidopsis thaliana AT4G35550.1 TAIR10
ATGG...
```

The gene name and the rest of the header are separated by a tab. After the tab, spaces separate the genus and species, the locus id, and the annotation name. The species is `Arabidopsis thaliana`. `AT4G35550.1` and `TAIR10` are not part of the species. The record matches a candidate listed as `WOX13` or as `AT4G35550`. A species is required when the same symbol is listed for more than one species. `data/candidate_cds.example.fna` uses this layout and holds the CDS for WOX13, GH9B3, VND7, and PAT1.

The pipeline translates that CDS and aligns it to the cleaned annotation protein chosen for the gene. It also aligns the nucleotides to the cleaned annotation CDS. NCBI `cds_from_genomic` records (`lcl|NC_..._cds_NP_195280.1_1`, with `[protein_id=NP_195280.1]`) are renamed to the same cleaned id as that protein. A terminal stop codon is ignored. Both identities default to a 98% minimum (`--candidate_cds_min_protein_identity`, `--candidate_cds_min_cds_identity`). Lower the CDS threshold when the published cDNA and the genome annotation differ by synonymous substitutions.

The genome download already fetches the whole CDS for each species. For Arabidopsis that file is the TAIR10.1 CDS from NCBI assembly `GCF_000001735.4`, published as `01_raw_proteomes/Ath.cds.fna`. A candidate that is not in `--candidate_cds` is looked up in that file. An AGI name matches `[locus_tag=AT4G35550]` or `[db_xref=TAIR:AT4G35550]`. A protein accession matches `[protein_id=NP_195280.1]` and selects one isoform when the locus has several. The other genes in the file stay out of the report. A sequence supplied in `--candidate_cds` is still the one that is compared.

The report is `results/06_selected_orthogroups/candidate_cds_check.tsv`.

| status | Meaning |
|--------|---------|
| `match` | Annotation CDS and protein both meet the thresholds |
| `cds_mismatch` | Protein matches; CDS identity is below the threshold |
| `mismatch` | Protein identity is below the threshold. This is still a mismatch when the annotation CDS is missing |
| `missing_annotation_cds` / `missing_annotation_protein` | The resolved id is absent from the cleaned sequences |
| `no_reference` | This candidate is absent from the characterized FASTA and from the downloaded CDS |
| `unmatched_header` | This sequence is not in the gene list. It is recorded and does not stop the run |
| `ambiguous_header` / `duplicate_header` | The FASTA record matches more than one protein, or the same candidate twice |
| `bad_cds` | The characterized sequence is not a translatable CDS |
| `unresolved` | The gene name was not found in the annotation |

Two names for one locus, such as GH9B3 and CEL3 for `AT1G71380`, share that one CDS when both resolved to the same protein. With `--candidate_cds_strict true` (the default), a mismatch, a bad sequence, or a header that matches more than one protein stops the run before functional annotation. `no_reference` also stops the run when `--candidate_cds_require_all true` (the default). A sequence for a gene that was not requested does not. Set `--candidate_cds_strict false` to write the report and continue.

Output: `results/06_selected_orthogroups/`

### 7. Codon alignments

For each selected OG, project CDS onto the OrthoFinder protein MSA:

```text
protein MSA:  M K T - F V
CDS:          ATGAAA ACT   TTCGTT
codon MSA:    ATGAAA ACT --- TTCGTT
```

Output: `results/07_codon_alignments/OG*.codon.fna` and `codon_alignment_report.tsv`.  
Alignment headers are matched to cleaned CDS even when OrthoFinder has rewritten `|` as `_`, kept only the accession, or stored an internal id (`0_42`) in `SequenceIDs.txt`. An `UNASSIGNED_` orthogroup has no protein MSA, so its report status is `unassigned_no_alignment`.  
Used by HyPhy when `--run_hyphy true`.

### 8. Functional annotation

Run on **selected OG proteins only** (not whole proteomes):

- eggNOG-mapper  
- InterProScan  
- SignalP  
- DeepTMHMM  

Toggle with `--run_eggnog false`, etc. Point DB/tool installs with `--eggnog_data_dir`, `--interproscan_dir`, `--signalp_bin`.

### 9. % identity and tables

- Pairwise identity of every protein in the alignment, not only the species mean. Square matrices are in `results/08_percent_identity/identity_matrices/`. The characterized protein is the first row and column.  
- Summary %ID versus that protein is still in `summary_percent_identity.tsv`  
- Main table: `results/13_tables/gene_families_of_interest.tsv`  
- Wide table: `gene_families_pctid_by_species.tsv`. `best_pct_id_*` is the closest protein from that species to the reference. `mean_pct_id_*` is still the average of every homolog from that species.

Stages 10 and 11 always run in this order on the CPU: evolutionary patterns first, AlphaFold handoff last. Folding itself stays on the GPU.

### 10. Evolutionary patterns (optional; before the AlphaFold handoff)

Enable with `--run_evolutionary_patterns true` or run `workflows/graft_phenotype.nf` after OrthoFinder. `--run_graft_phenotype true` is the older name for the same switch.

Runs **before** the AlphaFold handoff so selection, convergence, ancestral reconstruction, and divergence can prioritize what to fold.

Input matrix: `data/graft_outcomes_11-09-2026.tsv`

```text
Rootstock,Scion,success
Solanum lycopersicum,Nicotiana benthamiana,TRUE
Arabidopsis thaliana,Solanum lycopersicum,FALSE
```

`success` is `TRUE` or `FALSE`. Names are scientific names. Only the species in the current run are compared, and `09_evolutionary_patterns/traits/analyzed_species.tsv` records each of those species and whether the graft table has an entry for it.

Analyses:

| Analysis | Role |
|----------|------|
| Lineage + pair traits | “Broad scion/rootstock,” reciprocity, phenotype-shift branches |
| IQ-TREE `-asr` | AA changes; flag those on phenotype-shift branches |
| Pair divergence + partial Mantel | Does protein divergence predict failure **beyond** species relatedness? |
| HyPhy (BUSTED, aBSREL, MEME, RELAX) | Selection on codon MSAs (foreground = broad-grafting tips). HyPhy is in `conf/environment.yml` |
| PCOC / CSUBST | Convergence. The step pulls `carinerey/pcoc` and the CSUBST Biocontainer when those programs are not already on PATH |
| Ranking | `graft_candidate_ranking.tsv` → feeds AlphaFold handoff priority |

Details: [`docs/graft_phenotype.md`](docs/graft_phenotype.md).

### 11. AlphaFold handoff (optional; last analysis step)

1. **CPU** (`main.nf`, after evolutionary patterns when that flag is on): writes `results/11_alphafold_inputs/alphafold_inputs/`  
   (`sequences/`, `manifest.tsv` sorted by `fold_rank`, `og_priority.tsv`, `pairs.tsv`). The `08_` folder name is unchanged; it is published after `09_evolutionary_patterns/`.  
2. **GPU** (`workflows/alphafold.nf -profile gpu`): ColabFold (fold high `fold_rank` first)  
3. **CPU** (`workflows/compare_structures.nf`): CA RMSD, substitution list + pLDDT → `12_structure_comparison/`  

Shrink the GPU queue with `--af_max_ogs 20` or `--af_min_priority_score 5` (requires `--run_evolutionary_patterns true`).

See [`docs/alphafold_plan.md`](docs/alphafold_plan.md).

**Functional domains on structures:** map SignalP / InterProScan / DeepTMHMM / N-glycosylation sequons onto AF residue numbers; flag scion–rootstock substitutions inside those features; prepare AF-Multimer jobs for scion ligand × rootstock receptor. Also: multimer interface PAE/contacts, defense surface RSA, curated sites via OrthoFinder MSA. See [`docs/structure_feature_mapping.md`](docs/structure_feature_mapping.md).

### 12. Curated report

Written at the end of `main.nf` to `results/15_curated/`. Open `index.html` in a browser to search, sort, and expand each orthogroup. The OrthoFinder species tree is drawn at the top of the family table. The Name column is the gene symbol written with the characterized species. Best interspecific %ID is the closest protein from another species, and Features counts InterPro domains, a signal peptide, and transmembrane helices. Open a family to see its pairwise identity heatmap beside that family's OrthoFinder gene tree. The drawing uses the resolved gene tree when OrthoFinder wrote one (`Resolved_Gene_Trees`), and the tree in `Gene_Trees` otherwise. Rows follow that tree from top to bottom. The counts at the top are literature genes placed in an orthogroup, species included in the job, proteomes fetched from NCBI or a URL (a local file is not counted), and the time from job start until the report was written. `genomes.html` shows proteins and CDS per genome, a BUSCO composition bar, and a BUSCO heatmap. `protein_alignments.html` shows the OrthoFinder amino-acid alignment for each selected orthogroup. The candidate gene id is highlighted and listed first on that page and on the codon alignment. Checkboxes show or hide InterPro domains, SignalP signal peptides, DeepTMHMM transmembrane helices, and N-glycosylation sequons when those predictions exist. `codon_alignments.html` shows each CDS alignment projected onto that protein MSA, with the same checkboxes. `structures.html` opens AlphaFold models in Mol*. Choose the model files, or the superimposed PDBs plus the reference model, and color them by pLDDT, by those same domain tracks, or by amino-acid differences. The `tables/` folder holds copies of the family table, the wide % identity table, and, when those steps ran, the graft ranking, BUSCO summary, codon report, and AlphaFold queue.

---

## How to run

### Server paths and options

Database paths, OrthoFinder threads, the candidate CDS file, evolutionary patterns, and HyPhy are in `conf/server.config.example`. The pipeline loads that file. A flag on the command line still overrides it, which is how each run picks its own `--outdir`.

### Main pipeline (HPC)

```bash
conda env create -f conf/environment.yml   # or rely on -profile conda
export NXF_OPTS='-Xms1g -Xmx8g'

screen -L nextflow run main.nf -profile hpc,conda --outdir test_out8
```

`conf/server.config.example` supplies the gene list, `data/candidate_cds.example.fna`, the graft table, HyPhy, and the database paths. Copy `conf/local_genomes.example.yaml` to `conf/local_genomes.yaml` when the protein, CDS, and GFF files are already on the server. A new run with the same `--outdir` skips steps that already published their files. `-resume` still continues a task that was killed before it could publish:

```bash
screen -L nextflow run main.nf -profile hpc,conda --outdir test_out8 -resume
```

### Standalone evolutionary patterns (after OrthoFinder exists)

```bash
nextflow run workflows/graft_phenotype.nf -profile hpc,conda \
  --graft_matrix data/graft_outcomes_11-09-2026.tsv \
  --species_tree results/05_orthofinder/OrthoFinder/Results_*/Species_Tree/SpeciesTree_rooted.txt \
  --og_list results/06_selected_orthogroups/selected_orthogroups.txt \
  --alignments_dir results/05_orthofinder/OrthoFinder/Results_*/MultipleSequenceAlignments \
  --outdir results
```

### AlphaFold on the GPU server

```bash
rsync -av results/11_alphafold_inputs/alphafold_inputs/ gpu:/data/handoff/alphafold_inputs/

nextflow run workflows/alphafold.nf -profile gpu \
  --alphafold_inputs /data/handoff/alphafold_inputs \
  --outdir alphafold_results
```

Run that from the pipeline checkout. A `colabfold_batch` on `PATH` is used as-is. Otherwise the task runs `ghcr.io/sokrypton/colabfold:1.6.0-cuda12` with Docker (`--gpus all`) or Singularity/Apptainer (`--nv`). AlphaFold weights are downloaded once into `colabfold_cache` next to the run; `--colabfold_cache` points that directory at a shared disk. The GPU driver needs to support CUDA 12.

A GPU node that cannot open `https://ghcr.io` fails the pull with `connection refused`. Pull the image somewhere that can reach the registry, copy the file to the GPU server, and resume with `--colabfold_image` set to that `.sif`:

```bash
apptainer pull colabfold_1.6.0-cuda12.sif docker://ghcr.io/sokrypton/colabfold:1.6.0-cuda12
```

Folding also calls the ColabFold MSA server. `--af_msa_mode single_sequence` skips that search. Those models are less reliable than models built from an MSA.

Then compare structures on CPU:

```bash
nextflow run workflows/compare_structures.nf -profile hpc,conda \
  --alphafold_inputs results/11_alphafold_inputs/alphafold_inputs \
  --alphafold_models alphafold_results/models \
  --alignments_dir results/05_orthofinder/OrthoFinder/Results_*/MultipleSequenceAlignments \
  --outdir results
```

### Graft-junction expression (after the crosswalk exists)

`workflows/expression.nf` is not part of `main.nf`. It reads `gene_id_crosswalk.tsv` and `selected_orthogroups.tsv` from the main run, and the study catalog in `data/graft_junction_rnaseq.tsv`. Studies are never merged. The first command only writes the study plan:

```bash
nextflow run workflows/expression.nf -profile hpc,conda \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --outdir test_out8
```

`14_expression/study_plan.tsv` marks each catalog row `ready`, `no_candidate`, `no_genome`, or `deferred`. To download one ready study and quantify it, add `--download_reads true` and `--quantify true`. Each species' chromosome FASTA and GFF3 are read from `01_raw_proteomes/`. `--quant_species` names the species for a run whose sample sheet and ENA record do not. The first quantified run builds a conda environment from `conf/expression.yml`, and the first heterograft builds `eagle-rc` from `conf/eagle.yml` (this step downloads the EAGLE source from GitHub).

```bash
nextflow run workflows/expression.nf -profile hpc,conda -resume \
  --crosswalk test_out8/06_selected_orthogroups/gene_id_crosswalk.tsv \
  --families test_out8/06_selected_orthogroups/selected_orthogroups.tsv \
  --download_reads true \
  --expression_studies melnyk2018 \
  --quantify true \
  --quant_species Ath \
  --outdir test_out8
```

FASTQs go to `14_expression/reads/`. Each ENA URL is tried as https, then http, then ftp, and a partial file is continued. STAR builds one index per species from `01_raw_proteomes/<species>.genome.fna` and `<species>.gff3`, and every run is aligned to the genome of each of its partners. A heterograft whose `scion` and `rootstock` name two configured species is aligned to both genomes, EAGLE-RC assigns each read to the genome it fits, and it becomes one count column per species. A homograft is counted from the same STAR alignment without that step. featureCounts counts uniquely mapped reads on the exons of each GFF3 gene, in `gene_counts.tsv`. `expression.html` is one heatmap per study and species: the heading names the species, and the rows are the characterized genes of that species, colored by log2(CPM + 1). A dot means that locus was not in the count matrix. `timecourse.html` compares the z-scored shape of an orthogroup across species at the hours both studies measured. A missing hour is filled in only between neighboring samples at most 48 hours apart, and that point is not part of the correlation. `network.html` is the Spearman page. It draws that correlation neighborhood for the same counts: one study and species at a time, named in the study menu and in the caption, a characterized gene or neighborhood in focus, and a control for how many of the strongest links to show. That graph is not a WGCNA module. Both pages are copied to `15_curated/`. When reads are downloaded, FastQC and MultiQC write `expression_qc.html` (navigation label Read QC): reads per sample, and, if quantification also ran, STAR's uniquely mapped percent and the reads featureCounts assigned to genes. That page is copied to `15_curated/` as well. A count matrix supplied with `--counts` does not invent those FASTQ checks. WGCNA runs in R on each study that has at least 15 samples (`--wgcna_min_samples`), one study at a time, and writes `wgcna.html`. The page lists which studies ran, which were skipped, the module of each characterized gene, and the eigengene correlations. It also draws each module from the signed adjacency at the soft-threshold power chosen inside that study. Grey is unassigned and is not linked. `wgcna_edges.tsv` holds those edges. The first WGCNA run builds a conda environment from `conf/wgcna.yml`. A smaller study is skipped and listed. The Spearman page stays in place.

Differential expression runs on those counts only after `control_class` is filled. Copy `sample_manifest.generated.tsv`, set each union or flank sample to `intact`, `wound`, `homograft`, `compatible_heterograft`, or `incompatible_heterograft`, and resume with `--sample_manifest`. Contrasts stay separate. They are not pooled into one graft-versus-control test. The Spearman page does not use that column. WGCNA still writes modules without it, and writes the eigengene-versus-class table once the column is filled. Promoter motif counts use `01_raw_proteomes/<species>.genome.fna` and the GFF from that same assembly. When `15_curated/candidates.html` already exists, this workflow rewrites it so each family shows that gene's strongest contrast, Spearman neighborhood, and promoter counts beside the sequence differences and the structure comparison. Details are in [`docs/expression.md`](docs/expression.md).

---

## Important parameters

These defaults come from `nextflow.config`. `conf/server.config.example` is loaded on every run and replaces several of them: it sets the candidate CDS example, 40 OrthoFinder threads, evolutionary patterns, HyPhy, and `data/graft_outcomes.example.tsv`. A flag on the command line still wins.

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `--genes_of_interest` | `data/genes_of_interest.txt` | `gene<TAB>Genus species` for each characterized gene |
| `--candidate_cds` | unset | Characterized CDS FASTA. Candidates missing from it are looked up in the downloaded genome CDS |
| `--candidate_cds_min_protein_identity` | `98` | Minimum identity between the CDS translation and the annotation protein |
| `--candidate_cds_min_cds_identity` | `98` | Minimum identity between the characterized CDS and the annotation CDS |
| `--candidate_cds_require_all` | `true` | Every resolved candidate must have a reference CDS |
| `--candidate_cds_strict` | `true` | Stop the run when the check fails |
| `--species_yaml` | `conf/species.yaml` | Species / download config |
| `--local_genomes` | `conf/local_genomes.yaml` when that file exists | Species ids and local protein, CDS, and GFF paths |
| `--reuse_outputs` | `true` | Skip a step whose published files match this run. A changed gene list, species list, or graft table repeats the steps that read it |
| `--reuse_downloads` | `true` | Skip download when that species is already in `01_raw_proteomes/`. False also repeats protein QC, CDS QC, BUSCO, and OrthoFinder |
| `--reuse_proteome_qc` | `true` | Skip protein QC when `02_clean_proteomes/` already has the cleaned FASTA and id map. False also repeats CDS QC, BUSCO, and OrthoFinder |
| `--reuse_cds_qc` | `true` | Skip CDS QC when `03_clean_cds/` already has the QC report. False also repeats the candidate CDS check and codon alignments |
| `--reuse_busco` | `true` | Skip BUSCO when that species already has metrics and a pass/fail status. False also repeats OrthoFinder |
| `--busco_min_complete` | `90` | Min Complete % to keep a species |
| `--busco_lineage` | `embryophyta_odb10` | Default BUSCO lineage |
| `--reference_species_id` | `auto` | Fallback species if the characterized protein is absent from the alignment |
| `--build_codon_alignments` | `true` | Build codon MSAs from CDS + protein MSAs |
| `--run_evolutionary_patterns` | `false` | Selection, convergence, ancestral reconstruction, and divergence; runs before the AF handoff. `--run_graft_phenotype` is the older name |
| `--graft_matrix` | `data/graft_outcomes_11-09-2026.tsv` | Rootstock, scion, and TRUE/FALSE success. The loaded server example replaces this with `data/graft_outcomes.example.tsv` |
| `--run_hyphy` | `false` | Selection tests (needs codon MSAs). HyPhy comes from the pipeline conda env |
| `--run_asr` | `true` | IQ-TREE ancestral reconstruction |
| `--run_convergence` | `true` | PCOC and CSUBST; images are pulled if the programs are not on PATH |
| `--pcoc_image` | `carinerey/pcoc` | PCOC image used by the convergence step |
| `--csubst_image` | `quay.io/biocontainers/csubst:1.14.4--py311h04f3980_0` | CSUBST image used by the convergence step |
| `--prepare_alphafold` | `true` | Write the AF handoff as the last CPU step |
| `--af_min_priority_score` | `0` | Min phenotype score to stage an OG |
| `--af_max_ogs` | `0` | Cap OGs sent to GPU (`0` = no cap) |
| `--orthofinder_threads` | `16` | OrthoFinder CPUs. The hpc profile sets 32, and the loaded example sets 40 |
| `--eggnog_cpus` | profile default | CPUs for `emapper.py` (`24` on `-profile hpc`) |
| `--eggnog_extra` | empty | Extra `emapper.py` args, e.g. faster Diamond search |
| `--expression_use` | `rna-seq` | Which catalog rows `workflows/expression.nf` keeps. Add others with `rna-seq,near` |
| `--wgcna_min_samples` | `15` | Minimum samples in one study and species before WGCNA runs. A smaller group is skipped |
| `--expression_min_correlation` | `0.7` | Absolute Spearman correlation kept on the Spearman page |
| `--expression_min_samples` | `6` | Minimum samples for a Spearman edge |
| `--download_reads` | `false` | Fetch SRA FASTQs for the expression workflow and run FastQC and MultiQC |
| `--quantify` | `false` | STAR alignment to `01_raw_proteomes/<species>.genome.fna` and featureCounts on that species' GFF3. A heterograft's reads are assigned to a partner with EAGLE-RC |
| `--quant_species` | `''` | Species id for a run whose scion, rootstock, ENA organism, and study species are all unknown |
| `--eagle_rc` | `''` | Path to a built `eagle-rc`. Empty builds it once from `--eagle_commit` into `14_expression/tools/` |

Database paths and any of the options above can be set in `conf/server.config.example`. The matching flags are `--eggnog_data_dir`, `--interproscan_dir`, `--signalp_bin`, `--deeptmhmm_bin`, `--busco_download_path`, and `--usalign_bin`.

---

## Main outputs

Folders are numbered in the order the analyses run, and `15_curated/` is written last. An output directory from before this numbering (`02b_busco`, `11_curated`, …) uses the old names, which the reuse checks do not find, so start a new `--outdir`. To keep downloaded RNA-seq reads, copy the old `12_expression/reads` to `14_expression/reads` in the new directory first.

| Path | Contents |
|------|----------|
| `01_raw_proteomes/` | Downloaded proteins, CDS, GFF, chromosome FASTA (`*.genome.fna`), and `*.provenance.tsv` |
| `02_clean_proteomes/` | QC’d proteins + id maps |
| `03_clean_cds/` | QC’d CDS matching proteins |
| `04_busco/` | BUSCO summaries + pass/fail gate logs |
| `05_orthofinder/` | Orthogroups, MSAs, species/gene trees |
| `06_selected_orthogroups/` | GOI orthogroups, member FASTA, `gene_id_crosswalk.tsv`, and `candidate_cds_check.tsv` when `--candidate_cds` is set |
| `07_codon_alignments/` | Codon MSAs for selected OGs |
| `08_percent_identity/` | Identity to the reference, plus an all-by-all matrix for each family |
| `09_evolutionary_patterns/` | Selection, convergence, ancestral reconstruction, divergence, and ranking |
| `10_annotation/` | eggNOG / InterProScan / SignalP / DeepTMHMM |
| `11_alphafold_inputs/` | GPU handoff package (after the evolutionary patterns) |
| `12_structure_comparison/` | RMSD, substitutions, superimposed PDBs (after GPU folding) |
| `13_tables/` | Polished family tables |
| `14_expression/` | Graft-junction study plan, candidate gene targets, expression heatmaps, the Spearman neighborhood, the WGCNA module page and `wgcna_edges.tsv`, and other expression results when counts or a genome are provided |
| `15_curated/` | Family report (`index.html`), genomes, protein and codon alignments, structure viewer and comparisons (`structures.html`, `structure_comparisons.html`), candidates (`candidates.html`), and the expression pages (`expression.html`, `expression_qc.html` as Read QC, `timecourse.html` as Time courses, `network.html` as Spearman, `wgcna.html`) |

---

## Project layout

```text
GraftingGeneFamilies/
├── main.nf                          # Primary CPU pipeline
├── nextflow.config                  # Params + profiles
├── conf/
│   ├── species.yaml                 # Species, URLs, accessions, BUSCO lineage
│   ├── local_genomes.example.yaml   # Copy to local_genomes.yaml for files on this machine
│   ├── environment.yml              # Conda dependencies
│   ├── expression.yml               # STAR, featureCounts, samtools, FastQC, and MultiQC for the expression workflow
│   ├── deeptmhmm.yml                # pybiolib client for DeepTMHMM on BioLib
│   ├── eagle.yml                    # htslib and a compiler; eagle-rc is built here for heterograft reads
│   ├── wgcna.yml                    # R and WGCNA for studies with enough samples
│   ├── hyphy.yml                    # Optional standalone HyPhy env; the pipeline uses environment.yml
│   ├── server.config.example       # Database paths and run options, loaded by nextflow.config
│   ├── base.config / hpc.config / gpu.config
├── modules/local/                   # Nextflow process modules
├── subworkflows/local/
│   └── graft_phenotype.nf
├── workflows/
│   ├── alphafold.nf                 # GPU folding
│   ├── compare_structures.nf        # Post-AF comparison
│   ├── expression.nf                # Public graft-junction expression
│   └── graft_phenotype.nf           # Standalone evolutionary patterns
├── bin/                             # Python helpers (on PATH in Nextflow)
├── lib/ReuseHolder.groovy           # Holds the reuse plan main.nf reads at start
├── data/
│   ├── genes_of_interest.txt        # Gene list the pipeline reads
│   ├── genes_of_interest_11-09-2026.tsv
│   ├── genes_of_interest_12-12-2026.txt   # 65 Arabidopsis genes, symbol (AGI)
│   ├── candidate_cds.example.fna    # WOX13, GH9B3, VND7, and PAT1
│   ├── grafting_candidates.txt      # Your GOI list on the server
│   ├── graft_outcomes.example.tsv
│   ├── graft_outcomes_11-09-2026.tsv
│   ├── graft_junction_rnaseq.tsv    # Public junction RNA-seq catalog
│   └── expression_samples.example.tsv
├── docs/
│   ├── alphafold_plan.md
│   ├── expression.md
│   ├── graft_phenotype.md
│   ├── pipeline_status.md
│   └── structure_feature_mapping.md
└── assets/empty.tsv
```

---

## Server prerequisites

| Component | Notes |
|-----------|--------|
| Nextflow ≥ 23.04 | Installed on `curie` (25.10.3). The config loads `conf/server.config.example` directly so that version can parse it |
| Conda env | `conf/environment.yml` (OrthoFinder, BUSCO, IQ-TREE, HyPhy, Biopython, …). `-profile conda` uses conda, not mamba |
| eggNOG DB | `--eggnog_data_dir` |
| InterProScan | `--interproscan_dir` |
| SignalP 6 | Licensed binary; `--signalp_bin` |
| BUSCO lineages | Prefer shared `--busco_download_path` |
| DeepTMHMM | Runs on BioLib through `pybiolib` from `conf/deeptmhmm.yml`, so the annotation node needs internet. `--deeptmhmm_bin` names a local DeepTMHMM command that takes `--fasta` and `--output-dir` instead. The step fails when no topologies come back |
| ColabFold | GPU server. A host `colabfold_batch` is used when it is installed. Otherwise `workflows/alphafold.nf` pulls `ghcr.io/sokrypton/colabfold:1.6.0-cuda12` with Docker or Singularity/Apptainer and stores weights in `colabfold_cache` |
| PCOC / CSUBST | Pulled during the convergence step (`carinerey/pcoc` and the CSUBST Biocontainer) when Docker or Singularity/Apptainer is available. The summary records a failed row if the pull cannot run |
| USalign | TM-score in structure comparison. Installed by `conf/environment.yml` (`-profile conda`) |

---

## Design choices (short)

- **Nextflow** for HPC resume, profiles, and process isolation  
- **ITAG / Niben community IDs** so GOI lists stay human-readable  
- **BUSCO gate** before OrthoFinder so bad annotations don’t pollute families  
- **Annotate selected OGs only** to save InterProScan/eggNOG time  
- **Optional characterized CDS check** so a gene-name match is confirmed against the sequence from the species where that gene was described
- **Codon MSAs from protein MSAs** so HyPhy uses the same homology hypothesis as OrthoFinder  
- **AlphaFold handoff last** so evolutionary-pattern ranking can drop low-priority families before anything is staged for the GPU  
- **AlphaFold split CPU/GPU** so OrthoFinder and folding don’t fight for resources  
- **Phenotype tests control for phylogeny** (shift branches, partial Mantel, HyPhy foregrounds) rather than raw residue counting  
- **Expression stays a separate workflow** so a public RNA-seq download stays off the OrthoFinder path. Studies stay separate. The Spearman page is a correlation neighborhood. WGCNA runs when a study has at least 15 samples and draws its own modules from signed adjacency

---

## Suggested next steps

1. Point `graft_matrix` in `conf/server.config.example` at `data/graft_outcomes_11-09-2026.tsv` for a run that should use the dated outcomes. Evolutionary patterns and HyPhy are already on in that file
2. Set the BUSCO download cache and the DeepTMHMM path in that same file when those installs are ready
3. Complete a `-resume` run through the curated report
4. After the CPU pipeline finishes, sync the AlphaFold handoff (its last output) to the GPU server and fold prioritized pairs
5. Iterate on candidates that are (a) on phenotype-shift branches, (b) significant beyond species distance, and (c) structurally plausible in AF comparisons

Questions or design changes: adjust `conf/species.yaml` and `nextflow.config` first — most behavior is parameterized there.
