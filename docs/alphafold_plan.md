# AlphaFold integration (two-stage + CPU comparison)

Paths below are under `--outdir`. That parameter defaults to `results`. The commands in the README use `test_out8`, which is one run directory on the cluster. The folder names (`11_alphafold_inputs/`, `12_structure_comparison/`, `15_curated/`) are the same in either directory.

## Recommended design

```text
CPU server (main.nf)
  … → gene family tables
  → evolutionary patterns (selection, convergence, ASR, divergence)
  → 11_alphafold_inputs/   handoff ranked by that evidence
        ↓ rsync
GPU server (workflows/alphafold.nf)
  → ColabFold models (fold high fold_rank first)
        ↓ rsync models back
CPU server (workflows/compare_structures.nf)
  → RMSD, substitutions mapped to structure, optional TM-score
```

## 1. CPU handoff (`main.nf`)

Runs **after** `--run_evolutionary_patterns` when that flag is on, so
`graft_candidate_ranking.tsv` can prioritize which OGs to stage.

Writes `results/11_alphafold_inputs/alphafold_inputs/`:

| File | Purpose |
|------|---------|
| `sequences/*.fasta` | The characterized protein and its closest ortholog in each other species |
| `manifest.tsv` | What to fold (sorted by `fold_rank`) |
| `og_priority.tsv` | OG-level phenotype scores used for ranking |
| `pairs.tsv` | Reference ↔ ortholog pairs for comparison |
| `README.txt` | GPU instructions |

Params: `--prepare_alphafold`, `--af_input_mode`, `--af_min_pct_id`,
`--af_max_models_per_og`, `--af_min_priority_score`, `--af_max_ogs`.

Priority score (from `rank_graft_candidates.py`) rewards ASR substitutions on
phenotype-shift branches, divergence beyond relatedness, HyPhy hits, and
convergence. Use `--af_max_ogs 20` or `--af_min_priority_score 5` to shrink the
GPU queue.

## 2. GPU folding (`workflows/alphafold.nf`)

```bash
rsync -av results/11_alphafold_inputs/alphafold_inputs/ gpu:/data/handoff/alphafold_inputs/
nextflow run workflows/alphafold.nf -profile gpu \
  --alphafold_inputs /data/handoff/alphafold_inputs \
  --outdir alphafold_results
```

A host `colabfold_batch` is used when it is on `PATH`. Otherwise the workflow runs `ghcr.io/sokrypton/colabfold:1.6.0-cuda12` (`--colabfold_image`) with Docker or Singularity/Apptainer and stores the weights in `colabfold_cache` next to the run (`--colabfold_cache` to put that directory somewhere else). When the GPU node cannot reach `ghcr.io`, pull the image elsewhere (`apptainer pull colabfold_1.6.0-cuda12.sif docker://ghcr.io/sokrypton/colabfold:1.6.0-cuda12`) and pass that `.sif` as `--colabfold_image`. `--af_msa_mode single_sequence` skips the remote MSA server. Tune `conf/gpu.config` for the GPU queue. The driver must support CUDA 12.

## 3. CPU structure comparison (`workflows/compare_structures.nf`)

After models are back on the CPU server:

```bash
nextflow run workflows/compare_structures.nf -profile hpc,conda \
  --alphafold_inputs results/11_alphafold_inputs/alphafold_inputs \
  --alphafold_models alphafold_results/models \
  --alignments_dir results/05_orthofinder/OrthoFinder/Results_*/MultipleSequenceAlignments \
  --outdir results
```

Or call the script directly:

```bash
bin/compare_structures.py \
  --pairs results/11_alphafold_inputs/alphafold_inputs/pairs.tsv \
  --models-dir alphafold_results/models \
  --alignments-dir results/05_orthofinder/.../MultipleSequenceAlignments \
  --outdir results/12_structure_comparison \
  --min-plddt 50
```

### What it does

1. Reads each reference↔ortholog row from `pairs.tsv`
2. Finds the best-ranked PDB/CIF for each partner under the models directory
3. Uses the OrthoFinder MSA to define residue correspondence
4. Lists amino-acid substitutions with structure residue numbers + pLDDT (from B-factors)
5. Superposes CA atoms (Biopython) → `ca_rmsd` and optional `superimposed/*.pdb`
6. Records TM-scores with `USalign` from `conf/environment.yml`. If that binary is missing, a TM-score is calculated from the fitted alpha-carbon atoms

### Outputs (`results/12_structure_comparison/`)

| File | Contents |
|------|----------|
| `structure_comparison_summary.tsv` | Per-pair RMSD, n substitutions, TM-score |
| `substitutions.tsv` | Each AA change with MSA column, resnums, pLDDT, `low_confidence` flag |
| `superimposed/` | Ortholog PDBs fitted onto the reference |
| `../15_curated/superimposed/` | Copy of `superimposed/`, plus the comparison tables, so `15_curated` can be shared on its own |
| `../15_curated/structures/` | Those fitted PDBs, the reference models, and `substitutions.tsv` for the viewer |

### Params

- `--af_min_plddt` (default 50) — flag substitutions where either side is below this
- `--af_write_superimposed true|false`
- `--usalign_bin USalign` — set `''` to skip TM-score

## Functional feature mapping & multimers

See [`structure_feature_mapping.md`](structure_feature_mapping.md).

- `workflows/map_structure_features.nf` — SignalP/InterPro/TM/glyco → structure residues; MSA-transferred curated sites; defense surface RSA; multimer interface PAE  
- `bin/prepare_multimer_inputs.py` — scion ligand × rootstock receptor FASTAs for ColabFold multimer  
- `bin/parse_multimer_interfaces.py` — contacts + mean/min interface PAE; compatible vs incompatible summary  
- `bin/compute_surface_rsa.py` — Biopython/FreeSASA RSA (defense surface)  
- `bin/transfer_curated_sites.py` — curated active-site/pore residues → orthologs via OrthoFinder MSA  


## Later enhancements

- Pocket/interface proximity flags from multimer contacts  
- ChimeraX / PyMOL session scripts coloring feature-overlapping substitutions
