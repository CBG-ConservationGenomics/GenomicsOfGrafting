#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * CPU-side structure comparison after AlphaFold/ColabFold.
 *
 *   nextflow run workflows/compare_structures.nf -profile hpc,conda \
 *     --alphafold_inputs results/08_alphafold_inputs/alphafold_inputs \
 *     --alphafold_models alphafold_results/models \
 *     --alignments_dir results/03_orthofinder/.../MultipleSequenceAlignments \
 *     --outdir results
 */

include { COMPARE_STRUCTURES } from '../modules/local/compare_structures'
include { WRITE_CANDIDATE_PAGE } from '../modules/local/write_candidate_page'

params.alphafold_inputs = null
params.alphafold_models = null
params.alignments_dir   = null
params.outdir           = 'results'
params.af_min_plddt     = 50.0
params.af_write_superimposed = true
params.usalign_bin      = 'USalign'   // set to '' to skip TM-score
params.graft_matrix     = null
params.species_yaml     = null

if (!params.alphafold_inputs) {
    error "Set --alphafold_inputs (directory containing pairs.tsv)"
}
if (!params.alphafold_models) {
    error "Set --alphafold_models (ColabFold/AF output directory)"
}
if (!params.alignments_dir) {
    error "Set --alignments_dir (OrthoFinder MultipleSequenceAlignments)"
}

workflow {
    ch_pairs    = Channel.fromPath("${params.alphafold_inputs}/pairs.tsv", checkIfExists: true)
    ch_manifest = Channel.fromPath("${params.alphafold_inputs}/manifest.tsv", checkIfExists: true)
    ch_models   = Channel.fromPath(params.alphafold_models, checkIfExists: true)
    ch_aln      = Channel.fromPath(params.alignments_dir, checkIfExists: true).first()

    COMPARE_STRUCTURES(ch_pairs, ch_manifest, ch_models, ch_aln)

    // This file lives in workflows/, so projectDir is that folder when it is
    // the entry script. conf/ and data/ stay in the repository root.
    def repoRoot = file("${projectDir}/conf/species.yaml").exists() ? file(projectDir) : file("${projectDir}/..")
    def repoFile = { configured, String relative ->
        def fallback = file("${repoRoot}/${relative}")
        if (!configured) return fallback
        def given = file(configured.toString())
        if (given.exists()) return given
        def configDefault = file("${projectDir}/${relative}")
        (given == configDefault && fallback.exists()) ? fallback : given
    }
    def graftMatrix = repoFile(params.graft_matrix, "data/graft_outcomes_11-09-2026.tsv")
    def speciesYaml = repoFile(params.species_yaml, "conf/species.yaml")
    def outdirText = params.outdir.toString()
    def outRoot = outdirText.startsWith("/") ? file(outdirText) : file("${workflow.launchDir}/${outdirText}")
    def optional = { String relative ->
        def candidate = file("${outRoot}/${relative}")
        if (candidate.exists()) {
            log.info "Candidate page will read ${candidate}"
            return candidate
        }
        log.warn "Candidate page input not found: ${candidate}"
        return file("${repoRoot}/assets/empty.tsv")
    }

    WRITE_CANDIDATE_PAGE(
        COMPARE_STRUCTURES.out.summary,
        COMPARE_STRUCTURES.out.substitutions,
        ch_aln,
        Channel.value(optional("07_tables/gene_families_of_interest.tsv")),
        Channel.value(optional("10_evolutionary_patterns/divergence/divergence_vs_phenotype.tsv")),
        Channel.value(optional("10_evolutionary_patterns/graft_candidate_ranking.tsv")),
        Channel.fromPath(graftMatrix, checkIfExists: true),
        Channel.fromPath(speciesYaml, checkIfExists: true),
        Channel.value(optional("12_expression/expression_summary.tsv")),
        Channel.value(file("${repoRoot}/assets/empty.tsv")),
    )
}

workflow.onComplete {
    if (workflow.success) {
        log.info """
        Structure comparison complete.
          Summary    : ${params.outdir}/09_structure_comparison/structure_comparison_summary.tsv
          Subs       : ${params.outdir}/09_structure_comparison/substitutions.tsv
          Structures : ${params.outdir}/11_curated/structures
          Superimposed : ${params.outdir}/11_curated/superimposed
          Comparisons : ${params.outdir}/11_curated/structure_comparisons.html
          Candidates : ${params.outdir}/11_curated/candidates.html
          Pair sites : ${params.outdir}/11_curated/pair_site_differences.tsv
        """.stripIndent()
    }
}
