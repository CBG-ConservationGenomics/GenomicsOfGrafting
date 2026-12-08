#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Expression of the characterized graft genes in public junction RNA-seq.
 *
 * The catalog is data/graft_junction_rnaseq.tsv. Gene ids come from the
 * crosswalk written by main.nf. Differential expression and the coexpression
 * network run when a count matrix and a sample sheet are provided. Promoter
 * motifs run when a genome and its GFF are provided.
 *
 *   nextflow run workflows/expression.nf -profile hpc,conda \
 *     --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
 *     --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
 *     --download_reads true \
 *     --expression_studies melnyk2018 \
 *     --outdir test_out03
 *
 *   nextflow run workflows/expression.nf -profile hpc,conda \
 *     --crosswalk test_out03/05_selected_orthogroups/gene_id_crosswalk.tsv \
 *     --families test_out03/05_selected_orthogroups/selected_orthogroups.tsv \
 *     --counts counts.tsv \
 *     --samples data/expression_samples.example.tsv \
 *     --genome Ath.genomic.fna \
 *     --gff test_out03/01_raw_proteomes/Ath.gff3 \
 *     --outdir test_out03
 */

include { PREPARE_EXPRESSION_TARGETS } from '../modules/local/expression'
include { PLAN_EXPRESSION_STUDIES   } from '../modules/local/expression'
include { DIFFERENTIAL_EXPRESSION   } from '../modules/local/expression'
include { EXPRESSION_NETWORK        } from '../modules/local/expression'
include { SCAN_PROMOTERS            } from '../modules/local/expression'
include { SUMMARIZE_EXPRESSION      } from '../modules/local/expression'
include { RESOLVE_EXPRESSION_RUNS   } from '../modules/local/expression'
include { DOWNLOAD_EXPRESSION_READS } from '../modules/local/expression'
include { WRITE_SAMPLE_MANIFEST     } from '../modules/local/expression'
include { SALMON_INDEX              } from '../modules/local/expression'
include { SALMON_QUANT              } from '../modules/local/expression'
include { COLLECT_SALMON_COUNTS     } from '../modules/local/expression'
include { WRITE_EXPRESSION_HEATMAP  } from '../modules/local/expression'

params.catalog                      = null
params.species_yaml                 = null
params.crosswalk                    = null
params.families                     = null
params.outdir                       = 'results'
params.counts                       = null
params.samples                      = null
params.genome                       = null
params.gff                          = null
params.expression_use               = 'rna-seq'
params.expression_upstream          = 1500
params.expression_min_correlation   = 0.7
params.expression_min_samples       = 6
params.download_reads               = false
params.expression_studies           = ''
params.quantify                     = false
params.transcripts                  = null
params.quant_species                = ''
params.sample_manifest              = null

workflow {
    def repoRoot = file("${projectDir}/conf/species.yaml").exists() ? file(projectDir) : file("${projectDir}/..")
    def repoFile = { configured, String relative ->
        def fallback = file("${repoRoot}/${relative}")
        if (!configured) return fallback
        def given = file(configured.toString())
        if (given.exists()) return given
        def configDefault = file("${projectDir}/${relative}")
        (given == configDefault && fallback.exists()) ? fallback : given
    }
    def outdirText = params.outdir.toString()
    def outRoot = outdirText.startsWith("/") ? file(outdirText) : file("${workflow.launchDir}/${outdirText}")
    def crosswalk = params.crosswalk
        ? file(params.crosswalk)
        : file("${outRoot}/05_selected_orthogroups/gene_id_crosswalk.tsv")
    def families = params.families
        ? file(params.families)
        : file("${outRoot}/05_selected_orthogroups/selected_orthogroups.tsv")
    if (!crosswalk.exists()) {
        error "Gene crosswalk not found: ${crosswalk}. Run main.nf first or set --crosswalk."
    }
    if (!families.exists()) {
        error "Selected orthogroups not found: ${families}. Run main.nf first or set --families."
    }

    def catalog = repoFile(params.catalog, "data/graft_junction_rnaseq.tsv")
    def speciesYaml = repoFile(params.species_yaml, "conf/species.yaml")
    def empty = file("${repoRoot}/assets/empty.tsv")

    PREPARE_EXPRESSION_TARGETS(crosswalk, families)
    // One file feeds the plan, the analyses, and the summary.
    ch_targets = PREPARE_EXPRESSION_TARGETS.out.targets
    PLAN_EXPRESSION_STUDIES(ch_targets, catalog, speciesYaml)
    ch_plan = PLAN_EXPRESSION_STUDIES.out.plan

    def quantCounts = null
    def quantSamples = null
    if (params.download_reads) {
        RESOLVE_EXPRESSION_RUNS(ch_plan)
        def ch_run_table = RESOLVE_EXPRESSION_RUNS.out.runs
        ch_run_table
            .splitCsv(header: true, sep: '\t')
            .filter { row -> row.status == 'fastq' && row.fastq_ftp }
            .map { row -> tuple(row.study_id, row.run_accession, row.fastq_ftp) }
            .set { ch_runs }
        DOWNLOAD_EXPRESSION_READS(ch_runs)
        WRITE_SAMPLE_MANIFEST(ch_run_table, ch_plan)
        if (params.quantify) {
            if (!params.transcripts) {
                error "Set --transcripts to the transcriptome or CDS FASTA for --quantify"
            }
            SALMON_INDEX(file(params.transcripts))
            SALMON_QUANT(SALMON_INDEX.out.index, DOWNLOAD_EXPRESSION_READS.out.reads)
            def manifestForCounts = params.sample_manifest
                ? Channel.value(file(params.sample_manifest))
                : WRITE_SAMPLE_MANIFEST.out.manifest
            COLLECT_SALMON_COUNTS(
                SALMON_QUANT.out.quant.map { study, run, quant -> quant }.collect(),
                manifestForCounts,
            )
            quantCounts = COLLECT_SALMON_COUNTS.out.counts
            quantSamples = COLLECT_SALMON_COUNTS.out.samples
        }
    } else {
        log.info "SRA downloads are off. Pass --download_reads true to fetch FASTQs for the ready studies."
        if (params.quantify) {
            error "--quantify needs the downloaded reads. Pass --download_reads true as well."
        }
    }

    if (params.counts) {
        if (!params.samples) {
            error "Set --samples to the sample sheet for ${params.counts}"
        }
        DIFFERENTIAL_EXPRESSION(file(params.counts), file(params.samples), ch_targets)
        EXPRESSION_NETWORK(file(params.counts), file(params.samples), ch_targets)
        WRITE_EXPRESSION_HEATMAP(file(params.counts), file(params.samples), ch_targets, ch_plan)
        ch_de = DIFFERENTIAL_EXPRESSION.out.results
        ch_modules = EXPRESSION_NETWORK.out.modules
    } else if (quantCounts) {
        DIFFERENTIAL_EXPRESSION(quantCounts, quantSamples, ch_targets)
        EXPRESSION_NETWORK(quantCounts, quantSamples, ch_targets)
        WRITE_EXPRESSION_HEATMAP(quantCounts, quantSamples, ch_targets, ch_plan)
        ch_de = DIFFERENTIAL_EXPRESSION.out.results
        ch_modules = EXPRESSION_NETWORK.out.modules
        log.info "Contrasts use salmon_counts.tsv. A run is tested only after its control_class is filled in sample_manifest.tsv."
    } else {
        ch_de = Channel.value(empty)
        ch_modules = Channel.value(empty)
        log.info "No --counts file. Study plan only; differential expression and the network wait for a count matrix."
    }
    if (params.genome && params.gff) {
        SCAN_PROMOTERS(ch_targets, file(params.genome), file(params.gff))
        ch_promoters = SCAN_PROMOTERS.out.motifs
    } else if (params.genome || params.gff) {
        error "Promoter scan needs both --genome and --gff from the same assembly."
    } else {
        ch_promoters = Channel.value(empty)
        log.info "No --genome/--gff. Promoter motifs wait for the assembly that matches the GFF."
    }

    SUMMARIZE_EXPRESSION(
        ch_targets,
        ch_plan,
        ch_de,
        ch_modules,
        ch_promoters,
    )
}

workflow.onComplete {
    log.info "Expression results -> ${params.outdir}/12_expression/"
}
