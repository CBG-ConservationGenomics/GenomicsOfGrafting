#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Expression of the characterized graft genes in public junction RNA-seq.
 *
 * The catalog is data/graft_junction_rnaseq.tsv. Gene ids come from the
 * crosswalk written by main.nf. Differential expression and the coexpression
 * network run when a count matrix and a sample sheet are provided. WGCNA
 * runs on the same matrix, one study at a time, when that study has enough
 * samples. Promoter motifs use the chromosome FASTA and GFF written by main.nf.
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
 *     --outdir test_out03
 */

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
params.wgcna_min_samples            = 15
params.download_reads               = false
params.expression_studies           = ''
params.quantify                     = false
params.transcripts                  = null
params.quant_species                = ''
params.salmon_decoys                = true
params.sample_manifest              = null

include { PREPARE_EXPRESSION_TARGETS } from '../modules/local/expression'
include { PLAN_EXPRESSION_STUDIES   } from '../modules/local/expression'
include { DIFFERENTIAL_EXPRESSION   } from '../modules/local/expression'
include { EXPRESSION_NETWORK        } from '../modules/local/expression'
include { SCAN_PROMOTERS            } from '../modules/local/expression'
include { SUMMARIZE_EXPRESSION      } from '../modules/local/expression'
include { RESOLVE_EXPRESSION_RUNS   } from '../modules/local/expression'
include { DOWNLOAD_EXPRESSION_READS } from '../modules/local/expression'
include { FASTQC_EXPRESSION         } from '../modules/local/expression'
include { MULTIQC_EXPRESSION        } from '../modules/local/expression'
include { WRITE_SAMPLE_MANIFEST     } from '../modules/local/expression'
include { PLAN_SALMON_RUNS          } from '../modules/local/expression'
include { SALMON_INDEX              } from '../modules/local/expression'
include { SALMON_QUANT              } from '../modules/local/expression'
include { COLLECT_SALMON_COUNTS     } from '../modules/local/expression'
include { WRITE_EXPRESSION_HEATMAP  } from '../modules/local/expression'
include { WRITE_EXPRESSION_TIMECOURSE } from '../modules/local/expression'
include { WRITE_EXPRESSION_NETWORK  } from '../modules/local/expression'
include { WGCNA_EXPRESSION          } from '../modules/local/expression'
include { WRITE_CANDIDATE_PAGE      } from '../modules/local/write_candidate_page'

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

    // Per-species files written by main.nf: transcripts, chromosome FASTA, and the GFF3 that names each gene.
    def rawDir = file("${outRoot}/01_raw_proteomes")
    def transcriptFiles = [:]
    def genomeFiles = [:]
    def gffFiles = [:]
    if (rawDir.isDirectory()) {
        rawDir.eachFile { item ->
            if (item.size() == 0) {
                return
            }
            if (item.name.endsWith(".cds.fna")) {
                transcriptFiles[item.name - ".cds.fna"] = item
            } else if (item.name.endsWith(".genome.fna")) {
                genomeFiles[item.name - ".genome.fna"] = item
            } else if (item.name.endsWith(".gff3")) {
                gffFiles[item.name - ".gff3"] = item
            }
        }
    }

    PREPARE_EXPRESSION_TARGETS(crosswalk, families, gffFiles ? gffFiles.values().toList() : [empty])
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
        FASTQC_EXPRESSION(DOWNLOAD_EXPRESSION_READS.out.reads)
        if (params.quantify) {
            // One transcriptome per species: 01_raw_proteomes/<id>.cds.fna, or --transcripts for --quant_species.
            if (!params.salmon_decoys) {
                genomeFiles = [:]
            }
            if (params.transcripts) {
                if (!params.quant_species) {
                    error "--transcripts needs --quant_species, the species id those transcripts belong to"
                }
                transcriptFiles[params.quant_species] = file(params.transcripts)
            }
            if (!transcriptFiles) {
                error "No transcripts for --quantify. Run main.nf so ${rawDir} has <species>.cds.fna, or set --transcripts and --quant_species."
            }
            def withDecoys = transcriptFiles.keySet().findAll { genomeFiles[it] }.sort()
            def withoutDecoys = transcriptFiles.keySet().findAll { !genomeFiles[it] }.sort()
            if (withDecoys) {
                log.info "Salmon decoys: chromosome FASTA for ${withDecoys.join(', ')}."
            }
            if (withoutDecoys) {
                log.info "No chromosome FASTA for ${withoutDecoys.join(', ')}; those transcripts are indexed without decoys."
            }
            def manifestForCounts = params.sample_manifest
                ? Channel.value(file(params.sample_manifest))
                : WRITE_SAMPLE_MANIFEST.out.manifest
            PLAN_SALMON_RUNS(manifestForCounts, speciesYaml, ch_plan, transcriptFiles.keySet().sort().join(','))
            def ch_quant_rows = PLAN_SALMON_RUNS.out.plan
                .splitCsv(header: true, sep: '\t')
                .filter { row -> row.index_key }
            ch_quant_rows
                .map { row -> row.index_key }
                .unique()
                .map { key ->
                    def ids = key.tokenize('_')
                    def decoyIds = ids.findAll { genomeFiles[it] }
                    def gffIds = ids.findAll { gffFiles[it] }
                    tuple(
                        key,
                        ids,
                        ids.collect { transcriptFiles[it] },
                        decoyIds,
                        decoyIds ? decoyIds.collect { genomeFiles[it] } : [empty],
                        gffIds ? gffIds.collect { gffFiles[it] } : [empty],
                    )
                }
                .set { ch_index_inputs }
            SALMON_INDEX(ch_index_inputs)
            DOWNLOAD_EXPRESSION_READS.out.reads
                .map { study, run, dir -> tuple(run, study, dir) }
                .join(ch_quant_rows.map { row -> tuple(row.run_accession, row.index_key) })
                .map { run, study, dir, key -> tuple(key, study, run, dir) }
                .combine(SALMON_INDEX.out.index, by: 0)
                .map { key, study, run, dir, index -> tuple(key, index, study, run, dir) }
                .set { ch_quant_inputs }
            SALMON_QUANT(ch_quant_inputs)
            COLLECT_SALMON_COUNTS(
                SALMON_QUANT.out.quant.map { study, run, quant -> quant }.collect(),
                manifestForCounts,
                PLAN_SALMON_RUNS.out.plan,
            )
            quantCounts = COLLECT_SALMON_COUNTS.out.counts
            quantSamples = COLLECT_SALMON_COUNTS.out.samples
            MULTIQC_EXPRESSION(
                FASTQC_EXPRESSION.out.reports.collect(),
                SALMON_QUANT.out.quant.map { study, run, quant -> quant }.collect(),
            )
            log.info "Read QC runs FastQC on the downloaded FASTQs and includes the Salmon quant directories."
        } else {
            MULTIQC_EXPRESSION(
                FASTQC_EXPRESSION.out.reports.collect(),
                Channel.value(empty),
            )
            log.info "Read QC runs FastQC on the downloaded FASTQs. Pass --quantify true to add Salmon mapping rates."
        }
    } else {
        log.info "SRA downloads are off. Pass --download_reads true to fetch FASTQs for the ready studies."
        log.info "No FASTQs to check. FastQC and MultiQC wait for --download_reads true."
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
        WRITE_EXPRESSION_TIMECOURSE(file(params.counts), file(params.samples), ch_targets, ch_plan)
        ch_de = DIFFERENTIAL_EXPRESSION.out.results
        ch_modules = EXPRESSION_NETWORK.out.modules
        WRITE_EXPRESSION_NETWORK(EXPRESSION_NETWORK.out.edges, ch_modules, ch_targets, ch_plan)
        WGCNA_EXPRESSION(file(params.counts), file(params.samples), ch_targets, ch_plan)
        log.info "WGCNA runs one study at a time when that study has at least ${params.wgcna_min_samples} samples. A smaller study is skipped."
    } else if (quantCounts) {
        DIFFERENTIAL_EXPRESSION(quantCounts, quantSamples, ch_targets)
        EXPRESSION_NETWORK(quantCounts, quantSamples, ch_targets)
        WRITE_EXPRESSION_HEATMAP(quantCounts, quantSamples, ch_targets, ch_plan)
        WRITE_EXPRESSION_TIMECOURSE(quantCounts, quantSamples, ch_targets, ch_plan)
        ch_de = DIFFERENTIAL_EXPRESSION.out.results
        ch_modules = EXPRESSION_NETWORK.out.modules
        WRITE_EXPRESSION_NETWORK(EXPRESSION_NETWORK.out.edges, ch_modules, ch_targets, ch_plan)
        WGCNA_EXPRESSION(quantCounts, quantSamples, ch_targets, ch_plan)
        log.info "Contrasts use salmon_counts.tsv. A run is tested only after its control_class is filled in sample_manifest.tsv."
        log.info "WGCNA runs one study at a time when that study has at least ${params.wgcna_min_samples} samples. A smaller study is skipped."
    } else {
        ch_de = Channel.value(empty)
        ch_modules = Channel.value(empty)
        log.info "No --counts file. Study plan only; differential expression and the network wait for a count matrix."
        log.info "WGCNA waits for a count matrix."
    }
    def promoterGenomes = []
    def promoterGffs = []
    if (params.genome && params.gff) {
        promoterGenomes = [file(params.genome)]
        promoterGffs = [file(params.gff)]
    } else if (params.genome || params.gff) {
        error "Promoter scan needs both --genome and --gff from the same assembly."
    } else {
        if (rawDir.isDirectory()) {
            rawDir.eachFile { item ->
                if (!item.name.endsWith(".genome.fna") || item.size() == 0) {
                    return
                }
                def species = item.name - ".genome.fna"
                def gff = file("${rawDir}/${species}.gff3")
                if (gff.exists() && gff.size() > 0) {
                    promoterGenomes << item
                    promoterGffs << gff
                }
            }
        }
    }
    if (promoterGenomes) {
        SCAN_PROMOTERS(ch_targets, promoterGenomes, promoterGffs)
        ch_promoters = SCAN_PROMOTERS.out.motifs
        log.info "Promoter motifs use ${promoterGenomes.size()} chromosome FASTA file(s) from the same assemblies as the GFF."
    } else {
        ch_promoters = Channel.value(empty)
        log.info "No chromosome FASTA in ${outRoot}/01_raw_proteomes. Promoter motifs wait for that download."
    }

    SUMMARIZE_EXPRESSION(
        ch_targets,
        ch_plan,
        ch_de,
        ch_modules,
        ch_promoters,
    )

    def candidateSites = file("${outRoot}/11_curated/pair_site_differences.tsv")
    def candidateFamilies = file("${outRoot}/07_tables/gene_families_of_interest.tsv")
    if (candidateSites.exists() && candidateFamilies.exists()) {
        def present = { String relative ->
            def candidate = file("${outRoot}/${relative}")
            candidate.exists() ? candidate : empty
        }
        WRITE_CANDIDATE_PAGE(
            present("09_structure_comparison/structure_comparison_summary.tsv"),
            empty,
            empty,
            candidateFamilies,
            present("10_evolutionary_patterns/divergence/divergence_vs_phenotype.tsv"),
            present("10_evolutionary_patterns/graft_candidate_ranking.tsv"),
            empty,
            empty,
            SUMMARIZE_EXPRESSION.out.summary,
            candidateSites,
        )
        log.info "candidates.html reads expression_summary.tsv for each characterized gene."
    } else {
        log.info "expression_summary.tsv is ready. candidates.html reads it when the structure comparison page already exists."
    }
}

workflow.onComplete {
    log.info "Expression results -> ${params.outdir}/12_expression/"
}
