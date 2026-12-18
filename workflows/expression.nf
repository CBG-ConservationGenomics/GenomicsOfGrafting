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
 *     --crosswalk test_out03/06_selected_orthogroups/gene_id_crosswalk.tsv \
 *     --families test_out03/06_selected_orthogroups/selected_orthogroups.tsv \
 *     --download_reads true \
 *     --expression_studies melnyk2018 \
 *     --outdir test_out03
 *
 *   nextflow run workflows/expression.nf -profile hpc,conda \
 *     --crosswalk test_out03/06_selected_orthogroups/gene_id_crosswalk.tsv \
 *     --families test_out03/06_selected_orthogroups/selected_orthogroups.tsv \
 *     --counts counts.tsv \
 *     --samples data/expression_samples.example.tsv \
 *     --outdir test_out03
 */

params.catalog                      = null
params.species_yaml                 = null
params.crosswalk                    = null
params.families                     = null
params.outdir                       = 'results'
params.genome_dir                   = null
params.expression_reads_dir         = null
params.counts                       = null
params.samples                      = null
params.genome                       = null
params.gff                          = null
params.expression_use               = 'rna-seq'
params.expression_upstream          = 1500
params.expression_min_correlation   = 0.7
params.expression_min_samples       = 6
params.wgcna_min_samples            = 15
params.wgcna_focal_genes            = 'DOF5.6'
params.wgcna_compare_max_panels     = 6
params.wgcna_preservation_permutations = 50
params.run_meme                     = true
params.deseq_min_count              = 10
params.run_regulation               = true
params.regulation_contrasts         = 'incompatible_vs_compatible,heterograft_vs_homograft'
params.regulation_traits            = 'incompatible_heterograft'
params.regulation_module_scope      = 'candidates'
params.regulation_max_modules       = 30
params.regulation_max_pairs         = 3000
params.meme_nmotifs                 = 3
params.meme_minw                    = 6
params.meme_maxw                    = 15
params.meme_max_seqs                = 50
params.meme_min_seqs                = 6
params.meme_max_sets                = 12
params.meme_db                      = null
params.orthogroups                  = null
params.download_reads               = false
params.expression_studies           = ''
params.quantify                     = false
params.transcripts                  = null
params.eagle_rc                     = ''
params.eagle_commit                 = 'adbdcb17c460a52dd27a2a8767d97add693bbb0e'
params.quant_species                = ''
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
include { PLAN_QUANT_RUNS           } from '../modules/local/expression'
include { STAR_INDEX                } from '../modules/local/expression'
include { STAR_ALIGN                } from '../modules/local/expression'
include { BUILD_EAGLE_RC            } from '../modules/local/expression'
include { ASSIGN_PARTNER_READS      } from '../modules/local/expression'
include { FEATURECOUNTS             } from '../modules/local/expression'
include { COLLECT_GENE_COUNTS       } from '../modules/local/expression'
include { WRITE_EXPRESSION_HEATMAP  } from '../modules/local/expression'
include { WRITE_EXPRESSION_TIMECOURSE } from '../modules/local/expression'
include { WRITE_EXPRESSION_NETWORK  } from '../modules/local/expression'
include { WGCNA_EXPRESSION          } from '../modules/local/expression'
include { WGCNA_COMPARE             } from '../modules/local/expression'
include { MEME_PROMOTERS            } from '../modules/local/expression'
include { WRITE_DE_HEATMAP          } from '../modules/local/expression'
include { PROMOTER_REGULATION       } from '../modules/local/expression'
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
        : file("${outRoot}/06_selected_orthogroups/gene_id_crosswalk.tsv")
    def families = params.families
        ? file(params.families)
        : file("${outRoot}/06_selected_orthogroups/selected_orthogroups.tsv")
    if (!crosswalk.exists()) {
        error "Gene crosswalk not found: ${crosswalk}. Run main.nf first or set --crosswalk."
    }
    if (!families.exists()) {
        error "Selected orthogroups not found: ${families}. Run main.nf first or set --families."
    }

    def catalog = repoFile(params.catalog, "data/graft_junction_rnaseq.tsv")
    def speciesYaml = repoFile(params.species_yaml, "conf/species.yaml")
    def empty = file("${repoRoot}/assets/empty.tsv")

    // Per-species files written by main.nf: the chromosome FASTA and the GFF3 that names each gene.
    def rawPath = params.genome_dir ?: "${outRoot}/01_raw_proteomes"
    def rawDir = file(rawPath.toString().replaceFirst(/^~/, System.getProperty('user.home')))
    def genomeFiles = [:]
    def gffFiles = [:]
    if (rawDir.isDirectory()) {
        rawDir.eachFile { item ->
            if (item.size() == 0) {
                return
            }
            if (item.name.endsWith(".genome.fna")) {
                genomeFiles[item.name - ".genome.fna"] = item
            } else if (item.name.endsWith(".gff3")) {
                gffFiles[item.name - ".gff3"] = item
            }
        }
    }

    PREPARE_EXPRESSION_TARGETS(crosswalk, families, gffFiles ? gffFiles.values().toList() : [empty])

    // Full OrthoFinder table (plus unassigned genes) for the cross-species WGCNA comparison.
    def orthoTables = []
    if (params.orthogroups) {
        def given = file(params.orthogroups.toString())
        if (!given.exists()) {
            error "Orthogroups table not found: ${given}"
        }
        orthoTables << given
        def extra = file("${given.parent}/Orthogroups_UnassignedGenes.tsv")
        if (extra.exists()) orthoTables << extra
    } else {
        def ofRoot = file("${outRoot}/05_orthofinder/OrthoFinder")
        def found = []
        if (ofRoot.isDirectory()) {
            ofRoot.eachFile { item ->
                def table = file("${item}/Orthogroups/Orthogroups.tsv")
                if (item.isDirectory() && item.name.startsWith('Results_') && table.exists() && table.size() > 0) {
                    found << table
                }
            }
        }
        if (found) {
            def newest = found.sort { it.lastModified() }[-1]
            orthoTables << newest
            def extra = file("${newest.parent}/Orthogroups_UnassignedGenes.tsv")
            if (extra.exists()) orthoTables << extra
        }
    }
    if (orthoTables) {
        log.info "WGCNA compare maps genes with ${orthoTables[0]}."
    } else {
        log.info "No Orthogroups.tsv under ${outRoot}/05_orthofinder; WGCNA compare uses the selected orthogroups only. Set --orthogroups for all orthogroups."
    }
    // One file feeds the plan, the analyses, and the summary.
    ch_targets = PREPARE_EXPRESSION_TARGETS.out.targets
    PLAN_EXPRESSION_STUDIES(ch_targets, catalog, speciesYaml)
    ch_plan = PLAN_EXPRESSION_STUDIES.out.plan

    def quantCounts = null
    def quantSamples = null
    // Sample titles and curated design for the heatmap column headers.
    def ch_heat_manifest = Channel.value(params.sample_manifest ? file(params.sample_manifest) : empty)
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
        if (!params.sample_manifest) {
            ch_heat_manifest = WRITE_SAMPLE_MANIFEST.out.manifest
        }
        FASTQC_EXPRESSION(DOWNLOAD_EXPRESSION_READS.out.reads)
        if (params.quantify) {
            // Every run is aligned to the genome of each partner with STAR and counted with featureCounts.
            if (params.transcripts) {
                error "--transcripts is no longer used. STAR aligns to ${rawDir}/<species>.genome.fna with that species' GFF3."
            }
            def alignable = genomeFiles.keySet().findAll { gffFiles[it] }.sort()
            if (!alignable) {
                error "No genome to align to. Run main.nf so ${rawDir} has <species>.genome.fna and <species>.gff3."
            }
            def notAlignable = gffFiles.keySet().findAll { !genomeFiles[it] }.sort()
            log.info "STAR genomes: ${alignable.join(', ')}."
            if (notAlignable) {
                log.info "No chromosome FASTA for ${notAlignable.join(', ')}; runs of those species are not aligned."
            }
            def manifestForCounts = params.sample_manifest
                ? Channel.value(file(params.sample_manifest))
                : WRITE_SAMPLE_MANIFEST.out.manifest
            PLAN_QUANT_RUNS(manifestForCounts, speciesYaml, ch_plan, alignable.join(','))
            def ch_quant_rows = PLAN_QUANT_RUNS.out.plan
                .splitCsv(header: true, sep: '\t')
                .filter { row -> row.index_key }
            ch_quant_rows
                .flatMap { row -> row.species_ids.tokenize(';') }
                .unique()
                .map { sp -> tuple(sp, genomeFiles[sp], gffFiles[sp]) }
                .set { ch_index_inputs }
            STAR_INDEX(ch_index_inputs)
            def ch_partners = ch_quant_rows.map { row -> tuple(row.run_accession, row.species_ids.tokenize(';')) }
            ch_quant_rows
                .flatMap { row -> row.species_ids.tokenize(';').collect { sp -> tuple(row.run_accession, sp) } }
                .combine(DOWNLOAD_EXPRESSION_READS.out.reads.map { study, run, dir -> tuple(run, study, dir) }, by: 0)
                .map { run, sp, study, dir -> tuple(sp, study, run, dir) }
                .combine(STAR_INDEX.out.index.map { sp, index, saf -> tuple(sp, index) }, by: 0)
                .map { sp, study, run, dir, index -> tuple(sp, index, study, run, dir) }
                .set { ch_align_inputs }
            STAR_ALIGN(ch_align_inputs)
            STAR_ALIGN.out.bam
                .map { study, run, sp, bam, mode -> tuple(run, study, sp, bam, mode) }
                .combine(ch_partners, by: 0)
                .branch { run, study, sp, bam, mode, partners ->
                    homograft: partners.size() == 1
                    heterograft: partners.size() == 2
                }
                .set { ch_aligned }
            // A heterograft is aligned to both partners; EAGLE-RC keeps each read with the genome it fits.
            ch_aligned.heterograft
                .map { run, study, sp, bam, mode, partners -> tuple(run, [study, mode, partners, sp, bam]) }
                .groupTuple(size: 2)
                .map { run, items ->
                    def partners = items[0][2]
                    def first = items.find { it[3] == partners[0] }
                    def second = items.find { it[3] == partners[1] }
                    tuple(
                        items[0][0], run, items[0][1],
                        partners[0], first[4], genomeFiles[partners[0]],
                        partners[1], second[4], genomeFiles[partners[1]]
                    )
                }
                .set { ch_partner_inputs }
            def ch_eagle
            if (params.eagle_rc) {
                ch_eagle = Channel.value(file(params.eagle_rc))
            } else {
                BUILD_EAGLE_RC(ch_partner_inputs.first().map { true })
                ch_eagle = BUILD_EAGLE_RC.out.binary
            }
            ASSIGN_PARTNER_READS(ch_partner_inputs, ch_eagle)
            ch_aligned.homograft
                .map { run, study, sp, bam, mode, partners -> tuple(study, run, sp, bam, mode) }
                .mix(ASSIGN_PARTNER_READS.out.first, ASSIGN_PARTNER_READS.out.second)
                .map { study, run, sp, bam, mode -> tuple(sp, study, run, bam, mode) }
                .combine(STAR_INDEX.out.index.map { sp, index, saf -> tuple(sp, saf) }, by: 0)
                .map { sp, study, run, bam, mode, saf -> tuple(study, run, sp, bam, mode, saf) }
                .set { ch_count_inputs }
            FEATURECOUNTS(ch_count_inputs)
            COLLECT_GENE_COUNTS(
                FEATURECOUNTS.out.counts.collect(),
                FEATURECOUNTS.out.summary.collect(),
                STAR_ALIGN.out.log.collect(),
                ASSIGN_PARTNER_READS.out.partners.collect().ifEmpty([empty]),
                manifestForCounts,
                PLAN_QUANT_RUNS.out.plan
            )
            quantCounts = COLLECT_GENE_COUNTS.out.counts
            quantSamples = COLLECT_GENE_COUNTS.out.samples
            MULTIQC_EXPRESSION(
                FASTQC_EXPRESSION.out.reports.collect(),
                STAR_ALIGN.out.log.mix(FEATURECOUNTS.out.summary).collect(),
            )
            log.info "Read QC runs FastQC on the downloaded FASTQs and includes the STAR and featureCounts summaries."
        } else {
            MULTIQC_EXPRESSION(
                FASTQC_EXPRESSION.out.reports.collect(),
                Channel.value(empty),
            )
            log.info "Read QC runs FastQC on the downloaded FASTQs. Pass --quantify true to add STAR mapping rates."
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
        ch_de_all = DIFFERENTIAL_EXPRESSION.out.all
        ch_reg_counts = Channel.value(file(params.counts))
        ch_reg_samples = Channel.value(file(params.samples))
        EXPRESSION_NETWORK(file(params.counts), file(params.samples), ch_targets)
        WRITE_EXPRESSION_HEATMAP(file(params.counts), file(params.samples), ch_targets, ch_plan, ch_heat_manifest, catalog)
        WRITE_EXPRESSION_TIMECOURSE(file(params.counts), file(params.samples), ch_targets, ch_plan)
        ch_de = DIFFERENTIAL_EXPRESSION.out.results
        WRITE_DE_HEATMAP(ch_de, ch_targets)
        ch_modules = EXPRESSION_NETWORK.out.modules
        WRITE_EXPRESSION_NETWORK(EXPRESSION_NETWORK.out.edges, ch_modules, ch_targets, ch_plan)
        WGCNA_EXPRESSION(file(params.counts), file(params.samples), ch_targets, ch_plan, gffFiles ? gffFiles.values().toList() : [empty])
        ch_wgcna_modules = WGCNA_EXPRESSION.out.modules
        ch_wgcna_traits = WGCNA_EXPRESSION.out.traits
        WGCNA_COMPARE(
            WGCNA_EXPRESSION.out.modules, WGCNA_EXPRESSION.out.groups, WGCNA_EXPRESSION.out.power,
            WGCNA_EXPRESSION.out.traits, WGCNA_EXPRESSION.out.matrices,
            file(params.samples), ch_targets, ch_plan, families,
            orthoTables ?: [empty], gffFiles ? gffFiles.values().toList() : [empty]
        )
        log.info "WGCNA runs one study at a time when that study has at least ${params.wgcna_min_samples} samples. A smaller study is skipped."
    } else if (quantCounts) {
        DIFFERENTIAL_EXPRESSION(quantCounts, quantSamples, ch_targets)
        ch_de_all = DIFFERENTIAL_EXPRESSION.out.all
        ch_reg_counts = quantCounts
        ch_reg_samples = quantSamples
        EXPRESSION_NETWORK(quantCounts, quantSamples, ch_targets)
        WRITE_EXPRESSION_HEATMAP(quantCounts, quantSamples, ch_targets, ch_plan, ch_heat_manifest, catalog)
        WRITE_EXPRESSION_TIMECOURSE(quantCounts, quantSamples, ch_targets, ch_plan)
        ch_de = DIFFERENTIAL_EXPRESSION.out.results
        WRITE_DE_HEATMAP(ch_de, ch_targets)
        ch_modules = EXPRESSION_NETWORK.out.modules
        WRITE_EXPRESSION_NETWORK(EXPRESSION_NETWORK.out.edges, ch_modules, ch_targets, ch_plan)
        WGCNA_EXPRESSION(quantCounts, quantSamples, ch_targets, ch_plan, gffFiles ? gffFiles.values().toList() : [empty])
        ch_wgcna_modules = WGCNA_EXPRESSION.out.modules
        ch_wgcna_traits = WGCNA_EXPRESSION.out.traits
        WGCNA_COMPARE(
            WGCNA_EXPRESSION.out.modules, WGCNA_EXPRESSION.out.groups, WGCNA_EXPRESSION.out.power,
            WGCNA_EXPRESSION.out.traits, WGCNA_EXPRESSION.out.matrices,
            quantSamples, ch_targets, ch_plan, families,
            orthoTables ?: [empty], gffFiles ? gffFiles.values().toList() : [empty]
        )
        log.info "Contrasts use gene_counts.tsv. A run is tested only after its control_class is filled in sample_manifest.tsv."
        log.info "WGCNA runs one study at a time when that study has at least ${params.wgcna_min_samples} samples. A smaller study is skipped."
    } else {
        ch_de = Channel.value(empty)
        ch_modules = Channel.value(empty)
        ch_wgcna_modules = Channel.value(empty)
        ch_de_all = null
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
        def memeDb = [empty]
        if (params.meme_db) {
            def dbPath = file(params.meme_db.toString())
            def dbFiles = dbPath.isDirectory()
                ? dbPath.listFiles().findAll { it.isFile() && it.name =~ /\.(meme|txt)$/ }.sort { it.name }
                : (dbPath.exists() ? [dbPath] : [])
            dbFiles = dbFiles.findAll { f -> f.withReader { r -> r.readLines().any { it.startsWith('MOTIF') } } }
            if (dbFiles) {
                memeDb = dbFiles
                log.info "Tomtom names MEME motifs from ${dbFiles.size()} motif file(s) in ${params.meme_db}"
            } else {
                log.warn "No MEME-format motifs found at ${params.meme_db}; promoter motifs are shown without database names."
            }
        }
        if (params.run_meme) {
            MEME_PROMOTERS(ch_targets, promoterGenomes, promoterGffs, ch_wgcna_modules, ch_plan, ch_promoters, memeDb)
            log.info "MEME runs on the characterized-gene promoters and on WGCNA modules that hold a characterized gene."
        }
        if (params.run_regulation && ch_de_all != null) {
            PROMOTER_REGULATION(
                ch_de_all, ch_wgcna_modules, ch_wgcna_traits, ch_reg_counts, ch_reg_samples, ch_targets,
                promoterGenomes, promoterGffs, orthoTables ?: [empty], memeDb
            )
            log.info "Regulation page: motif enrichment for ${params.regulation_contrasts} and modules tied to ${params.regulation_traits}, plus the cis/trans split from heterograft partners."
        }
        log.info "Promoter motifs use ${promoterGenomes.size()} chromosome FASTA file(s) from the same assemblies as the GFF."
    } else {
        ch_promoters = Channel.value(empty)
        log.info "No chromosome FASTA in ${rawDir}. Promoter motifs wait for that download."
    }

    SUMMARIZE_EXPRESSION(
        ch_targets,
        ch_plan,
        ch_de,
        ch_modules,
        ch_promoters,
    )

    def candidateSites = file("${outRoot}/15_curated/pair_site_differences.tsv")
    def candidateFamilies = file("${outRoot}/13_tables/gene_families_of_interest.tsv")
    if (candidateSites.exists() && candidateFamilies.exists()) {
        def present = { String relative ->
            def candidate = file("${outRoot}/${relative}")
            candidate.exists() ? candidate : empty
        }
        WRITE_CANDIDATE_PAGE(
            present("12_structure_comparison/structure_comparison_summary.tsv"),
            empty,
            empty,
            candidateFamilies,
            present("09_evolutionary_patterns/divergence/divergence_vs_phenotype.tsv"),
            present("09_evolutionary_patterns/graft_candidate_ranking.tsv"),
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
    log.info "Expression results -> ${params.outdir}/14_expression/"
}
