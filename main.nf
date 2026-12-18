#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * GraftingGeneFamilies
 * Download plant proteomes → QC/rename → BUSCO gate → OrthoFinder →
 * select GOI orthogroups → annotate selected members →
 * protein % identity → polished tables
 */

include { DOWNLOAD_PROTEOME           } from './modules/local/download_proteome'
include { DOWNLOAD_GENOME             } from './modules/local/download_proteome'
include { QC_PROTEOME                 } from './modules/local/qc_proteome'
include { QC_CDS                      } from './modules/local/qc_cds'
include { BUILD_CODON_ALIGNMENTS      } from './modules/local/build_codon_alignments'
include { RUN_BUSCO                   } from './modules/local/run_busco'
include { FILTER_BUSCO                } from './modules/local/filter_busco'
include { COLLECT_BUSCO_SUMMARY       } from './modules/local/collect_busco_summary'
include { RUN_ORTHOFINDER             } from './modules/local/run_orthofinder'
include { NORMALIZE_ORTHOFINDER_IDS   } from './modules/local/normalize_orthofinder_ids'
include { SELECT_ORTHOGROUPS          } from './modules/local/select_orthogroups'
include { CHECK_CANDIDATE_CDS         } from './modules/local/check_candidate_cds'
include { EXTRACT_SELECTED_PROTEINS   } from './modules/local/extract_selected_proteins'
include { ANNOTATE_EGGNOG             } from './modules/local/annotate_eggnog'
include { ANNOTATE_INTERPROSCAN       } from './modules/local/annotate_interproscan'
include { ANNOTATE_SIGNALP            } from './modules/local/annotate_signalp'
include { ANNOTATE_DEEPTMHMM          } from './modules/local/annotate_deeptmhmm'
include { CALC_PERCENT_IDENTITY       } from './modules/local/calc_percent_identity'
include { MAKE_REPORT                 } from './modules/local/make_report'
include { PREPARE_ALPHAFOLD_INPUTS    } from './modules/local/prepare_alphafold_inputs'
include { CURATE_RESULTS              } from './modules/local/curate_results'
include { GRAFT_PHENOTYPE             } from './subworkflows/local/graft_phenotype'

def helpMessage() {
    log.info """
    GraftingGeneFamilies v${workflow.manifest.version}

    Usage:
      nextflow run main.nf -profile hpc,conda \\
        --genes_of_interest data/genes_of_interest.txt \\
        --outdir results

    Key parameters:
      --species_yaml          Species list (default: conf/species.yaml)
      --local_genomes         Local protein, CDS, and GFF files for those species
                              (default: conf/local_genomes.yaml when that file exists)
      --genes_of_interest     gene name, then genus and species (WOX4<TAB>Solanum lycopersicum)
      --candidate_cds         optional characterized CDS FASTA; confirms the annotation CDS and protein.
                              Candidates missing from that file are looked up in the downloaded genome CDS.
      --outdir                Output directory
      --reuse_outputs         Skip a step whose published files match this run (default: true)
      --reuse_downloads       Skip download when 01_raw_proteomes already has that species (default: true).
                              False also repeats protein QC, CDS QC, BUSCO, and OrthoFinder.
      --reuse_proteome_qc     Skip protein QC when 02_clean_proteomes already has that species (default: true).
                              False also repeats CDS QC, BUSCO, and OrthoFinder.
      --reuse_cds_qc          Skip CDS QC when 03_clean_cds already has that species (default: true).
                              False also repeats the candidate CDS check and codon alignments.
      --reuse_busco           Skip BUSCO when 04_busco/<species> already has metrics (default: true).
                              False also repeats OrthoFinder.
      --busco_min_complete    Min Complete BUSCO % to keep a species (default: 90)
      --busco_lineage         Default lineage (default: embryophyta_odb10)
      --busco_download_path   Shared BUSCO download/cache directory on the server
      --reference_species_id  Fallback %ID species if the literature gene is missing from the alignment
      --run_eggnog / --run_interproscan / --run_signalp / --run_deeptmhmm
      --eggnog_data_dir       Path to eggNOG DB on the server
      --interproscan_dir      Path to InterProScan installation

    Database paths and run options are in conf/server.config.example.
    Copy conf/local_genomes.example.yaml to conf/local_genomes.yaml to read
    protein, CDS, and GFF files from this machine. A flag on the command
    line overrides the config file.
    """.stripIndent()
}

def loadSpecies(String yamlPath) {
    def text = new File(yamlPath).text
    def species = []
    def current = null
    def idLines = [:]
    text.split('\n').eachWithIndex { line, i ->
        def t = line.replaceAll(/#.*/, '').stripIndent().trim()
        if (t.startsWith('- id:')) {
            if (current) species << current
            current = [:]
            current.id = t.replaceFirst(/^- id:\s*/, '').replaceAll(/^["']|["']$/, '')
            idLines.get(current.id, []) << (i + 1)
        } else if (current != null && t.contains(':')) {
            def parts = t.split(':', 2)
            def key = parts[0].trim()
            def val = parts[1].trim().replaceAll(/^["']|["']$/, '')
            if (val == 'null' || val == '~' || val == '') {
                current[key] = null
            } else {
                current[key] = val
            }
        }
    }
    if (current) species << current
    // Every published file is named by species id, so a repeated id would overwrite another species.
    def repeated = idLines.findAll { id, lines -> lines.size() > 1 }
    if (repeated) {
        def detail = repeated.collect { id, lines -> "${id} (lines ${lines.join(', ')})" }.join('; ')
        error "Species ids must be unique in ${yamlPath}: ${detail}. Give each species its own id."
    }
    return species
}

def localGenomesPath() {
    if (params.local_genomes) {
        return params.local_genomes.toString()
    }
    def candidate = "${projectDir}/conf/local_genomes.yaml"
    return file(candidate).exists() ? candidate : null
}

def applyLocalGenomes(List species, String yamlPath) {
    if (!yamlPath) {
        return species
    }
    if (!file(yamlPath).exists()) {
        error "Local genomes config not found: ${yamlPath}"
    }
    def rows = loadSpecies(yamlPath)
    if (!rows) {
        log.info "No genome entries in ${yamlPath}; every species still comes from ${params.species_yaml}"
        return species
    }
    def byId = species.collectEntries { [(it.id): it] }
    def seen = [] as Set
    def used = []
    rows.each { row ->
        if (!row.id) {
            error "A genome entry in ${yamlPath} is missing id"
        }
        if (row.id in seen) {
            error "Genome ${row.id} is listed twice in ${yamlPath}"
        }
        seen << row.id
        def proteins = row.proteins ?: row.fasta ?: row.fasta_path
        def cds = row.cds ?: row.cds_path
        def gff = row.gff ?: row.gff_path
        if (!proteins) {
            error "Genome ${row.id} in ${yamlPath} needs a proteins path"
        }
        def proteinsFile = file(proteins)
        if (!proteinsFile.exists() || proteinsFile.size() == 0) {
            error "Proteins for ${row.id} were not found: ${proteins}"
        }
        if (cds) {
            def cdsFile = file(cds)
            if (!cdsFile.exists() || cdsFile.size() == 0) {
                error "CDS for ${row.id} were not found: ${cds}"
            }
        }
        if (gff) {
            def gffFile = file(gff)
            if (!gffFile.exists() || gffFile.size() == 0) {
                error "GFF for ${row.id} was not found: ${gff}"
            }
        }
        def genome = row.genome ?: row.genome_path
        if (genome) {
            def genomeFile = file(genome)
            if (!genomeFile.exists() || genomeFile.size() == 0) {
                error "Chromosome FASTA for ${row.id} was not found: ${genome}"
            }
        }
        def target = byId[row.id]
        if (!target) {
            if (!row.genus || !row.species) {
                error "Genome ${row.id} is not in ${params.species_yaml}. Add genus and species to ${yamlPath}, or add that species there."
            }
            target = [
                id           : row.id,
                genus        : row.genus,
                species      : row.species,
                busco_lineage: row.busco_lineage,
                notes        : row.notes
            ]
            species << target
            byId[row.id] = target
        } else {
            if (row.genus) target.genus = row.genus
            if (row.species) target.species = row.species
            if (row.busco_lineage) target.busco_lineage = row.busco_lineage
            if (row.notes) target.notes = row.notes
        }
        target.source = 'local'
        target.fasta_path = proteins
        target.cds_path = cds
        target.gff_path = gff
        target.genome_path = genome
        used << row.id
    }
    def remote = species.findAll { !(it.id in seen) }.collect { it.id }
    def where = remote ? "${remote.join(', ')} still come from ${params.species_yaml}" : "no species are left to download"
    log.info "Local genome files for ${used.join(', ')} from ${yamlPath}; ${where}"
    return species
}

def genomeDir() {
    def raw = params.genome_dir ?: "${params.outdir}/01_raw_proteomes"
    return raw.toString().replaceFirst(/^~/, System.getProperty('user.home'))
}

def loadReusePlan(List speciesIds) {
    def script = file("${projectDir}/bin/reuse_decisions.py").toString()
    def cmd = [
        "python3", script, "plan",
        "--outdir", file(params.outdir).toAbsolutePath().toString(),
        "--genome-dir", file(genomeDir()).toAbsolutePath().toString(),
        "--species", speciesIds.join(","),
        "--genes", file(params.genes_of_interest).toAbsolutePath().toString(),
        "--graft-matrix", file(params.graft_matrix).toAbsolutePath().toString(),
        "--reuse-outputs", "${params.reuse_outputs}",
        "--reuse-downloads", "${params.reuse_downloads}",
        "--reuse-proteome-qc", "${params.reuse_proteome_qc}",
        "--reuse-cds-qc", "${params.reuse_cds_qc}",
        "--reuse-busco", "${params.reuse_busco}",
        "--run-busco", "${params.run_busco}",
        "--run-patterns", "${params.run_evolutionary_patterns || params.run_graft_phenotype}",
    ].collect { it.toString() }
    def proc = new ProcessBuilder(cmd).start()
    def stdout = new ByteArrayOutputStream()
    def stderr = new ByteArrayOutputStream()
    proc.consumeProcessOutput(stdout, stderr)
    def code = proc.waitFor()
    if (code != 0) {
        error "Could not decide which published files to reuse.\n${stderr.toString('UTF-8')}"
    }
    def text = stdout.toString("UTF-8").trim()
    if (!text) {
        error "Could not decide which published files to reuse. The reuse plan was empty."
    }
    return new groovy.json.JsonSlurper().parseText(text)
}

def nonempty(path) {
    def f = file(path)
    return (f.exists() && f.size() > 0) ? f : null
}

def withRows(path) {
    if (!path) {
        return null
    }
    def reader = java.nio.file.Files.newBufferedReader(path)
    try {
        reader.readLine()
        def line
        while ((line = reader.readLine()) != null) {
            if (line.trim()) {
                return path
            }
        }
        return null
    } finally {
        reader.close()
    }
}

def firstLine(path) {
    def reader = java.nio.file.Files.newBufferedReader(path)
    try {
        return reader.readLine() ?: ""
    } finally {
        reader.close()
    }
}

def existingGenome(Map meta) {
    if (!params.reuse_outputs || !params.reuse_downloads) {
        return null
    }
    return nonempty("${genomeDir()}/${meta.id}.genome.fna")
}

def genomeSource(Map meta) {
    return (meta.source == 'ncbi' && meta.accession) || meta.genome_url || meta.genome_path
}

def existingDownload(Map meta) {
    if (!params.reuse_outputs || !params.reuse_downloads) {
        return null
    }
    def dir = genomeDir()
    def proteins = nonempty("${dir}/${meta.id}.proteins.faa")
    def cds = file("${dir}/${meta.id}.cds.fna")
    def gff = file("${dir}/${meta.id}.gff3")
    def provenance = nonempty("${dir}/${meta.id}.provenance.tsv")
    if (!proteins || !cds.exists() || !gff.exists() || !provenance) {
        return null
    }
    return [proteins, cds, gff, provenance]
}

def existingBusco(Map meta) {
    if (!ReuseHolder.plan?.busco) {
        return null
    }
    def dir = "${params.outdir}/04_busco/${meta.id}"
    def metrics = nonempty("${dir}/${meta.id}.busco_metrics.tsv")
    def status = nonempty("${dir}/${meta.id}.busco_status.txt")
    if (!metrics || !status) {
        return null
    }
    def verdict = status.text.trim().toLowerCase()
    if (!(verdict in ['pass', 'fail'])) {
        return null
    }
    if (!metrics.text.contains("${meta.id}")) {
        return null
    }
    return [metrics, status]
}

def existingProteomeQc(Map meta) {
    if (!ReuseHolder.plan?.proteome_qc) {
        return null
    }
    def dir = "${params.outdir}/02_clean_proteomes"
    def fasta = nonempty("${dir}/${meta.id}.clean.faa")
    def idMap = nonempty("${dir}/${meta.id}.id_map.tsv")
    // An id_map without gene_source predates one protein per gene for NCBI proteomes.
    if (!fasta || !idMap || !firstLine(idMap).contains("new_id") || !firstLine(idMap).contains("gene_source")) {
        return null
    }
    return [fasta, idMap]
}

def published(path) {
    if (!params.reuse_outputs) {
        return null
    }
    return nonempty(path)
}

def tsvColumn(path, String column) {
    if (!path) {
        return [] as Set
    }
    def lines = new File(path.toString()).readLines()
    if (!lines) {
        return [] as Set
    }
    def header = lines[0].split('\t', -1)
    def idx = header.findIndexOf { it == column }
    if (idx < 0) {
        return [] as Set
    }
    def values = [] as Set
    lines.drop(1).each { line ->
        if (!line.trim()) {
            return
        }
        def cols = line.split('\t', -1)
        if (idx < cols.length && cols[idx].trim()) {
            values << cols[idx].trim()
        }
    }
    return values
}

def orthogroupColumn(path) {
    return tsvColumn(path, 'Orthogroup')
}

def sameOrthogroups(stamp, table) {
    def want = orthogroupColumn(table)
    if (!want) {
        return false
    }
    if (!stamp) {
        return false
    }
    def have = new File(stamp.toString()).readLines().collect { it.trim() }.findAll { it } as Set
    return have == want
}

def idKeysOf(String seqId) {
    def keys = [seqId, seqId.replace('|', '_')] as Set
    def pipe = seqId.lastIndexOf('|')
    if (pipe >= 0 && pipe < seqId.length() - 1) {
        keys << seqId.substring(pipe + 1)
    }
    return keys
}

def orthogroupsWithProtein(fasta, table) {
    def keys = [] as Set
    new File(fasta.toString()).eachLine { line ->
        if (line.startsWith('>')) {
            def id = line.substring(1).split(/\s+/, 2)[0]
            keys.addAll(idKeysOf(id))
        }
    }
    def lines = new File(table.toString()).readLines()
    if (lines.size() < 2) {
        return [] as Set
    }
    def header = lines[0].split('\t', -1)
    def ogIdx = header.findIndexOf { it == 'Orthogroup' }
    def memIdx = header.findIndexOf { it == 'members' }
    def matchIdx = header.findIndexOf { it == 'matched_members' }
    def refIdx = header.findIndexOf { it == 'reference_member' }
    def covered = [] as Set
    lines.drop(1).each { line ->
        if (!line.trim() || ogIdx < 0) {
            return
        }
        def cols = line.split('\t', -1)
        def ids = []
        if (refIdx >= 0 && refIdx < cols.length) {
            ids << cols[refIdx]
        }
        if (matchIdx >= 0 && matchIdx < cols.length) {
            ids.addAll(cols[matchIdx].split(';') as List)
        }
        if (memIdx >= 0 && memIdx < cols.length) {
            ids.addAll(cols[memIdx].split(',') as List)
        }
        def hit = ids.any { raw ->
            def id = raw?.trim()
            id && idKeysOf(id).any { keys.contains(it) }
        }
        if (hit) {
            covered << cols[ogIdx].trim()
        }
    }
    return covered
}

def discard(channel) {
    channel.subscribe { }
}

def existingOrthofinder() {
    def listed = ReuseHolder.plan?.orthofinder_dir
    if (!listed) {
        return null
    }
    def found = new File(listed.toString())
    def groups = nonempty("${found}/Orthogroups/Orthogroups.tsv")
    def alignments = new File(found, "MultipleSequenceAlignments")
    def tree = nonempty("${found}/Species_Tree/SpeciesTree_rooted.txt")
    if (!groups || !alignments.isDirectory() || !tree) {
        return null
    }
    def genes = new File(found, "Gene_Trees")
    def resolved = new File(found, "Resolved_Gene_Trees")
    def seqids = new File(found, "WorkingDirectory/SequenceIDs.txt")
    return [
        results   : file(found.toString()),
        alignments: file(new File(found, "MultipleSequenceAlignments").toString()),
        tree      : file(new File(found, "Species_Tree/SpeciesTree_rooted.txt").toString()),
        genes     : genes.isDirectory() ? file(genes.toString()) : file("${projectDir}/assets/empty.tsv"),
        resolved  : resolved.isDirectory() ? file(resolved.toString()) : file("${projectDir}/assets/empty.tsv"),
        seqids    : seqids.isFile() && seqids.length() > 0 ? file(seqids.toString()) : file("${projectDir}/assets/empty.tsv"),
    ]
}

def speciesIdsCurrent() {
    def prior = existingOrthofinder()
    if (!prior) {
        return false
    }
    return new File(prior.results.toString(), ".species_ids_short").exists()
}

def orthogroupsCurrent() {
    return speciesIdsCurrent() && ReuseHolder.plan?.selection_current == true
}

def existingSelection() {
    if (!ReuseHolder.plan?.selection_current) {
        return null
    }
    def dir = "${params.outdir}/06_selected_orthogroups"
    def tsv = published("${dir}/selected_orthogroups.tsv")
    def list = published("${dir}/selected_orthogroups.txt")
    def crosswalk = published("${dir}/gene_id_crosswalk.tsv")
    if (!tsv || !list || !crosswalk) {
        return null
    }
    if (!firstLine(tsv).contains("Orthogroup") || !firstLine(crosswalk).contains("query_gene")) {
        return null
    }
    return [tsv, list, crosswalk]
}

def existingCandidateCheck() {
    if (!ReuseHolder.plan?.candidate_cds_current) {
        return null
    }
    def dir = "${params.outdir}/06_selected_orthogroups"
    def summary = published("${dir}/candidate_cds_check.summary.txt")
    def report = published("${dir}/candidate_cds_check.tsv")
    if (!summary || !report || firstLine(summary).trim().toLowerCase() != 'pass') {
        return null
    }
    return [summary, report]
}

def existingCodonAlignments() {
    if (!ReuseHolder.plan?.codon_current) {
        return null
    }
    def dir = "${params.outdir}/07_codon_alignments"
    def report = published("${dir}/codon_alignment_report.tsv")
    def alignments = new File(file("${dir}/codon_alignments").toString())
    if (!report || !alignments.isDirectory()) {
        return null
    }
    return [file(alignments.toString()), report]
}

def existingIdentity() {
    if (!orthogroupsCurrent()) {
        return null
    }
    def dir = "${params.outdir}/08_percent_identity"
    def pairwise = published("${dir}/pairwise_percent_identity.tsv")
    def summary = published("${dir}/summary_percent_identity.tsv")
    def pairs = published("${dir}/identity_matrix_pairs.tsv")
    def labels = published("${dir}/identity_matrix_labels.tsv")
    def matrices = new File(file("${dir}/identity_matrices").toString())
    if (!pairwise || !summary || !pairs || !labels || !matrices.isDirectory()) {
        return null
    }
    return [pairwise, summary, pairs, labels, file(matrices.toString())]
}

def existingReport() {
    if (!orthogroupsCurrent()) {
        return null
    }
    def dir = "${params.outdir}/13_tables"
    def table = published("${dir}/gene_families_of_interest.tsv")
    def wide = published("${dir}/gene_families_pctid_by_species.tsv")
    if (!table || !wide) {
        return null
    }
    return [table, wide]
}

def existingHandoff() {
    if (!orthogroupsCurrent()) {
        return null
    }
    def dir = new File(file("${params.outdir}/11_alphafold_inputs/alphafold_inputs").toString())
    def manifest = published("${dir}/manifest.tsv")
    if (!params.reuse_outputs || !dir.isDirectory() || !manifest) {
        return null
    }
    def about = new File("${dir}/README.txt")
    if (!about.exists() || !about.getText("UTF-8").contains("closest ortholog in each other species")) {
        return null
    }
    return file(dir.toString())
}

def existingCurated() {
    if (!orthogroupsCurrent()) {
        return null
    }
    def dir = "${params.outdir}/15_curated"
    def pages = ["index.html", "genomes.html", "protein_alignments.html", "codon_alignments.html", "structures.html"]
    if (!pages.every { published("${dir}/${it}") }) {
        return null
    }
    def readme = nonempty("${dir}/README.txt")
    if (!readme) {
        return null
    }
    def about = new File(readme.toString()).getText("UTF-8")
    if (!about.contains("feature switch keeps alignments")) {
        return null
    }
    if (!about.contains("Transmembrane filter keeps families")) {
        return null
    }
    if (!about.contains("characterized protein together")) {
        return null
    }
    if (!about.contains("not written across the cartoon")) {
        return null
    }
    if (!about.contains("closest protein in each other species")) {
        return null
    }
    if (!about.contains("structure_comparisons.html sorts homologs")) {
        return null
    }
    if (!about.contains("candidates.html keeps a family")) {
        return null
    }
    if (!about.contains("Same-species paralogs are left out")) {
        return null
    }
    return file("${dir}/index.html")
}

def existingCdsQc(Map meta) {
    if (!ReuseHolder.plan?.cds_qc) {
        return null
    }
    def dir = "${params.outdir}/03_clean_cds"
    def report = nonempty("${dir}/${meta.id}.cds_qc_report.tsv")
    if (!report || !firstLine(report).contains("n_cds_kept")) {
        return null
    }
    // An empty download keeps the report and does not write a FASTA.
    return [nonempty("${dir}/${meta.id}.clean.cds.fna"), report]
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }

    log.info "Using conf/server.config.example for database paths and options"
    if (params.reuse_outputs) {
        log.info "A step is skipped only when its published files match this run. --reuse_outputs false runs every step."
    }

    def species_list = loadSpecies(params.species_yaml)
    if (!species_list) {
        error "No species parsed from ${params.species_yaml}"
    }
    species_list = applyLocalGenomes(species_list, localGenomesPath())
    ReuseHolder.plan = loadReusePlan(species_list.collect { it.id })
    if (ReuseHolder.plan.early_reason) {
        log.warn ReuseHolder.plan.early_reason.toString()
    }
    if (ReuseHolder.plan.orthofinder_reason) {
        log.warn ReuseHolder.plan.orthofinder_reason.toString()
    }

    Channel
        .fromList(species_list)
        .map { s ->
            [
                id            : s.id,
                genus         : s.genus,
                species       : s.species,
                source        : s.source,
                accession     : s.accession,
                fasta_url     : s.fasta_url,
                cds_url       : s.cds_url,
                gff_url       : s.gff_url,
                genome_url    : s.genome_url,
                fasta_path    : s.fasta_path,
                cds_path      : s.cds_path,
                gff_path      : s.gff_path,
                genome_path   : s.genome_path,
                busco_lineage : s.busco_lineage ?: params.busco_lineage,
                notes         : s.notes
            ]
        }
        .set { ch_species }

    // Download proteins + CDS → QC/rename.
    // A species already in 01_raw_proteomes is not downloaded again.
    ch_species
        .map { meta -> tuple(meta, existingDownload(meta)) }
        .branch { meta, prior ->
            existing: prior != null
            fetch: prior == null
        }
        .set { ch_download }

    ch_download.existing
        .multiMap { meta, prior ->
            notice: "${meta.id} (${meta.source}): ${prior[0]}"
            fasta: tuple(meta, prior[0])
            cds: tuple(meta, prior[1])
            gff: tuple(meta, prior[2])
            provenance: tuple(meta, prior[3])
        }
        .set { ch_kept_download }

    ch_kept_download.notice.subscribe { msg ->
        log.info "Reusing downloaded proteome for ${msg}"
    }
    DOWNLOAD_PROTEOME(ch_download.fetch.map { meta, prior -> meta })
    // A proteome that was downloaded before chromosome FASTA was part of
    // this step keeps its proteins and gains only the assembly sequence.
    DOWNLOAD_GENOME(
        ch_download.existing
            .map { meta, prior -> meta }
            .filter { meta -> !existingGenome(meta) && genomeSource(meta) }
    )

    ch_raw_fasta = ch_kept_download.fasta.mix(DOWNLOAD_PROTEOME.out.fasta)
    ch_raw_cds = ch_kept_download.cds.mix(DOWNLOAD_PROTEOME.out.cds)
    // QC renames CDS onto protein ids and drops the GenBank header.
    // The candidate check still needs locus_tag and protein_id from the raw file.
    ch_raw_cds
        .multiMap { meta, cds ->
            qc: tuple(meta, cds)
            catalog: cds
        }
        .set { ch_raw_cds_split }
    ch_raw_gff = ch_kept_download.gff.mix(DOWNLOAD_PROTEOME.out.gff)
    ch_raw_provenance = ch_kept_download.provenance.mix(DOWNLOAD_PROTEOME.out.provenance)

    ch_raw_gff
        .multiMap { meta, gff ->
            qc: tuple(meta, gff)
            select: gff
        }
        .set { ch_gff_split }

    ch_raw_fasta
        .join(ch_gff_split.qc, by: 0)
        .map { meta, fasta, gff -> tuple(meta, fasta, gff, existingProteomeQc(meta)) }
        .branch { meta, fasta, gff, prior ->
            reuse: prior != null
            run: prior == null
        }
        .set { ch_prot_qc }

    ch_prot_qc.reuse
        .multiMap { meta, fasta, gff, prior ->
            notice: "${meta.id}: ${prior[0]}"
            fasta: tuple(meta, prior[0])
            id_map: tuple(meta, prior[1])
        }
        .set { ch_prot_kept }
    ch_prot_kept.notice.subscribe { msg ->
        log.info "Reusing protein QC for ${msg}"
    }
    QC_PROTEOME(ch_prot_qc.run.map { meta, fasta, gff, prior -> tuple(meta, fasta, gff) })

    ch_clean_fasta = ch_prot_kept.fasta.mix(QC_PROTEOME.out.fasta)
    ch_clean_id_map = ch_prot_kept.id_map.mix(QC_PROTEOME.out.id_map)
    ch_clean_fasta
        .multiMap { meta, fa ->
            cds: tuple(meta, fa)
            downstream: tuple(meta, fa)
            check: fa
        }
        .set { ch_fasta_split }
    ch_clean_id_map
        .multiMap { meta, id_map ->
            cds: tuple(meta, id_map)
            downstream: tuple(meta, id_map)
        }
        .set { ch_id_split }

    // Align CDS to retained proteins (same IDs); trim ORFs when transcripts include UTRs.
    // A species already in 03_clean_cds is not processed again.
    ch_raw_cds_split.qc
        .join(ch_fasta_split.cds, by: 0)
        .join(ch_id_split.cds, by: 0)
        .map { meta, cds, proteins, id_map -> tuple(meta, cds, proteins, id_map, existingCdsQc(meta)) }
        .branch { meta, cds, proteins, id_map, prior ->
            reuse: prior != null
            run: prior == null
        }
        .set { ch_cds_qc }

    ch_cds_qc.reuse
        .multiMap { meta, cds, proteins, id_map, prior ->
            notice: prior[0] ? "${meta.id}: ${prior[0]}" : "${meta.id}: no CDS retained"
            cds: tuple(meta, prior[0])
        }
        .set { ch_cds_kept }
    ch_cds_kept.notice.subscribe { msg ->
        log.info "Reusing CDS QC for ${msg}"
    }
    QC_CDS(ch_cds_qc.run.map { meta, cds, proteins, id_map, prior -> tuple(meta, cds, proteins, id_map) })

    ch_clean_cds = ch_cds_kept.cds
        .filter { meta, path -> path }
        .mix(QC_CDS.out.cds)
    ch_clean_cds
        .multiMap { meta, cds ->
            check: cds
            codon: cds
        }
        .set { ch_cds_split }

    // -------------------------------------------------------------------------
    // BUSCO completeness gate — failing species are dropped before OrthoFinder
    // -------------------------------------------------------------------------
    if (params.run_busco) {
        ch_fasta_split.downstream
            .join(ch_id_split.downstream, by: 0)
            .map { meta, fasta, id_map -> tuple(meta, fasta, id_map, existingBusco(meta)) }
            .branch { meta, fasta, id_map, prior ->
                reuse: prior != null
                run: prior == null
            }
            .set { ch_busco }

        ch_busco.reuse
            .multiMap { meta, fasta, id_map, prior ->
                notice: "${meta.id}: ${prior[1]}"
                gate: tuple(meta, fasta, id_map, prior[0], prior[1])
                summary: prior[0]
            }
            .set { ch_busco_kept }
        ch_busco.run
            .multiMap { meta, fasta, id_map, prior ->
                busco: tuple(meta, fasta)
                gate: tuple(meta, fasta, id_map)
            }
            .set { ch_busco_run }

        ch_busco_kept.notice.subscribe { msg ->
            log.info "Reusing BUSCO results for ${msg}"
        }
        RUN_BUSCO(ch_busco_run.busco)

        ch_busco_kept.gate
            .mix(
                ch_busco_run.gate
                    .join(RUN_BUSCO.out.metrics, by: 0)
                    .join(RUN_BUSCO.out.status, by: 0)
            )
            .set { ch_busco_gate_in }

        FILTER_BUSCO(ch_busco_gate_in)

        COLLECT_BUSCO_SUMMARY(
            ch_busco_kept.summary
                .mix(RUN_BUSCO.out.metrics.map { _meta, metrics -> metrics })
                .collect()
        )
        ch_busco_summary = COLLECT_BUSCO_SUMMARY.out.summary

        FILTER_BUSCO.out.pass_fasta
            .toList()
            .map { rows ->
                def n = rows.size()
                def min_n = params.busco_min_species as int
                if (n < min_n) {
                    error "BUSCO gate: only ${n} species passed (>= ${params.busco_min_complete}% Complete). Need >= ${min_n}. See ${params.outdir}/04_busco/"
                }
                log.info "BUSCO gate: ${n} species passed (>= ${params.busco_min_complete}% Complete)"
                rows
            }
            .flatMap { it }
            .set { ch_pass_fasta }

        FILTER_BUSCO.out.pass_id_map
            .map { _meta, m -> m }
            .collect()
            .set { ch_id_maps }

        ch_pass_fasta
            .map { _meta, fa -> fa }
            .collect()
            .set { ch_proteomes }
    } else {
        log.warn "BUSCO gate disabled (--run_busco false); all QC'd proteomes proceed"
        ch_busco_summary = Channel.fromPath("${projectDir}/assets/empty.tsv")
        ch_fasta_split.downstream
            .map { _meta, fa -> fa }
            .collect()
            .set { ch_proteomes }

        ch_id_split.downstream
            .map { _meta, m -> m }
            .collect()
            .set { ch_id_maps }
    }

    // OrthoFinder (MSA mode so alignments are available for %ID).
    // A finished Results_* directory in 05_orthofinder is used as-is.
    def orthofinderPrior = existingOrthofinder()
    if (orthofinderPrior && speciesIdsCurrent()) {
        log.info "Reusing OrthoFinder results: ${orthofinderPrior.results}"
        ch_of_results = Channel.value(orthofinderPrior.results)
        ch_of_alignments = Channel.value(orthofinderPrior.alignments)
        ch_species_tree = Channel.value(orthofinderPrior.tree)
        ch_gene_trees = Channel.value(orthofinderPrior.genes)
        ch_resolved_trees = Channel.value(orthofinderPrior.resolved)
        ch_sequence_ids = Channel.value(orthofinderPrior.seqids)
    } else if (orthofinderPrior) {
        log.warn "Rewriting OrthoFinder names to short species ids (Ath, not Ath_clean_Ath)"
        NORMALIZE_ORTHOFINDER_IDS(orthofinderPrior.results)
        ch_of_results = NORMALIZE_ORTHOFINDER_IDS.out.results
        ch_of_alignments = NORMALIZE_ORTHOFINDER_IDS.out.alignments
        ch_species_tree = NORMALIZE_ORTHOFINDER_IDS.out.species_tree
        ch_gene_trees = NORMALIZE_ORTHOFINDER_IDS.out.gene_trees.ifEmpty(file("${projectDir}/assets/empty.tsv"))
        ch_resolved_trees = NORMALIZE_ORTHOFINDER_IDS.out.resolved_gene_trees.ifEmpty(file("${projectDir}/assets/empty.tsv"))
        ch_sequence_ids = NORMALIZE_ORTHOFINDER_IDS.out.sequence_ids.ifEmpty(file("${projectDir}/assets/empty.tsv"))
    } else {
        RUN_ORTHOFINDER(ch_proteomes)
        ch_of_results = RUN_ORTHOFINDER.out.results
        ch_of_alignments = RUN_ORTHOFINDER.out.alignments
        ch_species_tree = RUN_ORTHOFINDER.out.species_tree
        ch_gene_trees = RUN_ORTHOFINDER.out.gene_trees.ifEmpty(file("${projectDir}/assets/empty.tsv"))
        ch_resolved_trees = RUN_ORTHOFINDER.out.resolved_gene_trees.ifEmpty(file("${projectDir}/assets/empty.tsv"))
        ch_sequence_ids = RUN_ORTHOFINDER.out.sequence_ids.ifEmpty(file("${projectDir}/assets/empty.tsv"))
    }

    // Select orthogroups containing genes of interest
    ch_goi = Channel.fromPath(params.genes_of_interest, checkIfExists: true).first()
    ch_gffs = ch_gff_split.select.collect()

    def selectionPrior = existingSelection()
    if (!selectionPrior && ReuseHolder.plan.selection_reason) {
        log.warn ReuseHolder.plan.selection_reason.toString()
    }
    if (selectionPrior) {
        log.info "Reusing selected orthogroups: ${selectionPrior[0]}"
        ch_crosswalk = Channel.value(selectionPrior[2])
        ch_sel_tsv_raw = Channel.value(selectionPrior[0])
        ch_sel_list_raw = Channel.value(selectionPrior[1])
        discard(ch_id_maps)
        discard(ch_gffs)
    } else {
        SELECT_ORTHOGROUPS(
            ch_of_results,
            ch_goi,
            ch_id_maps,
            ch_gffs
        )
        ch_crosswalk = SELECT_ORTHOGROUPS.out.crosswalk
        ch_sel_tsv_raw = SELECT_ORTHOGROUPS.out.tsv
        ch_sel_list_raw = SELECT_ORTHOGROUPS.out.list
    }

    // Optional confirmation that the resolved annotation CDS and protein
    // are the characterized gene. Downstream steps wait on this when the
    // FASTA is set, and a strict failure stops the run before annotation.
    if (params.candidate_cds) {
        def checkPrior = existingCandidateCheck()
        if (!checkPrior && ReuseHolder.plan.candidate_reason) {
            log.warn ReuseHolder.plan.candidate_reason.toString()
        }
        if (checkPrior) {
            log.info "Reusing candidate CDS check: ${checkPrior[1]}"
            ch_candidate_report = Channel.value(checkPrior[1])
            ch_sel_tsv = ch_sel_tsv_raw
            ch_sel_list = ch_sel_list_raw
            discard(ch_crosswalk)
            discard(ch_fasta_split.check)
            discard(ch_cds_split.check)
            discard(ch_raw_cds_split.catalog)
        } else {
            ch_clean_proteins = ch_fasta_split.check
                .collect()
                .ifEmpty([])
                .map { files -> files ?: [file("${projectDir}/assets/empty.tsv")] }
            ch_clean_cds = ch_cds_split.check
                .collect()
                .ifEmpty([])
                .map { files -> files ?: [file("${projectDir}/assets/empty.tsv")] }

            ch_annotation_cds = ch_raw_cds_split.catalog
                .collect()
                .ifEmpty([])
                .map { files -> files ?: [file("${projectDir}/assets/empty.tsv")] }

            CHECK_CANDIDATE_CDS(
                ch_crosswalk,
                ch_clean_proteins,
                ch_clean_cds,
                Channel.fromPath(params.candidate_cds, checkIfExists: true),
                ch_annotation_cds
            )

            ch_candidate_report = CHECK_CANDIDATE_CDS.out.summary
                .combine(CHECK_CANDIDATE_CDS.out.report)
                .map { summary, report ->
                    def lines = summary.text.readLines()
                    def verdict = lines ? lines[0].trim() : "fail"
                    def detail = lines.drop(1).join(" ")
                    if (verdict == "fail" && params.candidate_cds_strict) {
                        error "Candidate CDS check failed. ${detail} See ${params.outdir}/06_selected_orthogroups/candidate_cds_check.tsv"
                    }
                    if (verdict == "fail") {
                        log.warn "Candidate CDS check found mismatches. ${detail} See ${params.outdir}/06_selected_orthogroups/candidate_cds_check.tsv"
                    } else {
                        log.info "Candidate CDS check passed. ${detail}"
                    }
                    report
                }
            // Downstream steps wait until the check has passed.
            ch_sel_tsv = ch_sel_tsv_raw
                .combine(ch_candidate_report)
                .map { tsv, _report -> tsv }
            ch_sel_list = ch_sel_list_raw
                .combine(ch_candidate_report)
                .map { og_list, _report -> og_list }
        }
    } else {
        ch_candidate_report = Channel.fromPath("${projectDir}/assets/empty.tsv")
        ch_sel_tsv = ch_sel_tsv_raw
        ch_sel_list = ch_sel_list_raw
        discard(ch_crosswalk)
        ch_fasta_split.check.subscribe { }
        ch_raw_cds_split.catalog.subscribe { }
    }

    // Protein-MSA-guided codon alignments (for HyPhy / selection)
    def codonPrior = params.build_codon_alignments ? existingCodonAlignments() : null
    if (!codonPrior && params.build_codon_alignments && ReuseHolder.plan.codon_reason) {
        log.warn ReuseHolder.plan.codon_reason.toString()
    }
    if (codonPrior) {
        log.info "Reusing codon alignments: ${codonPrior[0]}"
        ch_codon_dir = Channel.value(codonPrior[0])
        ch_codon_report = Channel.value(codonPrior[1])
        discard(ch_cds_split.codon)
    } else if (params.build_codon_alignments) {
        BUILD_CODON_ALIGNMENTS(
            ch_sel_list,
            ch_of_alignments,
            ch_of_results,
            ch_cds_split.codon.collect()
        )
        ch_codon_dir = BUILD_CODON_ALIGNMENTS.out.dir
        ch_codon_report = BUILD_CODON_ALIGNMENTS.out.report
    } else if (params.codon_alignments_dir) {
        ch_codon_dir = Channel.fromPath(params.codon_alignments_dir, checkIfExists: true).first()
        ch_codon_report = Channel.fromPath("${projectDir}/assets/empty.tsv")
        ch_cds_split.codon.subscribe { }
    } else {
        ch_codon_dir = Channel.fromPath("${projectDir}/assets/empty.tsv").first()
        ch_codon_report = Channel.fromPath("${projectDir}/assets/empty.tsv")
        ch_cds_split.codon.subscribe { }
    }

    // Extract only selected OG proteins for annotation
    def proteinsPrior = published("${params.outdir}/06_selected_orthogroups/selected_og_proteins.faa")
    if (proteinsPrior && existingOrthofinder() && !speciesIdsCurrent()) {
        log.warn "Selected proteins still use the long OrthoFinder species prefix; extracting them again"
        proteinsPrior = null
    } else if (proteinsPrior && !orthogroupsCurrent()) {
        proteinsPrior = null
    }
    def proteinOgs = published("${params.outdir}/06_selected_orthogroups/selected_og_proteins.ogs")
    def selectedTable = nonempty("${params.outdir}/06_selected_orthogroups/selected_orthogroups.tsv")
    if (proteinsPrior && !sameOrthogroups(proteinOgs, selectedTable)) {
        log.warn "Selected proteins do not list the same orthogroups; extracting them again"
        proteinsPrior = null
    }
    if (proteinsPrior) {
        log.info "Reusing selected proteins: ${proteinsPrior}"
        ch_ann_fasta = Channel.value(proteinsPrior)
    } else {
        EXTRACT_SELECTED_PROTEINS(ch_sel_tsv, ch_proteomes)
        ch_ann_fasta = EXTRACT_SELECTED_PROTEINS.out.fasta
    }
    if (orthofinderPrior && proteinsPrior) {
        discard(ch_proteomes)
    }

    def eggnogPrior = params.run_eggnog ? published("${params.outdir}/10_annotation/eggnog/eggnog.emapper.annotations") : null
    def ipsPrior = params.run_interproscan ? published("${params.outdir}/10_annotation/interproscan/interproscan.tsv") : null
    def signalpPrior = params.run_signalp ? published("${params.outdir}/10_annotation/signalp/signalp.tsv") : null
    def tmPrior = params.run_deeptmhmm ? withRows(published("${params.outdir}/10_annotation/deeptmhmm/deeptmhmm.tsv")) : null
    if (!proteinsPrior && (eggnogPrior || ipsPrior || signalpPrior || tmPrior)) {
        log.warn "Annotations will be run again because the selected proteins are being extracted again"
        eggnogPrior = null
        ipsPrior = null
        signalpPrior = null
        tmPrior = null
    }
    def annotationRan = false
    if (eggnogPrior) {
        log.info "Reusing eggNOG annotations: ${eggnogPrior}"
        ch_eggnog = Channel.value(eggnogPrior)
    } else if (params.run_eggnog) {
        ANNOTATE_EGGNOG(ch_ann_fasta)
        ch_eggnog = ANNOTATE_EGGNOG.out.annotations
        annotationRan = true
    } else {
        ch_eggnog = Channel.value(file("${projectDir}/assets/empty.tsv"))
    }
    if (ipsPrior) {
        log.info "Reusing InterProScan annotations: ${ipsPrior}"
        ch_ips = Channel.value(ipsPrior)
    } else if (params.run_interproscan) {
        ANNOTATE_INTERPROSCAN(ch_ann_fasta)
        ch_ips = ANNOTATE_INTERPROSCAN.out.tsv
        annotationRan = true
    } else {
        ch_ips = Channel.value(file("${projectDir}/assets/empty.tsv"))
    }
    if (signalpPrior) {
        log.info "Reusing SignalP annotations: ${signalpPrior}"
        ch_signalp = Channel.value(signalpPrior)
    } else if (params.run_signalp) {
        ANNOTATE_SIGNALP(ch_ann_fasta)
        ch_signalp = ANNOTATE_SIGNALP.out.tsv
        annotationRan = true
    } else {
        ch_signalp = Channel.value(file("${projectDir}/assets/empty.tsv"))
    }
    if (tmPrior) {
        log.info "Reusing DeepTMHMM annotations: ${tmPrior}"
        ch_tm = Channel.value(tmPrior)
    } else if (params.run_deeptmhmm) {
        ANNOTATE_DEEPTMHMM(ch_ann_fasta)
        ch_tm = ANNOTATE_DEEPTMHMM.out.tsv
        annotationRan = true
    } else {
        ch_tm = Channel.value(file("${projectDir}/assets/empty.tsv"))
    }

    def identityPrior = existingIdentity()
    if (identityPrior) {
        def want = selectedTable ? orthogroupColumn(selectedTable) : [] as Set
        if (!want || orthogroupColumn(identityPrior[1]) != want) {
            log.warn "Percent identity does not list the same orthogroups; calculating it again"
            identityPrior = null
        }
    }
    if (identityPrior) {
        log.info "Reusing percent identity: ${identityPrior[1]}"
        ch_id_pairwise = Channel.value(identityPrior[0])
        ch_id_summary = Channel.value(identityPrior[1])
        ch_id_pairs = Channel.value(identityPrior[2])
        ch_id_labels = Channel.value(identityPrior[3])
    } else {
        CALC_PERCENT_IDENTITY(ch_sel_list, ch_sel_tsv, ch_of_alignments)
        ch_id_pairwise = CALC_PERCENT_IDENTITY.out.pairwise
        ch_id_summary = CALC_PERCENT_IDENTITY.out.summary
        ch_id_pairs = CALC_PERCENT_IDENTITY.out.matrix_pairs
        ch_id_labels = CALC_PERCENT_IDENTITY.out.matrix_labels
    }

    def reportPrior = existingReport()
    if (reportPrior && !identityPrior) {
        log.warn "Family tables predate the current percent identity; building them again"
        reportPrior = null
    } else if (reportPrior) {
        def want = selectedTable ? orthogroupColumn(selectedTable) : [] as Set
        if (!want || orthogroupColumn(reportPrior[0]) != want) {
            log.warn "Family tables do not list the same orthogroups; building them again"
            reportPrior = null
        }
    }
    if (reportPrior) {
        log.info "Reusing family tables: ${reportPrior[0]}"
        ch_report_table = Channel.value(reportPrior[0])
        ch_report_wide = Channel.value(reportPrior[1])
        discard(ch_eggnog)
    } else {
        MAKE_REPORT(
            ch_sel_tsv,
            ch_id_summary,
            ch_id_pairwise,
            ch_eggnog,
            ch_ips,
            ch_signalp,
            ch_tm
        )
        ch_report_table = MAKE_REPORT.out.table
        ch_report_wide = MAKE_REPORT.out.wide
    }

    // Evolutionary patterns (selection, convergence, ASR, divergence)
    // BEFORE the AlphaFold handoff, so folding can follow that evidence.
    def runPatterns = params.run_evolutionary_patterns || params.run_graft_phenotype
    def rankingPrior = runPatterns ? published("${params.outdir}/09_evolutionary_patterns/graft_candidate_ranking.tsv") : null
    if (rankingPrior && (!ReuseHolder.plan.ranking_current || !speciesIdsCurrent())) {
        if (ReuseHolder.plan.ranking_reason) {
            log.warn ReuseHolder.plan.ranking_reason.toString()
        } else if (!speciesIdsCurrent()) {
            log.warn "Graft ranking was built from the long OrthoFinder species prefix; ranking the families again"
        }
        rankingPrior = null
    }
    if (rankingPrior) {
        log.info "Reusing evolutionary patterns: ${rankingPrior}"
        ch_af_priority = Channel.value(rankingPrior)
    } else if (runPatterns) {
        ch_og_alns = ch_sel_list
            .splitText()
            .map { it.trim() }
            .filter { it }
            .combine(ch_of_alignments)
            .map { og, alndir ->
                def cand = ['.fa', '.faa', '.fasta', '.aln']
                    .collect { ext -> file("${alndir}/${og}${ext}") }
                    .find { it.exists() }
                cand ? tuple(og, cand) : null
            }
            .filter { it != null }

        ch_codon = Channel.empty()
        if (params.run_hyphy) {
            if (params.build_codon_alignments || codonPrior) {
                ch_codon = ch_codon_dir
                    .flatMap { dir ->
                        def list = file("${dir}/*.codon.fna")
                        def files = list instanceof List ? list : [list]
                        files.findAll { it && it.exists() }.collect { f ->
                            def og = f.name.replaceAll(/\.codon\.fna$/, '')
                            tuple(og, f, file("${params.outdir}/09_evolutionary_patterns/asr/${og}/${og}.treefile"))
                        }
                    }
            } else if (params.codon_alignments_dir) {
                ch_codon = Channel
                    .fromPath("${params.codon_alignments_dir}/*.{fa,fasta,fna}")
                    .map { f -> tuple(f.simpleName.replaceAll(/\.codon$/, ''), f, file('NO_TREE')) }
            } else {
                error "--run_hyphy true requires --build_codon_alignments true or --codon_alignments_dir"
            }
        }

        GRAFT_PHENOTYPE(
            Channel.fromPath(params.graft_matrix, checkIfExists: true),
            ch_species_tree,
            ch_sel_list,
            ch_of_alignments,
            ch_og_alns,
            ch_codon,
            ch_codon_dir
        )
        ch_af_priority = GRAFT_PHENOTYPE.out.ranking
    } else {
        ch_af_priority = Channel.value(file("${projectDir}/assets/empty.tsv"))
    }

    def handoffPrior = params.prepare_alphafold ? existingHandoff() : null
    if (handoffPrior && runPatterns && !rankingPrior) {
        if (!ReuseHolder.plan.ranking_reason) {
            log.warn "Rebuilding the AlphaFold handoff because the evolutionary-pattern ranking is being calculated again"
        }
        handoffPrior = null
    }
    if (handoffPrior && (!proteinsPrior || !identityPrior)) {
        log.warn "Rebuilding the AlphaFold handoff from the current proteins and percent identity"
        handoffPrior = null
    } else if (handoffPrior && proteinsPrior && selectedTable) {
        def covered = orthogroupsWithProtein(proteinsPrior, selectedTable)
        def staged = orthogroupColumn(file("${handoffPrior}/manifest.tsv"))
        def selectedOgs = orthogroupColumn(selectedTable)
        if (!selectedOgs || staged != covered) {
            log.warn "AlphaFold handoff sequences do not match the orthogroups that have a protein; rebuilding it"
            handoffPrior = null
        }
    }
    if (handoffPrior) {
        log.info "Reusing AlphaFold handoff: ${handoffPrior}"
        ch_handoff = Channel.value(handoffPrior)
        ch_rank_curated = ch_af_priority
    } else if (params.prepare_alphafold) {
        PREPARE_ALPHAFOLD_INPUTS(
            ch_sel_tsv,
            ch_id_summary,
            ch_id_pairwise,
            ch_ann_fasta,
            ch_af_priority
        )
        ch_handoff = PREPARE_ALPHAFOLD_INPUTS.out.handoff
        ch_rank_curated = ch_af_priority
    } else {
        ch_handoff = Channel.value(file("${projectDir}/assets/empty.tsv"))
        ch_rank_curated = ch_af_priority
    }

    // Channels left with no process are closed here. A value channel can be
    // read by every step that still runs, so only a fully skipped input is closed.
    def curatedPrior = existingCurated()
    if (curatedPrior && runPatterns && !rankingPrior) {
        if (!ReuseHolder.plan.ranking_reason) {
            log.warn "Rebuilding the curated report because the evolutionary-pattern ranking is being calculated again"
        }
        curatedPrior = null
    }
    if (curatedPrior && !reportPrior) {
        log.warn "Rebuilding the curated report so its alignments include the current orthogroups"
        curatedPrior = null
    }
    if (selectionPrior && !(params.build_codon_alignments && !codonPrior)) {
        discard(ch_of_results)
    }
    def useAlignments = (params.build_codon_alignments && !codonPrior) || !identityPrior || (runPatterns && !rankingPrior) || !curatedPrior
    if (!useAlignments) {
        discard(ch_of_alignments)
    }
    def useLists = (params.build_codon_alignments && !codonPrior) || !identityPrior || (runPatterns && !rankingPrior)
    if (!useLists) {
        discard(ch_sel_list)
    }
    def useSelectedTsv = !proteinsPrior || !identityPrior || !reportPrior || (params.prepare_alphafold && !handoffPrior)
    if (!useSelectedTsv) {
        discard(ch_sel_tsv)
    }
    def useFasta = annotationRan || (params.prepare_alphafold && !handoffPrior)
    if (!useFasta) {
        discard(ch_ann_fasta)
    }
    if (reportPrior && handoffPrior) {
        discard(ch_id_summary)
        discard(ch_id_pairwise)
    } else if (reportPrior && !params.prepare_alphafold) {
        discard(ch_id_summary)
        discard(ch_id_pairwise)
    }

    ch_provenance = ch_raw_provenance
        .map { _meta, prov -> prov }
        .collect()

    if (curatedPrior) {
        log.info "Reusing curated report: ${curatedPrior}"
        discard(ch_report_table)
        discard(ch_report_wide)
        discard(ch_rank_curated)
        discard(ch_handoff)
        discard(ch_provenance)
        discard(ch_id_pairs)
        discard(ch_id_labels)
        discard(ch_busco_summary)
        discard(ch_codon_report)
        if (!runPatterns || rankingPrior) {
            discard(ch_codon_dir)
        }
        discard(ch_candidate_report)
        if (!runPatterns || rankingPrior) {
            discard(ch_species_tree)
        }
        discard(ch_gene_trees)
        discard(ch_resolved_trees)
        discard(ch_sequence_ids)
        discard(ch_goi)
        if (reportPrior) {
            discard(ch_ips)
            discard(ch_signalp)
            discard(ch_tm)
        }
    } else {
        CURATE_RESULTS(
            ch_report_table,
            ch_report_wide,
            ch_rank_curated,
            ch_handoff,
            ch_provenance,
            ch_id_pairs,
            ch_id_labels,
            ch_busco_summary,
            ch_codon_report,
            ch_codon_dir,
            ch_of_alignments,
            ch_candidate_report,
            ch_species_tree,
            ch_gene_trees,
            ch_resolved_trees,
            ch_sequence_ids,
            ch_goi,
            ch_ips,
            ch_signalp,
            ch_tm
        )
    }
}

workflow.onComplete {
    log.info """
    Pipeline complete.
      Success : ${workflow.success}
      Outdir  : ${params.outdir}
      BUSCO   : ${params.outdir}/04_busco/
      Tables  : ${params.outdir}/13_tables/
      Curated : ${params.outdir}/15_curated/index.html
      Genomes : ${params.outdir}/15_curated/genomes.html
      Codons  : ${params.outdir}/15_curated/codon_alignments.html
      Proteins: ${params.outdir}/15_curated/protein_alignments.html
      Structures: ${params.outdir}/15_curated/structures.html
      Sources : ${genomeDir()}/*.provenance.tsv
      CDS check: ${params.candidate_cds ? params.outdir + '/06_selected_orthogroups/candidate_cds_check.tsv' : 'not requested'}
    """.stripIndent()
}
