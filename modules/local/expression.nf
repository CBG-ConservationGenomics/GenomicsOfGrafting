process PREPARE_EXPRESSION_TARGETS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path crosswalk
    path families
    path gffs

    output:
    path "expression_targets.tsv", emit: targets
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_targets.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_targets.py")
    }
    """
    set -euo pipefail
    # The GFF3 names the gene of each NCBI protein, the same gene the Salmon index uses.
    python3 ${py} \\
        --crosswalk ${crosswalk} \\
        --families ${families} \\
        --gff ${gffs} \\
        --out expression_targets.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process PLAN_EXPRESSION_STUDIES {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path targets
    path catalog
    path species_yaml

    output:
    path "study_plan.tsv", emit: plan
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_plan.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_plan.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --catalog ${catalog} \\
        --species-yaml ${species_yaml} \\
        --targets ${targets} \\
        --use '${params.expression_use}' \\
        --out study_plan.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process DIFFERENTIAL_EXPRESSION {
    label 'process_medium'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path counts
    path samples
    path targets

    output:
    path "de_results.tsv", emit: results
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_de.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_de.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --counts ${counts} \\
        --samples ${samples} \\
        --targets ${targets} \\
        --out de_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process EXPRESSION_NETWORK {
    label 'process_medium'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path counts
    path samples
    path targets

    output:
    path "network_edges.tsv", emit: edges
    path "network_modules.tsv", emit: modules
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_network.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_network.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --counts ${counts} \\
        --samples ${samples} \\
        --targets ${targets} \\
        --min-correlation ${params.expression_min_correlation} \\
        --min-samples ${params.expression_min_samples} \\
        --edges network_edges.tsv \\
        --modules network_modules.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process SCAN_PROMOTERS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path targets
    path genomes
    path gffs

    output:
    path "promoter_motifs.tsv", emit: motifs
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_promoters.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_promoters.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --targets ${targets} \\
        --genome ${genomes} \\
        --gff ${gffs} \\
        --upstream ${params.expression_upstream} \\
        --out promoter_motifs.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process RESOLVE_EXPRESSION_RUNS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path plan

    output:
    path "sra_runs.tsv", emit: runs
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_runs.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_runs.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --plan ${plan} \\
        --studies '${params.expression_studies}' \\
        --out sra_runs.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process DOWNLOAD_EXPRESSION_READS {
    tag "${study_id} ${run_accession}"
    label 'process_medium'
    maxForks 4
    publishDir "${params.outdir}/12_expression/reads", mode: 'copy', pattern: "*/*"

    input:
    tuple val(study_id), val(run_accession), val(fastq_ftp)

    output:
    tuple val(study_id), val(run_accession), path("${study_id}/${run_accession}"), emit: reads
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_runs.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_runs.py")
    }
    def saved = file("${params.outdir}/12_expression/reads/${study_id}/${run_accession}").toAbsolutePath().toString()
    """
    set -euo pipefail
    dest='${study_id}/${run_accession}'
    mkdir -p "\$dest"
    shopt -s nullglob
    found=0
    for read in '${saved}'/*.fastq.gz '${saved}'/*.fq.gz '${saved}'/*.fastq; do
        if [[ -f "\$read" ]]; then
            cp -a "\$read" "\$dest/"
            found=1
        fi
    done
    if [[ "\$found" -eq 1 ]]; then
        if [[ -f '${saved}/download.txt' ]]; then
            cp -a '${saved}/download.txt' "\$dest/download.txt"
        fi
        echo "[download] reusing FASTQs already saved for ${run_accession}" >&2
    else
        python3 ${py} \\
            --download-field '${fastq_ftp}' \\
            --dest "\$dest"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_SAMPLE_MANIFEST {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path runs
    path plan

    output:
    path "sample_manifest.generated.tsv", emit: manifest
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_manifest.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_manifest.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --runs ${runs} \\
        --plan ${plan} \\
        --out sample_manifest.generated.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process FASTQC_EXPRESSION {
    tag "${run_accession}"
    label 'process_medium'
    maxForks 4
    conda "${workflow.projectDir}/../conf/expression.yml"

    input:
    tuple val(study_id), val(run_accession), path(readdir)

    output:
    path "${run_accession}_fastqc", emit: reports
    path "versions.yml", emit: versions

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    files=( ${readdir}/*.fastq.gz ${readdir}/*.fq.gz ${readdir}/*.fastq ${readdir}/*.fq )
    if [[ \${#files[@]} -eq 0 ]]; then
        echo "No FASTQ files in ${readdir}" >&2
        exit 1
    fi
    mkdir -p ${run_accession}_fastqc
    # FastQC 0.13 accepts --outdir/--threads. The short -o flag was dropped.
    # One broken mate must not discard the report for the mate that reads.
    kept=0
    for read in "\${files[@]}"; do
        stem=\$(basename "\$read")
        stem=\${stem%.gz}
        stem=\${stem%.fastq}
        stem=\${stem%.fq}
        if fastqc --outdir ${run_accession}_fastqc --threads ${task.cpus} "\$read"; then
            kept=1
        else
            rm -f ${run_accession}_fastqc/\${stem}_fastqc.html ${run_accession}_fastqc/\${stem}_fastqc.zip
            echo "[fastqc] \$read is not a readable FASTQ; leaving it out of this report" >&2
        fi
    done
    if [[ "\$kept" -ne 1 ]]; then
        echo "No readable FASTQ files in ${readdir}" >&2
        exit 1
    fi
    fastqc --version > versions.yml
    """
}

process MULTIQC_EXPRESSION {
    label 'process_low'
    conda "${workflow.projectDir}/../conf/expression.yml"
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "{multiqc_report.html,expression_qc.html,fastqc,fastqc/**,multiqc_data,multiqc_data/**}"

    input:
    path fastqc_dirs
    path quant_dirs

    output:
    path "multiqc_report.html", emit: report
    path "expression_qc.html", emit: html
    path "fastqc", emit: fastqc
    path "multiqc_data", emit: data
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_qc_page.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_qc_page.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
    """
    set -euo pipefail
    shopt -s nullglob
    mkdir -p fastqc
    for item in ${fastqc_dirs}; do
        if [[ -d "\$item" ]]; then
            cp -a "\$item" "fastqc/\$(basename "\$item")"
        fi
    done
    salmon=()
    for item in ${quant_dirs}; do
        if [[ -d "\$item" && -f "\$item/quant.sf" ]]; then
            salmon+=("\$item")
        fi
    done
    if [[ \${#salmon[@]} -gt 0 ]]; then
        multiqc fastqc "\${salmon[@]}" --force -o . -n multiqc_report.html --data-dir
    else
        multiqc fastqc --force -o . -n multiqc_report.html --data-dir
    fi
    # MultiQC 1.35 writes the tables only with --data-dir, and a report name
    # can put them in multiqc_report_data rather than multiqc_data.
    if [[ -d multiqc_report_data && ! -d multiqc_data ]]; then
        mv multiqc_report_data multiqc_data
    fi
    # The curated page gets its own copy of the report; 12_expression is published only after success.
    python3 ${py} \\
        --iframe multiqc_report.html \\
        --out expression_qc.html \\
        --report-dir ${reportDir}
    multiqc --version > versions.yml
    """
}

process PLAN_SALMON_RUNS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path manifest
    path species_yaml
    path plan
    val available

    output:
    path "quant_plan.tsv", emit: plan
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_salmon.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_salmon.py")
    }
    """
    set -euo pipefail
    python3 ${py} plan \\
        --manifest ${manifest} \\
        --species-yaml ${species_yaml} \\
        --study-plan ${plan} \\
        --available '${available}' \\
        --default-species '${params.quant_species}' \\
        --out quant_plan.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process SALMON_INDEX {
    tag "${index_key}"
    label 'process_high'
    conda "${workflow.projectDir}/../conf/expression.yml"
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "salmon_index_*"

    input:
    tuple val(index_key), val(species_ids), path(transcripts, stageAs: 'tx/*'), val(genome_ids), path(genomes, stageAs: 'genome/*'), path(gffs, stageAs: 'gff/*')

    output:
    tuple val(index_key), path("salmon_index_${index_key}"), emit: index
    path "salmon_index_${index_key}.transcripts.tsv", emit: transcripts
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_salmon.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_salmon.py")
    }
    def txFiles = transcripts instanceof List ? transcripts : [transcripts]
    def genomeFiles = genomes instanceof List ? genomes : [genomes]
    def txArgs = [species_ids, txFiles].transpose().collect { sp, f -> "--transcripts '${sp}=${f}'" }.join(' ')
    def genomeArgs = genome_ids ? [genome_ids, genomeFiles].transpose().collect { sp, f -> "--genome '${sp}=${f}'" }.join(' ') : ''
    """
    set -euo pipefail
    # Transcripts of every species in the graft, with each genome appended as decoys.
    # Each species' GFF3 names the gene of each transcript.
    gff_args=()
    for gff in ${gffs}; do
        if [[ "\$gff" == *.gff3 ]]; then
            gff_args+=(--gff "\$gff")
        fi
    done
    python3 ${py} gentrome \\
        ${txArgs} \\
        ${genomeArgs} \\
        \${gff_args[@]+"\${gff_args[@]}"} \\
        --out-fasta gentrome.fa \\
        --out-decoys decoys.txt \\
        --out-map salmon_index_${index_key}.transcripts.tsv
    if [[ -s decoys.txt ]]; then
        salmon index -t gentrome.fa -d decoys.txt -i salmon_index_${index_key} -k 31 --threads ${task.cpus}
    else
        echo "[salmon] no chromosome FASTA for ${index_key}; building the index without decoys" >&2
        salmon index -t gentrome.fa -i salmon_index_${index_key} -k 31 --threads ${task.cpus}
    fi
    rm -f gentrome.fa
    salmon --version > versions.yml
    """
}

process SALMON_QUANT {
    tag "${run_accession}"
    label 'process_high'
    maxForks 4
    conda "${workflow.projectDir}/../conf/expression.yml"
    publishDir "${params.outdir}/12_expression/salmon", mode: 'copy', pattern: "*_quant"

    input:
    tuple val(index_key), path(index), val(study_id), val(run_accession), path(readdir)

    output:
    tuple val(study_id), val(run_accession), path("${run_accession}_quant"), emit: quant

    script:
    def py = file("${workflow.projectDir}/bin/expression_fastq.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_fastq.py")
    }
    """
    set -euo pipefail
    shopt -s nullglob
    ones=( ${readdir}/*_1.fastq.gz ${readdir}/*_1.fq.gz )
    twos=( ${readdir}/*_2.fastq.gz ${readdir}/*_2.fq.gz )
    good1=()
    good2=()
    keep() {
        if python3 ${py} --check-fastq "\$1"; then
            return 0
        fi
        echo "[salmon] \$1 is not a readable FASTQ; leaving it out of this quantification" >&2
        return 1
    }
    for read in "\${ones[@]}"; do
        if keep "\$read"; then good1+=("\$read"); fi
    done
    for read in "\${twos[@]}"; do
        if keep "\$read"; then good2+=("\$read"); fi
    done
    if [[ \${#good1[@]} -ge 1 && \${#good2[@]} -ge 1 ]]; then
        salmon quant -i ${index} -l A -1 "\${good1[@]}" -2 "\${good2[@]}" \\
            -o ${run_accession}_quant --threads ${task.cpus}
    elif [[ \${#good1[@]} -ge 1 ]]; then
        echo "[salmon] quantifying ${run_accession} single-end; the other mate is not a readable FASTQ" >&2
        salmon quant -i ${index} -l A -r "\${good1[@]}" \\
            -o ${run_accession}_quant --threads ${task.cpus}
    elif [[ \${#good2[@]} -ge 1 ]]; then
        echo "[salmon] quantifying ${run_accession} single-end; the other mate is not a readable FASTQ" >&2
        salmon quant -i ${index} -l A -r "\${good2[@]}" \\
            -o ${run_accession}_quant --threads ${task.cpus}
    else
        singles=( ${readdir}/*.fastq.gz ${readdir}/*.fq.gz ${readdir}/*.fastq )
        good=()
        for read in "\${singles[@]}"; do
            if keep "\$read"; then good+=("\$read"); fi
        done
        if [[ \${#good[@]} -ge 1 ]]; then
            salmon quant -i ${index} -l A -r "\${good[@]}" \\
                -o ${run_accession}_quant --threads ${task.cpus}
        else
            echo "No readable FASTQ files in ${readdir}" >&2
            exit 1
        fi
    fi
    """
}

process COLLECT_SALMON_COUNTS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path quants
    path manifest
    path quant_plan

    output:
    path "salmon_counts.tsv", emit: counts
    path "salmon_samples.tsv", emit: samples
    path "salmon_qc.tsv", emit: qc
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_quant.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_quant.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --quant ${quants} \\
        --manifest ${manifest} \\
        --plan ${quant_plan} \\
        --species-id '${params.quant_species}' \\
        --counts salmon_counts.tsv \\
        --samples salmon_samples.tsv \\
        --qc salmon_qc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_EXPRESSION_HEATMAP {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "expression.html"

    input:
    path counts
    path samples
    path targets
    path plan

    output:
    path "expression.html", emit: html
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_heatmap.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_heatmap.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
    """
    set -euo pipefail
    python3 ${py} \\
        --counts ${counts} \\
        --samples ${samples} \\
        --targets ${targets} \\
        --plan ${plan} \\
        --out expression.html \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_EXPRESSION_TIMECOURSE {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "{timecourse.html,timecourse_profiles.tsv,timecourse_comparisons.tsv}"

    input:
    path counts
    path samples
    path targets
    path plan

    output:
    path "timecourse.html", emit: html
    path "timecourse_profiles.tsv", emit: profiles
    path "timecourse_comparisons.tsv", emit: comparisons
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_timecourse.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_timecourse.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
    """
    set -euo pipefail
    python3 ${py} \\
        --counts ${counts} \\
        --samples ${samples} \\
        --targets ${targets} \\
        --plan ${plan} \\
        --max-gap 48 \\
        --min-shared 3 \\
        --out timecourse.html \\
        --profiles timecourse_profiles.tsv \\
        --comparisons timecourse_comparisons.tsv \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_EXPRESSION_NETWORK {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "network.html"

    input:
    path edges
    path modules
    path targets
    path plan

    output:
    path "network.html", emit: html
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_network_view.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_network_view.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
    """
    set -euo pipefail
    python3 ${py} \\
        --edges ${edges} \\
        --modules ${modules} \\
        --targets ${targets} \\
        --plan ${plan} \\
        --min-correlation ${params.expression_min_correlation} \\
        --min-samples ${params.expression_min_samples} \\
        --out network.html \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WGCNA_EXPRESSION {
    label 'process_high'
    conda "${workflow.projectDir}/../conf/wgcna.yml"
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "{wgcna_groups.tsv,wgcna_modules.tsv,wgcna_eigengenes.tsv,wgcna_power.tsv,wgcna_traits.tsv,wgcna_edges.tsv,wgcna.html}"

    input:
    path counts
    path samples
    path targets
    path plan

    output:
    path "wgcna_groups.tsv", emit: groups
    path "wgcna_modules.tsv", emit: modules
    path "wgcna_eigengenes.tsv", emit: eigengenes
    path "wgcna_power.tsv", emit: power
    path "wgcna_traits.tsv", emit: traits
    path "wgcna_edges.tsv", emit: edges
    path "wgcna.html", emit: html
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_wgcna.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_wgcna.py")
    }
    def rscript = file("${workflow.projectDir}/bin/expression_wgcna.R")
    if (!rscript.exists()) {
        rscript = file("${workflow.projectDir}/../bin/expression_wgcna.R")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
    """
    set -euo pipefail
    python3 ${py} prepare \\
        --counts ${counts} \\
        --samples ${samples} \\
        --min-samples ${params.wgcna_min_samples} \\
        --out-dir prepared
    shopt -s nullglob
    for dir in prepared/groups/*; do
        if [[ -d "\$dir" ]]; then
            Rscript ${rscript} --input "\$dir" --threads ${task.cpus}
        fi
    done
    python3 ${py} assemble \\
        --groups prepared/wgcna_groups.tsv \\
        --results prepared/groups \\
        --targets ${targets} \\
        --plan ${plan} \\
        --out-dir . \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-wgcna: \$(Rscript -e 'suppressPackageStartupMessages(library(WGCNA)); cat(as.character(packageVersion("WGCNA")))')
    END_VERSIONS
    """
}

process SUMMARIZE_EXPRESSION {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path targets
    path plan
    path de, stageAs: 'de_results.tsv'
    path modules, stageAs: 'network_modules.tsv'
    path promoters, stageAs: 'promoter_motifs.tsv'

    output:
    path "expression_summary.tsv", emit: summary
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_summary.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_summary.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --targets ${targets} \\
        --plan ${plan} \\
        --de ${de} \\
        --modules ${modules} \\
        --promoters ${promoters} \\
        --out expression_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
