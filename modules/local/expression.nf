process PREPARE_EXPRESSION_TARGETS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path crosswalk
    path families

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
    python3 ${py} \\
        --crosswalk ${crosswalk} \\
        --families ${families} \\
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
    """
    set -euo pipefail
    python3 ${py} \\
        --download-field '${fastq_ftp}' \\
        --dest '${study_id}/${run_accession}'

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
    fastqc --outdir ${run_accession}_fastqc --threads ${task.cpus} "\${files[@]}"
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
        multiqc fastqc "\${salmon[@]}" --force -o . -n multiqc_report.html
    else
        multiqc fastqc --force -o . -n multiqc_report.html
    fi
    python3 ${py} \\
        --iframe multiqc_report.html \\
        --out expression_qc.html \\
        --report-dir ${reportDir}
    multiqc --version > versions.yml
    """
}

process SALMON_INDEX {
    label 'process_high'
    conda "${workflow.projectDir}/../conf/expression.yml"
    publishDir "${params.outdir}/12_expression", mode: 'copy', pattern: "salmon_index"

    input:
    path transcripts

    output:
    path "salmon_index", emit: index
    path "versions.yml", emit: versions

    script:
    """
    set -euo pipefail
    salmon index -t ${transcripts} -i salmon_index -k 31 --threads ${task.cpus}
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
    path index
    tuple val(study_id), val(run_accession), path(readdir)

    output:
    tuple val(study_id), val(run_accession), path("${run_accession}_quant"), emit: quant

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    ones=( ${readdir}/*_1.fastq.gz ${readdir}/*_1.fq.gz )
    twos=( ${readdir}/*_2.fastq.gz ${readdir}/*_2.fq.gz )
    singles=( ${readdir}/*.fastq.gz ${readdir}/*.fq.gz ${readdir}/*.fastq )
    if [[ \${#ones[@]} -ge 1 && \${#twos[@]} -ge 1 ]]; then
        salmon quant -i ${index} -l A -1 "\${ones[@]}" -2 "\${twos[@]}" \\
            -o ${run_accession}_quant --threads ${task.cpus}
    elif [[ \${#singles[@]} -ge 1 ]]; then
        salmon quant -i ${index} -l A -r "\${singles[@]}" \\
            -o ${run_accession}_quant --threads ${task.cpus}
    else
        echo "No FASTQ files in ${readdir}" >&2
        exit 1
    fi
    """
}

process COLLECT_SALMON_COUNTS {
    label 'process_low'
    publishDir "${params.outdir}/12_expression", mode: 'copy'

    input:
    path quants
    path manifest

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
