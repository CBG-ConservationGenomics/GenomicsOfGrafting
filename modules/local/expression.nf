process PREPARE_EXPRESSION_TARGETS {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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
    # The GFF3 names the gene of each NCBI protein, the same gene featureCounts counts.
    # Also includes orthogroup members from selected_orthogroups.tsv for species without a seed gene in that family.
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
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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
    conda "${workflow.projectDir}/../conf/deseq2.yml"
    publishDir "${params.outdir}/14_expression", mode: 'copy'

    input:
    path counts
    path samples
    path targets

    output:
    path "de_results.tsv", emit: results
    path "de_results_all.tsv", emit: all
    path "deseq_plan.tsv"
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_de.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_de.py")
    }
    def rs = file("${workflow.projectDir}/bin/expression_deseq2.R")
    if (!rs.exists()) {
        rs = file("${workflow.projectDir}/../bin/expression_deseq2.R")
    }
    """
    set -euo pipefail
    # DESeq2 (~ condition per study and species, Wald test on every gene); Python plans contrasts and maps loci.
    python3 ${py} plan \\
        --counts ${counts} \\
        --samples ${samples} \\
        --out deseq_plan.tsv
    Rscript ${rs} \\
        --counts ${counts} \\
        --plan deseq_plan.tsv \\
        --threads ${task.cpus} \\
        --min-count ${params.deseq_min_count} \\
        --out deseq_raw.tsv
    python3 ${py} collect \\
        --raw deseq_raw.tsv \\
        --targets ${targets} \\
        --out de_results.tsv \\
        --out-all de_results_all.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        DESeq2: \$(Rscript -e 'cat(as.character(packageVersion("DESeq2")))')
    END_VERSIONS
    """
}

process EXPRESSION_NETWORK {
    label 'process_medium'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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

process MEME_PROMOTERS {
    label 'process_high'
    conda "${workflow.projectDir}/../conf/meme.yml"
    publishDir "${params.outdir}/14_expression/promoter_meme", mode: 'copy', pattern: "{promoter_meme_*.tsv,sets.tsv,meme_out/**,tomtom/**}"
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "promoter_motifs.html"

    input:
    path targets, stageAs: 'in/targets.tsv'
    path genomes, stageAs: 'genome/*'
    path gffs, stageAs: 'gff/*'
    path modules, stageAs: 'in/wgcna_modules.tsv'
    path plan, stageAs: 'in/plan.tsv'
    path known, stageAs: 'in/promoter_motifs.tsv'
    path motif_db, stageAs: 'db/*'

    output:
    path "promoter_meme_*.tsv", emit: tables
    path "promoter_motifs.html", emit: html
    path "sets.tsv", optional: true
    path "meme_out/**", optional: true
    path "tomtom/**", optional: true
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_meme.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_meme.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # MEME on candidate and WGCNA-module promoter sets, drawn as sequence logos; Tomtom names motifs when a database is given.
    # Page: HOMER-style known-element table per set (Fisher vs background promoters) and named database logos per motif.
    python3 ${py} prepare \\
        --targets in/targets.tsv \\
        --genome genome/* \\
        --gff gff/* \\
        --modules in/wgcna_modules.tsv \\
        --plan in/plan.tsv \\
        --upstream ${params.expression_upstream} \\
        --max-seqs ${params.meme_max_seqs} \\
        --min-seqs ${params.meme_min_seqs} \\
        --max-sets ${params.meme_max_sets} \\
        --out-dir .

    for bg in sets/background_*.fa; do
        if [[ -s "\$bg" ]]; then
            fasta-get-markov -m 2 -dna "\$bg" "\${bg%.fa}.markov" >/dev/null 2>&1 || rm -f "\${bg%.fa}.markov"
        fi
    done
    db=""
    dbs=()
    for f in db/*; do
        if [[ -s "\$f" ]] && grep -q '^MOTIF' "\$f"; then dbs+=("\$f"); fi
    done
    if (( \${#dbs[@]} == 1 )); then
        db="\${dbs[0]}"
    elif (( \${#dbs[@]} > 1 )); then
        meme2meme "\${dbs[@]}" > motif_db.meme && db=motif_db.meme
    fi

    run_one() {
        set_id="\$1"; fasta="\$2"; bg="\$3"
        bfile=""
        [[ -s "\${bg%.fa}.markov" ]] && bfile="-bfile \${bg%.fa}.markov"
        meme "\$fasta" -dna -revcomp -mod zoops -nmotifs ${params.meme_nmotifs} \\
            -minw ${params.meme_minw} -maxw ${params.meme_maxw} \$bfile \\
            -oc "meme_out/\$set_id" -nostatus > "meme_out/\$set_id.log" 2>&1 \\
            || echo "[meme] \$set_id failed; see meme_out/\$set_id.log" >&2
        if [[ -n "\$db" && -s "meme_out/\$set_id/meme.txt" ]]; then
            tomtom -no-ssc -oc "tomtom/\$set_id" -min-overlap 5 -dist pearson -evalue -thresh 10 \\
                "meme_out/\$set_id/meme.txt" "\$db" > /dev/null 2>&1 || true
        fi
    }
    export -f run_one
    export db
    mkdir -p meme_out tomtom
    if [[ -s sets.tsv ]]; then
        tail -n +2 sets.tsv | awk -F'\\t' '{print \$1"\\t"\$9"\\t"\$10}' \\
            | xargs -P ${task.cpus} -L 1 bash -c 'run_one "\$0" "\$1" "\$2"'
    fi

    python3 ${py} render \\
        --dir . \\
        --known in/promoter_motifs.tsv \\
        --motif-db "\$db" \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meme: \$(meme -version 2>&1 | head -n1)
    END_VERSIONS
    """
}

process PROMOTER_REGULATION {
    label 'process_high'
    conda "${workflow.projectDir}/../conf/meme.yml"
    publishDir "${params.outdir}/14_expression/regulation", mode: 'copy', pattern: "{regulation_*.tsv,reg_sets.tsv,families.tsv,sea/**,streme/**}"
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "regulation.html"

    input:
    path de_all, stageAs: 'in/de_results_all.tsv'
    path modules, stageAs: 'in/wgcna_modules.tsv'
    path traits, stageAs: 'in/wgcna_traits.tsv'
    path counts, stageAs: 'in/counts.tsv'
    path samples, stageAs: 'in/samples.tsv'
    path targets, stageAs: 'in/targets.tsv'
    path genomes, stageAs: 'genome/*'
    path gffs, stageAs: 'gff/*'
    path orthogroups, stageAs: 'orthogroups/*'
    path motif_db, stageAs: 'db/*'

    output:
    path "regulation.html", emit: html
    path "regulation_*.tsv", emit: tables
    path "reg_sets.tsv", optional: true
    path "families.tsv", optional: true
    path "sea/**", optional: true
    path "streme/**", optional: true
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_regulation.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_regulation.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # SEA + STREME on candidate-containing and trait-correlated WGCNA modules plus DE sets, TF-family support,
    # cross-species FIMO motif conservation per candidate orthogroup, and cis/trans split from EAGLE-RC.
    python3 ${py} prepare \\
        --de-all in/de_results_all.tsv \\
        --modules in/wgcna_modules.tsv \\
        --traits in/wgcna_traits.tsv \\
        --counts in/counts.tsv \\
        --samples in/samples.tsv \\
        --targets in/targets.tsv \\
        --genome genome/* \\
        --gff gff/* \\
        --orthogroups orthogroups/* \\
        --contrasts '${params.regulation_contrasts}' \\
        --trait-classes '${params.regulation_traits}' \\
        --module-scope '${params.regulation_module_scope}' \\
        --max-modules ${params.regulation_max_modules} \\
        --upstream ${params.expression_upstream} \\
        --max-pairs ${params.regulation_max_pairs} \\
        --out-dir .

    dbs=()
    for f in db/*; do
        if [[ -s "\$f" ]] && grep -q '^MOTIF' "\$f"; then dbs+=("\$f"); fi
    done
    meme2meme known_elements.meme \${dbs[@]+"\${dbs[@]}"} > motifs.meme

    run_set() {
        set_id="\$1"; fasta="\$2"; control="\$3"
        sea --p "\$fasta" --n "\$control" --m motifs.meme --text > "sea/\$set_id.tsv" 2> "sea/\$set_id.log" || true
        streme --p "\$fasta" --n "\$control" --dna --nmotifs 5 --minw 6 --maxw 15 \\
            --oc "streme/\$set_id" > /dev/null 2>&1 || true
        if [[ -s "streme/\$set_id/streme.txt" ]]; then
            tomtom -no-ssc -oc "tomtom_streme/\$set_id" -min-overlap 5 -dist pearson -evalue -thresh 10 \\
                "streme/\$set_id/streme.txt" motifs.meme > /dev/null 2>&1 || true
        fi
    }
    export -f run_set
    mkdir -p sea streme tomtom_streme
    if [[ -s reg_sets.tsv ]]; then
        tail -n +2 reg_sets.tsv | awk -F'\\t' '{print \$1"\\t"\$11"\\t"\$12}' \\
            | xargs -P ${task.cpus} -L 1 bash -c 'run_set "\$0" "\$1" "\$2"'
    fi
    if [[ -s cistrans_promoters.fa ]]; then
        fimo --thresh 1e-4 --text --skip-matched-sequence motifs.meme cistrans_promoters.fa > fimo.tsv 2> fimo.log || true
    fi
    if [[ -s candidate_promoters.fa ]]; then
        fimo --thresh 1e-4 --text --skip-matched-sequence motifs.meme candidate_promoters.fa > fimo_candidates.tsv 2> fimo_candidates.log || true
    fi

    python3 ${py} render \\
        --dir . \\
        --de-all in/de_results_all.tsv \\
        --modules in/wgcna_modules.tsv \\
        --traits in/wgcna_traits.tsv \\
        --motifs motifs.meme \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meme: \$(meme -version 2>&1 | head -n1)
    END_VERSIONS
    """
}

process RESOLVE_EXPRESSION_RUNS {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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
    // Curl only needs a light slot; process_medium's 8 CPUs / 32 GB capped how many could run.
    label 'process_low'
    maxForks 8
    publishDir { (params.expression_reads_dir ?: "${params.outdir}/14_expression/reads").toString().replaceFirst(/^~/, System.getProperty('user.home')) }, mode: 'copy', pattern: "*/*"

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
    def readsRoot = (params.expression_reads_dir ?: "${params.outdir}/14_expression/reads").toString().replaceFirst(/^~/, System.getProperty('user.home'))
    def saved = file("${readsRoot}/${study_id}/${run_accession}").toAbsolutePath().toString()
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
        # Try NCBI's US AWS S3 mirror first (much faster than ENA from US clusters)
        # when fasterq-dump is installed, then prefetch, then fall back to ENA.
        got_fastq=0
        if command -v fasterq-dump >/dev/null 2>&1; then
            mkdir -p sra sra_tmp
            sra_file="sra/${run_accession}.sra"
            sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/${run_accession}/${run_accession}"
            got_sra=0
            echo "[download] trying NCBI AWS S3: \$sra_url" >&2
            if curl -4 -fL --retry 3 --retry-delay 5 --connect-timeout 20 \\
                --speed-limit 1000 --speed-time 120 -C - -o "\$sra_file" "\$sra_url"; then
                if [[ -s "\$sra_file" ]]; then
                    got_sra=1
                fi
            else
                rm -f "\$sra_file"
            fi
            if [[ "\$got_sra" -eq 0 ]] && command -v prefetch >/dev/null 2>&1; then
                echo "[download] S3 unavailable; trying prefetch ${run_accession}" >&2
                if prefetch --max-size 100G --output-file "\$sra_file" '${run_accession}' 2>&1; then
                    if [[ -s "\$sra_file" ]]; then
                        got_sra=1
                    fi
                else
                    rm -f "\$sra_file"
                fi
            fi
            if [[ "\$got_sra" -eq 1 ]]; then
                echo "[download] unpacking \$sra_file with fasterq-dump (${task.cpus} threads)" >&2
                if fasterq-dump --split-3 --threads ${task.cpus} --temp sra_tmp --outdir "\$dest" "\$sra_file"; then
                    fqs=( "\$dest"/*.fastq )
                    if [[ \${#fqs[@]} -gt 0 ]]; then
                        if command -v pigz >/dev/null 2>&1; then
                            pigz -p ${task.cpus} "\${fqs[@]}"
                        else
                            gzip "\${fqs[@]}"
                        fi
                        printf '%s\\n' "\$sra_url" > "\$dest/download.txt"
                        got_fastq=1
                        echo "[download] ${run_accession}: done via NCBI SRA" >&2
                    fi
                fi
            fi
            rm -rf sra sra_tmp
        fi
        if [[ "\$got_fastq" -eq 0 ]]; then
            rm -f "\$dest"/*.fastq "\$dest"/*.fastq.gz
            echo "[download] falling back to ENA for ${run_accession}" >&2
            python3 ${py} \\
                --download-field '${fastq_ftp}' \\
                --dest "\$dest"
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_SAMPLE_MANIFEST {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "{multiqc_report.html,expression_qc.html,fastqc,fastqc/**,multiqc_data,multiqc_data/**}"

    input:
    path fastqc_dirs
    path alignment_logs, stageAs: 'alignment/*'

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
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    shopt -s nullglob
    mkdir -p fastqc
    for item in ${fastqc_dirs}; do
        if [[ -d "\$item" ]]; then
            cp -a "\$item" "fastqc/\$(basename "\$item")"
        fi
    done
    logs=( alignment/*.Log.final.out alignment/*.summary )
    if [[ \${#logs[@]} -gt 0 ]]; then
        multiqc fastqc alignment --force -o . -n multiqc_report.html --data-dir
    else
        multiqc fastqc --force -o . -n multiqc_report.html --data-dir
    fi
    # MultiQC 1.35 writes the tables only with --data-dir, and a report name
    # can put them in multiqc_report_data rather than multiqc_data.
    if [[ -d multiqc_report_data && ! -d multiqc_data ]]; then
        mv multiqc_report_data multiqc_data
    fi
    # The curated page gets its own copy of the report; 14_expression is published only after success.
    python3 ${py} \\
        --iframe multiqc_report.html \\
        --out expression_qc.html \\
        --report-dir ${reportDir}
    multiqc --version > versions.yml
    """
}

process PLAN_QUANT_RUNS {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

    input:
    path manifest
    path species_yaml
    path plan
    val available

    output:
    path "quant_plan.tsv", emit: plan
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_align.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_align.py")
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

process STAR_INDEX {
    tag "${species_id}"
    label 'process_high'
    conda "${workflow.projectDir}/../conf/expression.yml"

    input:
    tuple val(species_id), path(genome, stageAs: 'genome/*'), path(gff, stageAs: 'gff/*')

    output:
    tuple val(species_id), path("star_${species_id}"), path("${species_id}.saf"), emit: index
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_align.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_align.py")
    }
    def ramBytes = task.memory ? task.memory.toBytes() : 32000000000L
    """
    set -euo pipefail
    # featureCounts counts exons by the gene protein QC named, so counts and candidates share one locus id.
    python3 ${py} saf --gff ${gff} --out ${species_id}.saf
    sizes=\$(python3 ${py} star-params --genome ${genome})
    mkdir -p star_${species_id}
    STAR --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star_${species_id} \\
        --genomeFastaFiles ${genome} \\
        --sjdbGTFfile ${gff} \\
        --sjdbGTFtagExonParentTranscript Parent \\
        --sjdbOverhang 100 \\
        --limitGenomeGenerateRAM ${ramBytes} \\
        --outFileNamePrefix star_${species_id}/ \\
        \$sizes
    echo "STAR: \$(STAR --version)" > versions.yml
    """
}

process STAR_ALIGN {
    tag "${run_accession} ${species_id}"
    label 'process_high'
    maxForks 4
    conda "${workflow.projectDir}/../conf/expression.yml"
    publishDir "${params.outdir}/14_expression/star", mode: 'copy', pattern: "*.Log.final.out"

    input:
    tuple val(species_id), path(index), val(study_id), val(run_accession), path(readdir)

    output:
    tuple val(study_id), val(run_accession), val(species_id), path("${run_accession}__${species_id}.bam"), env(READ_MODE), emit: bam
    path "${run_accession}__${species_id}.Log.final.out", emit: log

    script:
    def py = file("${workflow.projectDir}/bin/expression_fastq.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_fastq.py")
    }
    """
    set -euo pipefail
    # A mate that is not a readable FASTQ is left out, and the run is aligned single-end.
    mapfile -t picked < <(python3 ${py} --pick ${readdir})
    READ_MODE="\${picked[0]:-}"
    if [[ -z "\$READ_MODE" || -z "\${picked[1]:-}" ]]; then
        echo "No readable FASTQ files in ${readdir}" >&2
        exit 1
    fi
    reads=("\${picked[1]}")
    if [[ "\$READ_MODE" == paired ]]; then
        reads+=("\${picked[2]}")
    fi
    STAR --runThreadN ${task.cpus} \\
        --genomeDir ${index} \\
        --readFilesIn "\${reads[@]}" \\
        --readFilesCommand gzip -cdf \\
        --outSAMtype BAM Unsorted \\
        --outSAMattributes NH HI AS nM NM MD \\
        --outFilterMultimapNmax 20 \\
        --outSAMunmapped None \\
        --outFileNamePrefix ${run_accession}__${species_id}.
    mv ${run_accession}__${species_id}.Aligned.out.bam ${run_accession}__${species_id}.bam
    """
}

process BUILD_EAGLE_RC {
    label 'process_low'
    conda "${workflow.projectDir}/../conf/eagle.yml"
    storeDir "${params.outdir}/14_expression/tools"

    input:
    val ready

    output:
    path "eagle-rc", emit: binary

    script:
    """
    set -euo pipefail
    # EAGLE-RC is not on bioconda; it is built once against the htslib in conf/eagle.yml.
    curl -fsSL https://github.com/tony-kuo/eagle/archive/${params.eagle_commit}.tar.gz | tar xz
    cd eagle-${params.eagle_commit}
    cc=\${CC:-gcc}
    \$cc -O2 -pthread -I\$CONDA_PREFIX/include -c vector.c util.c calc.c heap.c
    \$cc -O2 -pthread -I\$CONDA_PREFIX/include eagle-rc.c -o ../eagle-rc vector.o util.o calc.o heap.o \\
        -L\$CONDA_PREFIX/lib -Wl,-rpath,\$CONDA_PREFIX/lib -lhts -lm -lz -lpthread
    """
}

process ASSIGN_PARTNER_READS {
    tag "${run_accession}"
    label 'process_high'
    maxForks 4
    conda "${workflow.projectDir}/../conf/eagle.yml"
    publishDir "${params.outdir}/14_expression/partners", mode: 'copy', pattern: "*.partners.tsv"

    input:
    tuple val(study_id), val(run_accession), val(read_mode), val(species1), path(bam1), path(genome1, stageAs: 'ref1/*'), val(species2), path(bam2), path(genome2, stageAs: 'ref2/*')
    path eagle_rc

    output:
    tuple val(study_id), val(run_accession), val(species1), path("${run_accession}__${species1}.assigned.bam"), val(read_mode), emit: first
    tuple val(study_id), val(run_accession), val(species2), path("${run_accession}__${species2}.assigned.bam"), val(read_mode), emit: second
    path "${run_accession}.partners.tsv", emit: partners

    script:
    def py = file("${workflow.projectDir}/bin/expression_align.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_align.py")
    }
    def paired = read_mode == 'paired' ? '--paired' : ''
    """
    set -euo pipefail
    # Each read is compared between its alignment to the two partner genomes.
    # REF is ${species1}, ALT is ${species2}, and UNK is counted for neither.
    ./${eagle_rc} --ngi ${paired} --isc --splice \\
        --ref1=${genome1} --bam1=${bam1} \\
        --ref2=${genome2} --bam2=${bam2} \\
        -o ${run_accession} > ${run_accession}.eagle.list
    mv ${run_accession}1.ref.bam ${run_accession}__${species1}.assigned.bam
    mv ${run_accession}2.ref.bam ${run_accession}__${species2}.assigned.bam
    rm -f ${run_accession}1.*.bam ${run_accession}2.*.bam
    python3 ${py} partners \\
        --list ${run_accession}.eagle.list \\
        --run ${run_accession} \\
        --ref1 ${species1} \\
        --ref2 ${species2} \\
        --out ${run_accession}.partners.tsv
    rm -f ${run_accession}.eagle.list
    """
}

process FEATURECOUNTS {
    tag "${run_accession} ${species_id}"
    label 'process_medium'
    conda "${workflow.projectDir}/../conf/expression.yml"
    publishDir "${params.outdir}/14_expression/featurecounts", mode: 'copy', pattern: "*.counts.txt*"

    input:
    tuple val(study_id), val(run_accession), val(species_id), path(bam), val(read_mode), path(saf)

    output:
    path "${run_accession}__${species_id}.counts.txt", emit: counts
    path "${run_accession}__${species_id}.counts.txt.summary", emit: summary

    script:
    def pairs = read_mode == 'paired' ? '-p --countReadPairs' : ''
    """
    set -euo pipefail
    # Unique alignments only, unstranded, one count per read pair.
    featureCounts -T ${task.cpus} -F SAF -a ${saf} ${pairs} -s 0 \\
        -o ${run_accession}__${species_id}.counts.txt ${bam}
    """
}

process COLLECT_GENE_COUNTS {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

    input:
    path counts, stageAs: 'counts/*'
    path summaries, stageAs: 'counts/*'
    path star_logs, stageAs: 'star/*'
    path partners, stageAs: 'partners/*'
    path manifest
    path quant_plan

    output:
    path "gene_counts.tsv", emit: counts
    path "gene_samples.tsv", emit: samples
    path "quant_qc.tsv", emit: qc
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_quant.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_quant.py")
    }
    """
    set -euo pipefail
    shopt -s nullglob
    partner_files=( partners/*.partners.tsv )
    python3 ${py} \\
        --featurecounts counts/*.counts.txt \\
        --star-logs star/*.Log.final.out \\
        --partners \${partner_files[@]+"\${partner_files[@]}"} \\
        --manifest ${manifest} \\
        --plan ${quant_plan} \\
        --species-id '${params.quant_species}' \\
        --counts gene_counts.tsv \\
        --samples gene_samples.tsv \\
        --qc quant_qc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_DE_HEATMAP {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "de_heatmap.html"

    input:
    path de, stageAs: 'in/de_results.tsv'
    path targets, stageAs: 'in/targets.tsv'

    output:
    path "de_heatmap.html", emit: html
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_de_heatmap.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_de_heatmap.py")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # DESeq2 log2 fold change per characterized gene and contrast, with padj under each value.
    python3 ${py} \\
        --de in/de_results.tsv \\
        --targets in/targets.tsv \\
        --out de_heatmap.html \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

process WRITE_EXPRESSION_HEATMAP {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "expression.html"

    input:
    path counts
    path samples
    path targets
    path plan
    path manifest, stageAs: 'in/manifest.tsv'
    path catalog, stageAs: 'in/catalog.tsv'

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
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # Uses the colorblind-safe viridis palette with luminance-checked text contrast and a scale bar.
    # Column headers link each SRA run to NCBI with a short sample description; studies link their BioProject/GEO pages.
    python3 ${py} \\
        --counts ${counts} \\
        --samples ${samples} \\
        --targets ${targets} \\
        --plan ${plan} \\
        --manifest in/manifest.tsv \\
        --catalog in/catalog.tsv \\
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
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "{timecourse.html,timecourse_profiles.tsv,timecourse_comparisons.tsv}"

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
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # Plot ± SE replicate error bars, own-locus gene labels, and Side column in Shared hours.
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
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "network.html"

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
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # Interactive Cytoscape.js view (CoSE/concentric/circle/grid/breadthfirst) with PNG/GraphML export and SVG fallback (fix shadowed cy in drawGraph).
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
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "{wgcna_groups.tsv,wgcna_modules.tsv,wgcna_eigengenes.tsv,wgcna_power.tsv,wgcna_traits.tsv,wgcna_edges.tsv,wgcna_enrichment.tsv,wgcna_module_summary.tsv,wgcna.html}"

    input:
    path counts
    path samples
    path targets
    path plan
    path gffs

    output:
    path "wgcna_groups.tsv", emit: groups
    path "wgcna_modules.tsv", emit: modules
    path "wgcna_eigengenes.tsv", emit: eigengenes
    path "wgcna_power.tsv", emit: power
    path "wgcna_traits.tsv", emit: traits
    path "wgcna_edges.tsv", emit: edges
    path "wgcna_enrichment.tsv", emit: enrichment
    path "wgcna_module_summary.tsv", emit: summary
    path "wgcna.html", emit: html
    path "prepared/groups", emit: matrices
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
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # Interactive Cytoscape.js module view with PNG/GraphML export, GFF3 annotations, GO enrichment, and eigengene plots.
    # R also saves each block's gene dendrogram with Dynamic Tree Cut and merged colors for the dendrogram figure.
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
        --samples ${samples} \\
        --gff ${gffs} \\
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

process WGCNA_COMPARE {
    label 'process_high'
    conda "${workflow.projectDir}/../conf/wgcna.yml"
    publishDir "${params.outdir}/14_expression/wgcna_compare", mode: 'copy', pattern: "wgcna_compare_*.tsv"
    publishDir "${params.outdir}/14_expression", mode: 'copy', pattern: "wgcna_compare.html"

    input:
    path modules, stageAs: 'in/wgcna_modules.tsv'
    path groups, stageAs: 'in/wgcna_groups.tsv'
    path power, stageAs: 'in/wgcna_power.tsv'
    path traits, stageAs: 'in/wgcna_traits.tsv'
    path matrices, stageAs: 'groups'
    path samples, stageAs: 'in/samples.tsv'
    path targets, stageAs: 'in/targets.tsv'
    path plan, stageAs: 'in/plan.tsv'
    path families, stageAs: 'in/families.tsv'
    path orthogroups, stageAs: 'orthogroups/*'
    path gffs, stageAs: 'gff/*'

    output:
    path "wgcna_compare_*.tsv", emit: tables
    path "wgcna_compare.html", emit: html
    path "versions.yml", emit: versions

    script:
    def py = file("${workflow.projectDir}/bin/expression_wgcna_compare.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/expression_wgcna_compare.py")
    }
    def rscript = file("${workflow.projectDir}/bin/expression_wgcna_preservation.R")
    if (!rscript.exists()) {
        rscript = file("${workflow.projectDir}/../bin/expression_wgcna_preservation.R")
    }
    def outdirText = params.outdir.toString()
    def reportDir = outdirText.startsWith("/")
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    # Cross-species WGCNA: orthogroup mapping, module overlap, candidate table, aligned panels, modulePreservation.
    shopt -s nullglob
    python3 ${py} prepare \\
        --modules in/wgcna_modules.tsv \\
        --groups in/wgcna_groups.tsv \\
        --power in/wgcna_power.tsv \\
        --matrices groups \\
        --samples in/samples.tsv \\
        --targets in/targets.tsv \\
        --families in/families.tsv \\
        --orthogroups orthogroups/* \\
        --gff gff/* \\
        --focal '${params.wgcna_focal_genes}' \\
        --max-panels ${params.wgcna_compare_max_panels} \\
        --out-dir .
    Rscript ${rscript} \\
        --plan preservation/preservation_plan.tsv \\
        --out wgcna_compare_preservation.tsv \\
        --threads ${task.cpus} \\
        --permutations ${params.wgcna_preservation_permutations}
    python3 ${py} render \\
        --dir . \\
        --traits in/wgcna_traits.tsv \\
        --plan in/plan.tsv \\
        --report-dir ${reportDir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-wgcna: \$(Rscript -e 'suppressPackageStartupMessages(library(WGCNA)); cat(as.character(packageVersion("WGCNA")))')
    END_VERSIONS
    """
}

process SUMMARIZE_EXPRESSION {
    label 'process_low'
    publishDir "${params.outdir}/14_expression", mode: 'copy'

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
