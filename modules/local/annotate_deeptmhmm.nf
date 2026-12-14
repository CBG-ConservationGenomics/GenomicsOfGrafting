process ANNOTATE_DEEPTMHMM {
    label 'process_medium'
    conda "${projectDir}/conf/deeptmhmm.yml"
    publishDir "${params.outdir}/10_annotation/deeptmhmm", mode: 'copy'
    errorStrategy { task.attempt <= 2 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    path fasta

    output:
    path "deeptmhmm.tsv", emit: tsv
    path "predicted_topologies.3line", emit: topologies
    path "versions.yml", emit: versions

    when:
    params.run_deeptmhmm

    script:
    """
    set -euo pipefail

    if [ ! -s "${fasta}" ]; then
        echo "ERROR: ${fasta} is empty, so DeepTMHMM was not started." >&2
        exit 1
    fi

    deeptmhmm_table.py clean --fasta ${fasta} --out deeptmhmm_input.fa --ids deeptmhmm_ids.tsv

    # The default runs DeepTMHMM on BioLib's servers, which needs internet from this node.
    # deeptmhmm_bin may instead name a local DeepTMHMM command that takes --fasta and --output-dir.
    if [ "${params.deeptmhmm_bin}" = "biolib" ]; then
        if ! biolib run DTU/DeepTMHMM --fasta deeptmhmm_input.fa > biolib.log 2>&1; then
            cat biolib.log >&2
            echo "ERROR: biolib run DTU/DeepTMHMM failed (log above). Check internet access from the compute node, or set --run_deeptmhmm false." >&2
            exit 1
        fi
        cat biolib.log >&2
        result_dir=biolib_results
    else
        ${params.deeptmhmm_bin} --fasta deeptmhmm_input.fa --output-dir deeptmhmm_out
        result_dir=deeptmhmm_out
    fi

    pred=\$(find "\$result_dir" -name 'predicted_topologies.3line' -type f | head -n1)
    if [ -z "\$pred" ]; then
        echo "ERROR: DeepTMHMM finished but wrote no predicted_topologies.3line. Files written:" >&2
        find "\$result_dir" -type f >&2 || true
        exit 1
    fi
    cp "\$pred" predicted_topologies.3line
    deeptmhmm_table.py table --three-line predicted_topologies.3line --ids deeptmhmm_ids.tsv --out deeptmhmm.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        deeptmhmm: ${params.deeptmhmm_bin == 'biolib' ? 'BioLib DTU/DeepTMHMM' : params.deeptmhmm_bin}
        pybiolib: \$(biolib --version 2>/dev/null | awk '{print \$NF}' || echo none)
    END_VERSIONS
    """
}
