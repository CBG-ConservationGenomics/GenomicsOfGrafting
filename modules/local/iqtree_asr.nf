process IQTREE_ASR {
    tag "${og_id}"
    label 'process_medium'
    publishDir "${params.outdir}/10_evolutionary_patterns/asr/${og_id}", mode: 'copy'

    input:
    tuple val(og_id), path(alignment)
    path shift_branches

    output:
    tuple val(og_id), path("${og_id}.asr_substitutions.tsv"), emit: substitutions
    path "${og_id}.treefile", emit: tree
    path "${og_id}.state", emit: state, optional: true
    path "versions.yml", emit: versions

    script:
    """
    set -euo pipefail

    prep_og_alignment.py \\
        --alignment ${alignment} \\
        --out-fasta ${og_id}.species.faa \\
        --out-species-map ${og_id}.species_map.tsv

    NSEQ=\$(grep -c '^>' ${og_id}.species.faa || true)
    if [ "\$NSEQ" -lt 3 ]; then
        echo -e "Orthogroup\\tparent_node\\tchild_node\\tchild_tips\\tsite\\tparent_aa\\tchild_aa\\tparent_prob\\tchild_prob\\ton_phenotype_shift_branch\\tsubstitution" \\
            > ${og_id}.asr_substitutions.tsv
        echo "(${og_id}) skipped ASR: need >=3 species" >&2
        touch ${og_id}.treefile
        printf '"%s":\\n' "${task.process}" > versions.yml
        printf '    iqtree: skipped\\n' >> versions.yml
        exit 0
    fi

    IQTREE_BIN=\$(command -v iqtree2 || command -v iqtree)
    # Ultrafast bootstrap refuses fewer than 4 sequences. Ancestral
    # reconstruction still runs for a family of 3.
    BB=""
    if [ "\$NSEQ" -ge 4 ]; then
        BB="-bb 1000"
    fi
    set +e
    \$IQTREE_BIN \\
        -s ${og_id}.species.faa \\
        -m MFP \\
        \$BB \\
        -asr \\
        -nt ${task.cpus} \\
        --prefix ${og_id} \\
        -redo
    IQTREE_RC=\$?
    set -e
    if [ "\$IQTREE_RC" -ne 0 ]; then
        echo "IQ-TREE exited \$IQTREE_RC for ${og_id} (\$NSEQ sequences). An empty ancestral table was written." >&2
    fi

    if [ ! -e ${og_id}.state ]; then
        touch ${og_id}.state
    fi
    STATE=${og_id}.state
    TREE=${og_id}.treefile
    if [ -s "\$STATE" ] && [ -s "\$TREE" ]; then
        parse_iqtree_asr.py \\
            --state "\$STATE" \\
            --tree "\$TREE" \\
            --alignment ${og_id}.species.faa \\
            --orthogroup ${og_id} \\
            --shift-branches ${shift_branches} \\
            --out-tsv ${og_id}.asr_substitutions.tsv \\
            --min-prob ${params.graft_asr_min_prob}
    else
        echo -e "Orthogroup\\tparent_node\\tchild_node\\tchild_tips\\tsite\\tparent_aa\\tchild_aa\\tparent_prob\\tchild_prob\\ton_phenotype_shift_branch\\tsubstitution" \\
            > ${og_id}.asr_substitutions.tsv
        if [ ! -s "${og_id}.treefile" ]; then
            echo "(${og_id});" > ${og_id}.treefile
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        iqtree: \$(\$IQTREE_BIN --version 2>&1 | head -n1)
    END_VERSIONS
    """
}
