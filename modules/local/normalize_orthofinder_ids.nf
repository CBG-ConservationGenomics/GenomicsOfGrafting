process NORMALIZE_ORTHOFINDER_IDS {
    label 'process_low'
    tag "short species ids"
    stageInMode 'symlink'

    input:
    path results

    output:
    path results, emit: results
    path "${results}/MultipleSequenceAlignments", emit: alignments
    path "${results}/Species_Tree/SpeciesTree_rooted.txt", emit: species_tree
    path "${results}/Gene_Trees", optional: true, emit: gene_trees
    path "${results}/Resolved_Gene_Trees", optional: true, emit: resolved_gene_trees
    path "${results}/WorkingDirectory/SequenceIDs.txt", optional: true, emit: sequence_ids

    script:
    // Edit the published Results directory. A symlink stage keeps the short
    // ids (Ath, not Ath_clean_Ath) in 03_orthofinder for every later step.
    // python3 reads the script, so the file does not need to be executable.
    def py = "${workflow.projectDir}/bin/normalize_orthofinder_ids.py"
    """
    set -euo pipefail
    target=\$(readlink -f '${results}' || echo '${results}')
    python3 '${py}' --results "\$target"
    """
}
