process CURATE_RESULTS {
    label 'process_low'
    publishDir "${params.outdir}/15_curated", mode: 'copy'

    input:
    path families
    path wide
    path ranking
    path handoff
    path provenance_files
    path matrix_pairs
    path matrix_labels
    path busco_summary
    path codon_report
    path codon_dir
    path protein_alignments
    path candidate_check
    path species_tree
    path gene_trees
    path resolved_gene_trees
    path sequence_ids
    path genes_of_interest
    path interproscan
    path signalp
    path deeptmhmm

    output:
    path "index.html", emit: html
    path "genomes.html", emit: genomes
    path "protein_alignments.html", emit: proteins
    path "codon_alignments.html", emit: codons
    path "structures.html", emit: structures
    path "tables", emit: tables
    path "README.txt", emit: readme
    path "versions.yml", emit: versions

    script:
    def runtimeSeconds = java.time.Duration.between(workflow.start.toInstant(), java.time.Instant.now()).toSeconds()
    def geneArgs = []
    if (gene_trees.exists() && gene_trees.isDirectory()) {
        geneArgs << "--gene-trees ${gene_trees}"
    }
    if (resolved_gene_trees.exists() && resolved_gene_trees.isDirectory()) {
        geneArgs << "--resolved-gene-trees ${resolved_gene_trees}"
    }
    if (sequence_ids.exists() && sequence_ids.size() > 0) {
        geneArgs << "--sequence-ids ${sequence_ids}"
    }
    def geneArg = geneArgs.join(' ')
    def geneNote = geneArg
        ? "Curated report gene-tree arguments: ${geneArg}"
        : "Curated report has no OrthoFinder gene-tree directory"
    """
    set -euo pipefail

    RANK_ARG=""
    AF_ARG=""
    if [ -s "${ranking}" ] && grep -q Orthogroup "${ranking}" 2>/dev/null; then
        RANK_ARG="--ranking ${ranking}"
    fi
    if [ -d "${handoff}" ] && [ -f "${handoff}/og_priority.tsv" ]; then
        AF_ARG="--alphafold-dir ${handoff}"
    fi

    CHECK_ARG=""
    if [ -s "${candidate_check}" ] && grep -q query_gene "${candidate_check}" 2>/dev/null; then
        CHECK_ARG="--candidate-check ${candidate_check}"
    fi

    TREE_ARG=""
    if [ -s "${species_tree}" ]; then
        TREE_ARG="--species-tree ${species_tree}"
        echo "Curated report will draw the species tree from ${species_tree}" >&2
    else
        echo "Curated report has no species tree file" >&2
    fi

    echo "${geneNote}" >&2

    # The species tree is labeled Genus species (id), with a scale bar in substitutions per site.
    curate_results.py \\
        --families ${families} \\
        --wide-identity ${wide} \\
        \$RANK_ARG \\
        \$AF_ARG \\
        \$CHECK_ARG \\
        --provenance ${provenance_files} \\
        --identity-matrix-pairs ${matrix_pairs} \\
        --identity-matrix-labels ${matrix_labels} \\
        \$TREE_ARG \\
        ${geneArg} \\
        --genes-of-interest ${genes_of_interest} \\
        --signalp ${signalp} \\
        --deeptmhmm ${deeptmhmm} \\
        --runtime-seconds ${runtimeSeconds} \\
        --outdir .

    IPS_ARG=""
    SP_ARG=""
    TM_ARG=""
    if [ -s "${interproscan}" ]; then
        IPS_ARG="--interproscan ${interproscan}"
    fi
    if [ -s "${signalp}" ]; then
        SP_ARG="--signalp ${signalp}"
    fi
    if [ -s "${deeptmhmm}" ]; then
        TM_ARG="--deeptmhmm ${deeptmhmm}"
    fi

    # Highlight the candidate gene id on the protein and codon alignments.
    # Feature switches show per-track counts (N/total), attach immediately before large blocks finish parsing, and filter alignments.
    write_summary_pages.py \\
        --provenance ${provenance_files} \\
        --busco ${busco_summary} \\
        --codon-report ${codon_report} \\
        --codon-dir ${codon_dir} \\
        --families ${families} \\
        --protein-alignments ${protein_alignments} \\
        \$IPS_ARG \\
        \$SP_ARG \\
        \$TM_ARG \\
        --outdir .
    # Family table cells are the closest protein to the reference, not the species average.

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
