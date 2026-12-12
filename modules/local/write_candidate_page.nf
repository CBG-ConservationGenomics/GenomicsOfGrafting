process WRITE_CANDIDATE_PAGE {
    label 'process_low'
    publishDir "${params.outdir}/15_curated", mode: 'copy', pattern: '{candidates.html,pair_site_differences.tsv}'

    input:
    path summary, stageAs: 'in_structure_summary.tsv'
    path substitutions, stageAs: 'in_substitutions.tsv'
    path alignments, stageAs: 'in_alignments.tsv'
    path families, stageAs: 'in_families.tsv'
    path divergence, stageAs: 'in_divergence.tsv'
    path ranking, stageAs: 'in_ranking.tsv'
    path graft_matrix, stageAs: 'in_graft_outcomes.tsv'
    path species_yaml, stageAs: 'in_species.yaml'
    path expression, stageAs: 'in_expression_summary.tsv'
    path sites, stageAs: 'in_pair_sites.tsv'

    output:
    path "candidates.html", emit: html
    path "pair_site_differences.tsv", emit: sites

    script:
    def py = file("${workflow.projectDir}/bin/write_candidate_page.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/write_candidate_page.py")
    }
    def outdirText = params.outdir.toString()
    def curated = outdirText.startsWith("/")
        ? "${outdirText}/15_curated"
        : "${workflow.launchDir}/${outdirText}/15_curated"
    """
    set -euo pipefail
    python3 ${py} \\
        --substitutions ${substitutions} \\
        --summary ${summary} \\
        --alignments ${alignments} \\
        --families ${families} \\
        --divergence ${divergence} \\
        --ranking ${ranking} \\
        --graft-matrix ${graft_matrix} \\
        --species-yaml ${species_yaml} \\
        --expression ${expression} \\
        --sites ${sites} \\
        --out-dir . \\
        --nav-dir '${curated}'
    """
}
