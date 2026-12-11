process WRITE_CANDIDATE_PAGE {
    label 'process_low'
    publishDir "${params.outdir}/11_curated", mode: 'copy', pattern: '{candidates.html,pair_site_differences.tsv}'

    input:
    path summary
    path substitutions
    path alignments
    path families
    path divergence
    path ranking
    path graft_matrix
    path species_yaml
    path expression
    path sites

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
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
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
