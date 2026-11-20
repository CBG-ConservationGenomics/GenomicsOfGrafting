process COMPARE_STRUCTURES {
    label 'process_medium'
    publishDir "${params.outdir}/09_structure_comparison", mode: 'copy', pattern: '{structure_comparison_summary.tsv,substitutions.tsv,superimposed,superimposed/*,versions.yml}'

    input:
    path pairs
    path manifest
    path models_dir
    path alignments_dir

    output:
    path "structure_comparison_summary.tsv", emit: summary
    path "substitutions.tsv", emit: substitutions
    path "superimposed", optional: true, emit: superimposed
    path "curated_structures", optional: true, emit: curated
    path "versions.yml", emit: versions

    script:
    // A workflow launched as workflows/compare_structures.nf has its project
    // directory in workflows/, so the repository bin/ is not on PATH.
    def py = file("${workflow.projectDir}/bin/compare_structures.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/compare_structures.py")
    }
    def usalign = params.usalign_bin ? "--usalign-bin ${params.usalign_bin}" : "--usalign-bin ''"
    // A relative --outdir must be anchored at the launch directory. Resolving
    // it from the task work directory writes the models somewhere else and
    // leaves 11_curated/structures empty.
    def outdirText = params.outdir.toString()
    def reportStructures = outdirText.startsWith("/")
        ? "${outdirText}/11_curated/structures"
        : "${workflow.launchDir}/${outdirText}/11_curated/structures"
    def reportSuperimposed = outdirText.startsWith("/")
        ? "${outdirText}/11_curated/superimposed"
        : "${workflow.launchDir}/${outdirText}/11_curated/superimposed"
    def reportCurated = outdirText.startsWith("/")
        ? "${outdirText}/11_curated"
        : "${workflow.launchDir}/${outdirText}/11_curated"
    """
    set -euo pipefail

    python3 ${py} \\
        --pairs ${pairs} \\
        --manifest ${manifest} \\
        --models-dir ${models_dir} \\
        --alignments-dir ${alignments_dir} \\
        --outdir . \\
        --min-plddt ${params.af_min_plddt} \\
        ${params.af_write_superimposed ? '--write-superimposed' : '--no-write-superimposed'} \\
        --curated-dir '${reportCurated}' \\
        ${usalign}

    # The viewer folder is assembled here so it does not depend on publishDir.
    bundle=curated_structures
    if [ ! -d "\$bundle" ]; then
        bundle=report_bundle
        mkdir -p "\$bundle"
        if compgen -G "superimposed/*.pdb" > /dev/null; then
            cp -a superimposed/*.pdb "\$bundle/"
        fi
        cp -a substitutions.tsv "\$bundle/"
        python3 - <<'PY'
import csv
import shutil
from pathlib import Path

dest = Path("report_bundle")
seen = set()
with open("structure_comparison_summary.tsv", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row.get("status") != "ok":
            continue
        src = Path(row.get("reference_structure") or "")
        if not src.is_file():
            continue
        raw = f"{row.get('Orthogroup', '')}__{row.get('reference_id', '')}{src.suffix.lower()}"
        name = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in raw)
        if name in seen:
            continue
        seen.add(name)
        shutil.copy2(src, dest / name)
PY
    fi
    n_src=\$(find "\$bundle" -type f | wc -l)
    if [ "\$n_src" -eq 0 ]; then
        echo "ERROR: no files to put in ${reportStructures}." >&2
        echo "pairs.tsv and the manifest did not produce a reference and a second model." >&2
        exit 1
    fi
    rm -rf '${reportStructures}'
    mkdir -p '${reportStructures}'
    cp -a "\$bundle"/. '${reportStructures}/'
    echo "Report structures: \$(find '${reportStructures}' -type f -name '*.pdb' | wc -l) PDBs in ${reportStructures}"
    find '${reportStructures}' -type f -print

    # The same fitted models, under the name used in 09_structure_comparison,
    # so 11_curated can be copied on its own.
    if compgen -G "superimposed/*.pdb" > /dev/null; then
        rm -rf '${reportSuperimposed}'
        mkdir -p '${reportSuperimposed}'
        cp -a superimposed/. '${reportSuperimposed}/'
        cp -a substitutions.tsv structure_comparison_summary.tsv '${reportSuperimposed}/'
        cat > '${reportSuperimposed}/README.txt' <<'EOF'
Fitted ortholog models from 09_structure_comparison/superimposed.

These are real copies, so this curated folder can be shared without the rest of the pipeline output.
structures/ next to structures.html also holds these models, plus the reference PDBs and substitutions.tsv.
Open structures.html and choose the structures folder to view them.
EOF
        echo "Report superimposed: \$(find '${reportSuperimposed}' -type f -name '*.pdb' | wc -l) PDBs in ${reportSuperimposed}"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        biopython: \$(python3 -c 'import Bio; print(Bio.__version__)')
    END_VERSIONS
    """
}
