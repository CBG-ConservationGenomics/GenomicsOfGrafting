#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * GPU-server AlphaFold / ColabFold workflow
 *
 * Run this ON the GPU machine after copying results/08_alphafold_inputs/alphafold_inputs:
 *
 *   nextflow run workflows/alphafold.nf -profile gpu \
 *     --alphafold_inputs /data/handoff/alphafold_inputs \
 *     --outdir alphafold_results
 *
 * A colabfold_batch on PATH is used as-is. Otherwise the task runs
 * params.colabfold_image with Docker or Singularity/Apptainer. A registry
 * name is pulled once into the weight cache. A path to an existing .sif
 * is run as-is, which is what a GPU node needs when it cannot reach ghcr.io.
 * Weights live in params.colabfold_cache (default: colabfold_cache next to
 * the run). --af_msa_mode single_sequence skips the remote MSA server.
 */

params.alphafold_inputs = null
params.outdir           = 'alphafold_results'
params.af_tool          = 'colabfold'   // colabfold for now
params.af_num_models    = 1
params.af_num_recycle   = 3
params.af_use_amber     = false
params.colabfold_image  = 'ghcr.io/sokrypton/colabfold:1.6.0-cuda12'
params.colabfold_cache  = ''
params.af_msa_mode      = ''          // empty keeps ColabFold's remote MSA search

if (!params.alphafold_inputs) {
    error "Set --alphafold_inputs to the handoff directory (…/08_alphafold_inputs/alphafold_inputs)"
}

process RUN_COLABFOLD {
    tag "${fasta.baseName}"
    publishDir "${params.outdir}/models", mode: 'copy'
    label 'gpu'

    input:
    path fasta

    output:
    path "${fasta.baseName}_out", emit: model_dir

    script:
    def amber = params.af_use_amber ? '--amber' : ''
    def msa = params.af_msa_mode ? "--msa-mode ${params.af_msa_mode}" : ''
    def image = params.colabfold_image
    def cache = params.colabfold_cache ? params.colabfold_cache : "${workflow.launchDir}/colabfold_cache"
    """
    set -euo pipefail
    mkdir -p ${fasta.baseName}_out
    # Nextflow stages the fasta as a symlink. Docker mounts only this work
    # directory, so the link target is invisible and ColabFold reports the
    # fasta could not be found. Copy a real file before the container starts.
    cp -L '${fasta}' query.fasta
    HOST_PWD=\$(pwd -P)

    IMAGE='${image}'
    CACHE='${cache}'
    mkdir -p "\$CACHE"

    # A host install wins. Otherwise pull the official image. Docker needs
    # the NVIDIA container toolkit; Singularity/Apptainer needs --nv.
    # The image reads and writes weights under /cache.
    ENGINE=""
    IMAGE_SPEC=""
    if command -v colabfold_batch >/dev/null 2>&1; then
        ENGINE="host"
    fi

    pull_failed() {
        echo "ERROR: this node could not download \$IMAGE." >&2
        echo "Pull the image on a machine that can reach ghcr.io:" >&2
        echo "  apptainer pull colabfold_1.6.0-cuda12.sif docker://\$IMAGE" >&2
        echo "Copy that .sif here and resume with:" >&2
        echo "  --colabfold_image /path/to/colabfold_1.6.0-cuda12.sif" >&2
        exit 1
    }

    pick_engine() {
        if [ -n "\$ENGINE" ]; then
            return
        fi
        if [ -f "\$IMAGE" ]; then
            if command -v singularity >/dev/null 2>&1; then
                ENGINE="singularity"
            elif command -v apptainer >/dev/null 2>&1; then
                ENGINE="apptainer"
            else
                echo "ERROR: \$IMAGE is a local image file. Singularity or Apptainer has to run it." >&2
                exit 1
            fi
            IMAGE_SPEC="\$IMAGE"
            return
        fi
        if command -v docker >/dev/null 2>&1; then
            local docker_ok=0
            if command -v timeout >/dev/null 2>&1; then
                timeout 20 docker info >/dev/null 2>&1 && docker_ok=1
            elif docker info >/dev/null 2>&1; then
                docker_ok=1
            fi
            if [ "\$docker_ok" -eq 1 ]; then
                ENGINE="docker"
                IMAGE_SPEC="\$IMAGE"
                if ! docker image inspect "\$IMAGE" >/dev/null 2>&1; then
                    docker pull "\$IMAGE" || pull_failed
                fi
                return
            fi
        fi
        if command -v singularity >/dev/null 2>&1; then
            ENGINE="singularity"
        elif command -v apptainer >/dev/null 2>&1; then
            ENGINE="apptainer"
        else
            echo "ERROR: colabfold_batch is not on PATH, and Docker, Singularity, and Apptainer are unavailable." >&2
            echo "The workflow runs \$IMAGE when one of those can run it." >&2
            exit 1
        fi
        local sif_name sif
        sif_name=\$(printf '%s' "\$IMAGE" | tr '/:' '__')
        sif="\$CACHE/\${sif_name}.sif"
        if [ ! -f "\$sif" ]; then
            echo "Pulling \$IMAGE into \$sif"
            if command -v flock >/dev/null 2>&1; then
                if ! (
                    flock 8
                    if [ ! -f "\$sif" ]; then
                        "\$ENGINE" pull "\$sif" "docker://\$IMAGE" || { rm -f "\$sif"; exit 1; }
                    fi
                ) 8>"\$CACHE/.sif.lock"; then
                    pull_failed
                fi
            else
                "\$ENGINE" pull "\$sif" "docker://\$IMAGE" || { rm -f "\$sif"; pull_failed; }
            fi
        fi
        IMAGE_SPEC="\$sif"
    }

    run_in_image() {
        local mode="\$1"
        shift
        if [ "\$ENGINE" = "docker" ]; then
            if [ "\$mode" = "gpu" ]; then
                docker run --rm --gpus all --user "\$(id -u)" \\
                    -v "\$HOST_PWD:\$HOST_PWD" \\
                    -v "\$CACHE:/cache:rw" \\
                    -w "\$HOST_PWD" \\
                    "\$IMAGE" "\$@"
            else
                docker run --rm --user "\$(id -u)" \\
                    -v "\$HOST_PWD:\$HOST_PWD" \\
                    -v "\$CACHE:/cache:rw" \\
                    -w "\$HOST_PWD" \\
                    "\$IMAGE" "\$@"
            fi
            return
        fi
        if [ "\$mode" = "gpu" ]; then
            "\$ENGINE" exec --nv \\
                --bind "\$HOST_PWD" --pwd "\$HOST_PWD" \\
                --bind "\$CACHE:/cache" \\
                "\$IMAGE_SPEC" "\$@"
        else
            "\$ENGINE" exec \\
                --bind "\$HOST_PWD" --pwd "\$HOST_PWD" \\
                --bind "\$CACHE:/cache" \\
                "\$IMAGE_SPEC" "\$@"
        fi
    }

    ensure_weights() {
        local marker="\$CACHE/colabfold/params/download_finished.txt"
        if [ -f "\$marker" ]; then
            return
        fi
        if command -v flock >/dev/null 2>&1; then
            exec 9>"\$CACHE/.download.lock"
            flock 9
        fi
        if [ -f "\$marker" ]; then
            return
        fi
        echo "Downloading AlphaFold weights into \$CACHE"
        if ! run_in_image cpu python -m colabfold.download; then
            echo "ERROR: AlphaFold weights could not be downloaded into \$CACHE." >&2
            echo "On a machine that can reach storage.googleapis.com, with this image and that directory mounted at /cache:" >&2
            echo "  python -m colabfold.download" >&2
            echo "Copy the directory here and resume with --colabfold_cache pointing at it." >&2
            exit 1
        fi
    }

    if [ "\$ENGINE" = "host" ]; then
        echo "ColabFold: host colabfold_batch"
        colabfold_batch \\
            query.fasta \\
            ${fasta.baseName}_out \\
            --num-models ${params.af_num_models} \\
            --num-recycle ${params.af_num_recycle} \\
            ${amber} \\
            ${msa}
    else
        pick_engine
        echo "ColabFold: \$ENGINE \$IMAGE_SPEC (weights in \$CACHE)"
        ensure_weights
        run_in_image gpu colabfold_batch \\
            query.fasta \\
            ${fasta.baseName}_out \\
            --num-models ${params.af_num_models} \\
            --num-recycle ${params.af_num_recycle} \\
            ${amber} \\
            ${msa}
    fi
    """
}

process SUMMARIZE_AF {
    publishDir "${params.outdir}", mode: 'copy'
    label 'process_low'

    input:
    path model_dirs
    path manifest

    output:
    path "alphafold_summary.tsv"

    script:
    def py = file("${workflow.projectDir}/bin/summarize_alphafold.py")
    if (!py.exists()) {
        py = file("${workflow.projectDir}/../bin/summarize_alphafold.py")
    }
    """
    set -euo pipefail
    python3 ${py} \\
        --manifest ${manifest} \\
        --model-dirs ${model_dirs} \\
        --out-tsv alphafold_summary.tsv
    """
}

workflow {
    ch_fastas   = Channel.fromPath("${params.alphafold_inputs}/sequences/*.fasta", checkIfExists: true)
    ch_manifest = Channel.fromPath("${params.alphafold_inputs}/manifest.tsv", checkIfExists: true)

    if (params.af_tool != 'colabfold') {
        error "params.af_tool=${params.af_tool} not implemented yet; use --af_tool colabfold"
    }

    def cacheDir = params.colabfold_cache ? params.colabfold_cache : "${workflow.launchDir}/colabfold_cache"
    log.info "ColabFold: host colabfold_batch, or ${params.colabfold_image} with weights in ${cacheDir}"

    RUN_COLABFOLD(ch_fastas)
    SUMMARIZE_AF(RUN_COLABFOLD.out.model_dir.collect(), ch_manifest)
}

workflow.onComplete {
    log.info "AlphaFold workflow complete → ${params.outdir}"
}
