/*
 * RELOCATE3_LR_CLUSTER: long-read stage 3 (run-all's lr-cluster).
 *
 *   relocaTE3 lr-cluster --sample <id> -o longread --signatures <id>.signatures.tsv.gz
 *
 * Input:  [ meta, <id>.signatures.tsv.gz ]
 * Output: clusters [ meta, longread/<id>.clusters.tsv.gz ]
 *         versions versions.yml
 */

process RELOCATE3_LR_CLUSTER {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(signatures)

    output:
    tuple val(meta), path("longread/${meta.id}.clusters.tsv.gz"), emit: clusters
    path "versions.yml", emit: versions

    script:
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-cluster \\
        --sample ${meta.id} \\
        -o longread \\
        --signatures ${signatures}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p longread
    touch longread/${meta.id}.clusters.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
