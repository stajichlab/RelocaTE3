/*
 * RELOCATE3_LR_CALL: long-read stage 5 (run-all's lr-call).
 *
 *   relocaTE3 lr-call --sample <id> -o longread --clusters <id>.clusters.tsv.gz
 *       --signatures <id>.signatures.tsv.gz --te-hits <id>.te_hits.tsv.gz
 *       --shared-read-window <params.shared_read_window>
 *
 * Input:  [ meta, clusters, signatures, te_hits ]
 * Output: calls    [ meta, longread/<id>.calls.tsv.gz ]
 *         versions versions.yml
 */

process RELOCATE3_LR_CALL {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(clusters), path(signatures), path(te_hits)

    output:
    tuple val(meta), path("longread/${meta.id}.calls.tsv.gz"), emit: calls
    path "versions.yml", emit: versions

    script:
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-call \\
        --sample ${meta.id} \\
        -o longread \\
        --clusters ${clusters} \\
        --signatures ${signatures} \\
        --te-hits ${te_hits} \\
        --shared-read-window ${params.shared_read_window}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p longread
    touch longread/${meta.id}.calls.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
