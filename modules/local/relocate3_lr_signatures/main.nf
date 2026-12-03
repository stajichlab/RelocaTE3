/*
 * RELOCATE3_LR_SIGNATURES: long-read stage 2 (run-all's lr-signatures).
 *
 *   relocaTE3 lr-signatures --sample <id> -o longread --bam <id>.lr.bam
 *       --read-type <meta.read_type> --genome <genome>
 *
 * The sidecar <id>.lr.meta.tsv is staged beside the BAM/CRAM, so lr-signatures
 * checks its reference id and read type, as in run-all.
 *
 * Input:  [ meta, <id>.lr.{bam,cram}, its index, <id>.lr.meta.tsv ]
 *         [ genome, [ genome index files ] ]
 * Output: signatures [ meta, longread/<id>.signatures.tsv.gz ]
 *         versions   versions.yml
 */

process RELOCATE3_LR_SIGNATURES {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(bam), path(bam_index), path(bam_meta)
    tuple path(genome), path(genome_index)

    output:
    tuple val(meta), path("longread/${meta.id}.signatures.tsv.gz"), emit: signatures
    path "versions.yml", emit: versions

    script:
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-signatures \\
        --sample ${meta.id} \\
        -o longread \\
        --bam ${bam} \\
        --read-type ${meta.read_type} \\
        --genome ${genome}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p longread
    touch longread/${meta.id}.signatures.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
