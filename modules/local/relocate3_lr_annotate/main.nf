/*
 * RELOCATE3_LR_ANNOTATE: long-read stage 4 (run-all's lr-annotate): the
 * inserted and clipped sequences against the TE library, one minimap2 run.
 *
 *   relocaTE3 lr-annotate --sample <id> -o longread
 *       --signatures <id>.signatures.tsv.gz --te-library <library> --threads <cpus>
 *
 * Input:  [ meta, <id>.signatures.tsv.gz ]
 *         TE library FASTA
 * Output: te_hits  [ meta, longread/<id>.te_hits.tsv.gz ]
 *         versions versions.yml
 */

process RELOCATE3_LR_ANNOTATE {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(signatures)
    path te_library

    output:
    tuple val(meta), path("longread/${meta.id}.te_hits.tsv.gz"), emit: te_hits
    path "versions.yml", emit: versions

    script:
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-annotate \\
        --sample ${meta.id} \\
        -o longread \\
        --signatures ${signatures} \\
        --te-library ${te_library} \\
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
        minimap2: \$(minimap2 --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p longread
    touch longread/${meta.id}.te_hits.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
