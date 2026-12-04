/*
 * RELOCATE3_LR_ABSENCE: annotated reference TE copies missing from a
 * long-read sample (run-all's lr-absence), only with a long-read annotation
 * (params.long_read_ref_te_annotation, else params.repeatmasker).
 *
 *   relocaTE3 lr-absence --sample <id> -o longread --bam <id>.lr.bam
 *       --annotation <annotation> [--family-map <params.ref_te_family_map>]
 *       --genome <genome> [--min-depth <params.long_read_min_depth>]   (only when set)
 *
 * The read type and reference id come from the sidecar <id>.lr.meta.tsv,
 * staged beside the BAM/CRAM, as in run-all.
 *
 * Input:  [ meta, <id>.lr.{bam,cram}, its index, <id>.lr.meta.tsv ]
 *         [ genome, [ genome index files ] ]
 *         reference TE annotation (RepeatMasker .out, GFF3 or BED)
 *         family map TSV, or []
 * Output: absence  [ meta, longread/<id>.ref_absence.tsv.gz ]
 *         versions versions.yml
 */

process RELOCATE3_LR_ABSENCE {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(bam_index), path(bam_meta)
    tuple path(genome), path(genome_index)
    path annotation
    path family_map

    output:
    tuple val(meta), path("longread/${meta.id}.ref_absence.tsv.gz"), emit: absence
    path "versions.yml", emit: versions

    script:
    def fmap = family_map ? "--family-map ${family_map}" : ''
    def min_depth = params.long_read_min_depth != null ? "--min-depth ${params.long_read_min_depth}" : ''
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-absence \\
        --sample ${meta.id} \\
        -o longread \\
        --bam ${bam} \\
        --annotation ${annotation} \\
        ${fmap} \\
        --genome ${genome} \\
        ${min_depth}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
        pysam: \$(python -c "from importlib.metadata import version; print(version('pysam'))" 2>/dev/null || echo 'not installed')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p longread
    touch longread/${meta.id}.ref_absence.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
