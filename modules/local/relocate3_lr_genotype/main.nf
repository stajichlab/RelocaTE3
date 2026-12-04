/*
 * RELOCATE3_LR_GENOTYPE: long-read stage 7 (run-all's lr-genotype).
 *
 *   relocaTE3 lr-genotype --sample <id> -o longread --sites <id>.sites.tsv.gz
 *       --clusters <id>.clusters.tsv.gz --signatures <id>.signatures.tsv.gz
 *       --bam <id>.lr.bam --genome <genome>
 *       [--min-depth <params.long_read_min_depth>]   (only when set)
 *
 * The sidecar <id>.lr.meta.tsv is staged beside the BAM/CRAM, so lr-genotype
 * checks it against the sites, as in run-all.
 *
 * Input:  [ meta, sites, clusters, signatures, <id>.lr.{bam,cram}, its index, <id>.lr.meta.tsv ]
 *         [ genome, [ genome index files ] ]
 * Output: genotypes [ meta, longread/<id>.genotypes.tsv.gz ]
 *         versions  versions.yml
 */

process RELOCATE3_LR_GENOTYPE {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(sites), path(clusters), path(signatures), path(bam), path(bam_index), path(bam_meta)
    tuple path(genome), path(genome_index)

    output:
    tuple val(meta), path("longread/${meta.id}.genotypes.tsv.gz"), emit: genotypes
    path "versions.yml", emit: versions

    script:
    def min_depth = params.long_read_min_depth != null ? "--min-depth ${params.long_read_min_depth}" : ''
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-genotype \\
        --sample ${meta.id} \\
        -o longread \\
        --sites ${sites} \\
        --clusters ${clusters} \\
        --signatures ${signatures} \\
        --bam ${bam} \\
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
    touch longread/${meta.id}.genotypes.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
