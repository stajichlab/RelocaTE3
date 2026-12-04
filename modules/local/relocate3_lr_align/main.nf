/*
 * RELOCATE3_LR_ALIGN: long-read stage 1 (`relocaTE3 run-all --read-type`'s
 * lr-align), once per long-read sample.
 *
 *   relocaTE3 lr-align --sample <id> -o longread --genome <genome>
 *       --read-type <meta.read_type> --threads <cpus>
 *       ( --reads <FASTQ> [<FASTQ> ...] | --bam <BAM/CRAM> )
 *
 * Arguments are those run-all passes to lr-align (src/RelocaTE3/longread/run.py
 * plan_stages). FASTQs: every FASTQ of the sample (its sheet rows, in sheet
 * order) goes to one --reads list; minimap2 aligns them together, so the
 * reads are never concatenated first (no CAT_FASTQ). Each FASTQ is staged in
 * its own numbered dir (reads/1/, reads/2/, ...), as rows may share a file
 * name. A given BAM/CRAM is staged with its index beside it (given/); lr-align
 * checks it against the genome and links it (and its index) as
 * longread/<id>.lr.bam (or .lr.cram), a symlink to the original file, as
 * run-all does.
 *
 * Input:  [ meta, [ FASTQs ] or [], BAM/CRAM or [], its index or [] ]
 *         [ genome, [ genome index files ] ]   (.fai needed for CRAM)
 * Output: alignment [ meta, longread/<id>.lr.{bam,cram}, its index,
 *                     longread/<id>.lr.meta.tsv (sidecar: reference id,
 *                     read type, genome) ]
 *         versions  versions.yml
 */

process RELOCATE3_LR_ALIGN {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(reads, stageAs: 'reads/?/*', arity: '0..*'), path(bam, stageAs: 'given/*', arity: '0..*'), path(bam_index, stageAs: 'given/*', arity: '0..*')
    tuple path(genome), path(genome_index)

    output:
    tuple val(meta), path("longread/${meta.id}.lr.{bam,cram}"), path("longread/${meta.id}.lr.{bam,cram}.{bai,csi,crai}"), path("longread/${meta.id}.lr.meta.tsv"), emit: alignment
    path "versions.yml", emit: versions

    script:
    if (bam && reads) {
        error("RELOCATE3_LR_ALIGN ${meta.id}: both FASTQs and a BAM/CRAM given")
    }
    if (!bam && !reads) {
        error("RELOCATE3_LR_ALIGN ${meta.id}: neither FASTQs nor a BAM/CRAM given")
    }
    def source = bam ? "--bam ${bam[0]}" : "--reads ${reads.join(' ')}"
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-align \\
        --sample ${meta.id} \\
        -o longread \\
        --genome ${genome} \\
        --read-type ${meta.read_type} \\
        --threads ${task.cpus} \\
        ${source}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | sed -n '1s/^samtools //p')
    END_VERSIONS
    """

    stub:
    def kind = bam && bam[0].name.toLowerCase().endsWith('.cram') ? 'cram' : 'bam'
    def index = kind == 'cram' ? 'crai' : 'bai'
    def source = bam ? "--bam ${bam[0]}" : "--reads ${reads.join(' ')}"
    """
    # relocaTE3 lr-align --read-type ${meta.read_type} ${source}   (named here so tests can check the inputs)
    mkdir -p longread
    touch longread/${meta.id}.lr.${kind} longread/${meta.id}.lr.${kind}.${index} longread/${meta.id}.lr.meta.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
