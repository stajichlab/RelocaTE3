/*
 * RELOCATE3: per-sample TE insertion calling, as `relocaTE3 run-all` per sample.
 *
 *   samples (grouped by groupLanes in main.nf, before any task), by meta.read_type:
 *     short           -> CAT_FASTQ (only for a sample with several lanes)
 *                     -> ONE_SAMPLE
 *     ont, ont-hq, hifi, clr
 *                     -> LONG_READ_SAMPLE (run-all --read-type; several FASTQs
 *                        go to lr-align together, never through CAT_FASTQ)
 *   genome            -> PREPARE_GENOME (once, for both)
 *   all characterized -> RELOCATE3_COHORT (once; short- and long-read tables
 *                        alike; only if any sample was characterized)
 *   summaries         -> MULTIQC (once, at the end; unless skip_multiqc)
 *   versions.yml      -> ${params.outdir}/pipeline_info/software_versions.yml
 *
 * Published files (conf/modules.config): each sample's are run-all's, under
 * ${params.outdir}/<sample>/ (long reads: longread/ and results/); the cohort's under ${params.outdir}/cohort/;
 * the report under ${params.outdir}/multiqc/.
 */

include { CAT_FASTQ      } from '../modules/local/cat_fastq/main'
include { PREPARE_GENOME } from '../subworkflows/local/prepare_genome'
include { ONE_SAMPLE     } from '../subworkflows/local/one_sample'
include { LONG_READ_SAMPLE } from '../subworkflows/local/long_read_sample'
include { RELOCATE3_COHORT } from '../modules/local/relocate3_cohort/main'
include { MULTIQC        } from '../modules/local/multiqc/main'

workflow RELOCATE3 {
    take:
    ch_samples // channel: one per sample (groupLanes): short [ meta (id, read_type), [ R1 lanes ], [ R2 lanes ], genotype_bam or [] ]; long [ meta, [ FASTQs ], [], bam or [] ]

    main:
    ch_versions = channel.empty()

    // Short-read samples take the path below, unchanged; long-read samples
    // (meta.read_type ont, ont-hq, hifi, clr) go to LONG_READ_SAMPLE.
    ch_by_type = ch_samples
        .branch { meta, _reads_1, _reads_2, _bam ->
            short_read: meta.read_type == 'short'
            long_read: true
        }
    ch_short = ch_by_type.short_read

    // The genotype BAM travels apart from meta and the reads: only
    // CHARACTERIZE reads it, so adding, moving or touching it must not change
    // the inputs (and -resume hashes) of the sample's other tasks.
    // [ meta, BAM/CRAM, index ] for samples that bring their own alignment
    ch_genotype_bams = ch_short
        .filter { _meta, _reads_1, _reads_2, bam -> bam }
        .map { meta, _reads_1, _reads_2, bam -> [ meta, bam, genotypeBamIndex(meta.id, bam) ] }

    ch_lanes = ch_short
        .map { meta, reads_1, reads_2, _bam -> [ meta, reads_1, reads_2 ] }
        .branch { _meta, reads_1, _reads_2 ->
            merge: reads_1.size() > 1
            single: true
        }

    CAT_FASTQ(ch_lanes.merge)
    ch_versions = ch_versions.mix(CAT_FASTQ.out.versions)

    // [ meta, R1, R2 ], R2 is [] for single-end
    ch_reads = ch_lanes.single
        .map { meta, reads_1, reads_2 -> [ meta, reads_1[0], reads_2 ? reads_2[0] : [] ] }
        .mix(CAT_FASTQ.out.reads)

    PREPARE_GENOME(file(params.genome, checkIfExists: true))
    ch_versions = ch_versions.mix(PREPARE_GENOME.out.versions)

    def te_library = file(params.te_library, checkIfExists: true)
    def repeatmasker = params.repeatmasker ? file(params.repeatmasker, checkIfExists: true) : []

    ONE_SAMPLE(
        ch_reads,
        PREPARE_GENOME.out.genome_with_index,
        te_library,
        repeatmasker,
        ch_genotype_bams
    )
    ch_versions = ch_versions.mix(ONE_SAMPLE.out.versions)

    // Long reads: [ meta, [ FASTQs ] or [], BAM/CRAM or [], its index or [] ].
    // The reference TE annotation is params.long_read_ref_te_annotation, else
    // params.repeatmasker (the long-read code reads RepeatMasker .out, GFF3
    // or BED, by extension; short-read samples read repeatmasker as .out
    // only, hence the separate parameter); the family map goes with it.
    def lr_annotation_param = params.long_read_ref_te_annotation ?: params.repeatmasker
    def lr_annotation = lr_annotation_param ? file(lr_annotation_param, checkIfExists: true) : []
    if (params.ref_te_family_map && !lr_annotation_param) {
        log.warn("--ref_te_family_map is used only with a long-read reference TE annotation (--long_read_ref_te_annotation or --repeatmasker); ignored")
    }
    LONG_READ_SAMPLE(
        ch_by_type.long_read
            .map { meta, fastqs, _unused, bam ->
                [ meta, fastqs, bam ? [ bam ] : [], bam ? [ genotypeBamIndex(meta.id, bam, 'bam') ] : [] ]
            },
        PREPARE_GENOME.out.genome_with_index,
        te_library,
        lr_annotation,
        lr_annotation_param && params.ref_te_family_map ? file(params.ref_te_family_map, checkIfExists: true) : []
    )
    ch_versions = ch_versions.mix(LONG_READ_SAMPLE.out.versions)

    // Cohort tables, once. toSortedList waits for every sample and orders the
    // tables by sample id, so the task's inputs (-resume) do not depend on
    // the order samples finish. It emits [] when no sample was characterized
    // (--genotype false, no genotype_bam, no long-read sample): then no
    // COHORT. Long-read samples are always characterized (lr-export).
    RELOCATE3_COHORT(
        ONE_SAMPLE.out.characterized
            .mix(LONG_READ_SAMPLE.out.characterized)
            .map { meta, table -> [ meta.id, table ] }
            .toSortedList { a, b -> a[0] <=> b[0] }
            .filter { pairs -> pairs.size() > 0 }
            .map { pairs -> [ pairs.collect { p -> p[0] }, pairs.collect { p -> p[1] } ] }
    )
    ch_versions = ch_versions.mix(RELOCATE3_COHORT.out.versions)

    // One entry per process: identical versions.yml of several samples
    // collapse. Plus the workflow's own entry (as nf-core pipelines do).
    ch_versions_text = ch_versions
        .map { f -> f.text }
        .unique()
        .mix(channel.of(workflowVersions()))

    ch_report_versions = channel.empty()
    if (!params.skip_multiqc) {
        // MultiQC's "Software versions" section reads *_mqc_versions.yml:
        // { group: { tool: version } }. Groups are the simple process names.
        ch_mqc_versions = ch_versions_text
            .map { text -> text.replaceAll(/(?m)^"(?:[^":]*:)*([^":]+)":/, '$1:') }
            .collectFile(name: 'relocate3_software_mqc_versions.yml', sort: true)

        // Summary files only; sorted by name (unique: cohort, <id>.stats,
        // versions) so the task's inputs do not depend on completion order.
        MULTIQC(
            RELOCATE3_COHORT.out.summary
                .mix(ONE_SAMPLE.out.stats.map { _meta, stats -> stats })
                .mix(ch_mqc_versions)
                .toSortedList { a, b -> a.name <=> b.name },
            file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
            reportComment()
        )
        ch_report_versions = MULTIQC.out.versions.map { f -> f.text }
    }

    ch_versions_text
        .mix(ch_report_versions)
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", sort: true)
}

/*
 * The workflow's entry in software_versions.yml, as nf-core pipelines write it.
 */
def workflowVersions() {
    return "Workflow:\n    Nextflow: ${workflow.nextflow.version}\n    ${workflow.manifest.name}: ${workflow.manifest.version}\n"
}

/*
 * The MultiQC report comment: pipeline version and what ran the tasks
 * (pipeline_info/software_environment.txt has the full record). It is a
 * MULTIQC input, so it holds nothing that changes from run to run (no run
 * name or start time): an unchanged -resume then caches the report.
 */
def reportComment() {
    def revision = workflow.commitId ? " (${workflow.revision ?: 'commit'} ${workflow.commitId.take(7)})" : ''
    def software = workflow.containerEngine
        ? "${workflow.containerEngine} image ${workflow.container}"
        : (workflow.profile.tokenize(',').contains('pixi') ? "pixi environment ${params.pixi_env}" : 'tools on the host PATH')
    return "${workflow.manifest.name} ${workflow.manifest.version}${revision}; software: ${software}."
}

/*
 * Group sample-sheet rows ([ meta (id, read_type), fastq_1, fastq_2,
 * genotype_bam, bam ] from samplesheetToList; an empty cell is []) by sample,
 * keeping sheet order (groupBy keeps the first-seen order of keys and the
 * order of rows within a key). The rows of a sample must share read_type.
 * Short-read rows must agree on single- vs paired-end and on genotype_bam;
 * long-read rows give FASTQs (one per row, all joined, none listed twice:
 * its reads would be counted twice) or one bam row. A
 * given genotype_bam or bam needs its index next to it. assets/schema_input.json
 * has the per-row rules (fastq_2/genotype_bam short only, bam long only,
 * exactly one of fastq_1/bam per long-read row). Called on the list in
 * main.nf, so a bad sheet fails with its message before any task starts (an
 * error raised inside a channel operator is reported only as
 * InvocationTargetException).
 *
 * Returns one tuple per sample, all of four elements; branch on meta.read_type:
 *   short: [ meta, [ R1 lanes ], [ R2 lanes ], genotype_bam or [] ]
 *          (R2 lanes [] for single-end)
 *   long:  [ meta, [ FASTQs ], [], bam or [] ]
 *          (FASTQs [] when bam is given; slot 3 always [])
 *   meta is [ id: sample, read_type: short|ont|ont-hq|hifi|clr ].
 */
def groupLanes(rows) {
    return rows
        .groupBy { row -> row[0].id }
        .collect { id, lanes ->
            def types = lanes.collect { row -> row[0].read_type }.unique()
            if (types.size() > 1) {
                error("Sample '${id}': its sample-sheet rows mix read_type values (${types.join(', ')}); all rows of a sample must have the same read_type")
            }
            def meta = [ id: id, read_type: types[0] ]
            return meta.read_type == 'short' ? groupShortLanes(meta, lanes) : groupLongReads(meta, lanes)
        }
}

def groupShortLanes(meta, lanes) {
    def id = meta.id
    def paired = lanes.collect { row -> row[2] ? 'paired-end' : 'single-end' }.unique()
    if (paired.size() > 1) {
        error("Sample '${id}': its sample-sheet rows mix paired-end and single-end reads (${paired.join(', ')}); all lanes of a sample must be the same")
    }
    def bams = lanes.collect { row -> row[3] ? row[3].toString() : '' }.unique()
    if (bams.size() > 1) {
        error("Sample '${id}': its sample-sheet rows give different genotype_bam values (${bams.collect { b -> b ?: '<empty>' }.join(', ')}); all lanes of a sample must give the same one")
    }
    def bam = lanes[0][3] ?: []
    if (bam) {
        genotypeBamIndex(id, bam)
    }
    return [ meta, lanes.collect { row -> row[1] }, lanes.findAll { row -> row[2] }.collect { row -> row[2] }, bam ]
}

def groupLongReads(meta, lanes) {
    def id = meta.id
    def bamRows = lanes.findAll { row -> row[4] }
    if (bamRows && bamRows.size() < lanes.size()) {
        error("Sample '${id}' (read_type ${meta.read_type}): its sample-sheet rows mix fastq_1 and bam; give the reads as FASTQ rows or as one bam row")
    }
    if (bamRows.size() > 1) {
        error("Sample '${id}' (read_type ${meta.read_type}): ${bamRows.size()} bam rows; a long-read sample takes one bam")
    }
    if (bamRows) {
        def bam = bamRows[0][4]
        genotypeBamIndex(id, bam, 'bam')
        return [ meta, [], [], bam ]
    }
    def fastqs = lanes.collect { row -> row[1] }
    def repeated = fastqs.countBy { f -> f.toString() }.findAll { _f, n -> n > 1 }.keySet()
    if (repeated) {
        error("Sample '${id}' (read_type ${meta.read_type}): its sample-sheet rows list ${repeated.join(', ')} more than once; give each FASTQ once")
    }
    return [ meta, fastqs, [], [] ]
}

/*
 * The index of a sample's genotype_bam (or long-read bam: column), which must
 * sit next to it: <file>.bai or <file>.csi for BAM, <file>.crai for CRAM.
 */
def genotypeBamIndex(id, bam, column = 'genotype_bam') {
    def suffixes = bam.name.endsWith('.cram') ? [ '.crai' ] : [ '.bai', '.csi' ]
    def candidates = suffixes.collect { s -> file("${bam}${s}") }
    def index = candidates.find { f -> f.exists() }
    if (!index) {
        error("Sample '${id}': ${column} ${bam} has no index; expected ${candidates.join(' or ')} (create it with `samtools index`)")
    }
    return index
}
