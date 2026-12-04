/*
 * LONG_READ_SAMPLE: the stages of `relocaTE3 run-all --read-type
 * {ont,ont-hq,hifi,clr}`, one task each (src/RelocaTE3/longread/run.py).
 *
 *   LR_ALIGN -> LR_SIGNATURES -> LR_CLUSTER, LR_ANNOTATE -> LR_CALL
 *            -> LR_PLACE -> LR_GENOTYPE -> LR_EXPORT
 *      |                                       ^
 *      +-------------> [LR_ABSENCE] -----------+
 *   (LR_CLUSTER and LR_ANNOTATE both read the signatures and run in
 *    parallel; LR_ABSENCE, only with an annotation, reads the alignment and
 *    runs beside the calling stages, not between them: only LR_EXPORT
 *    waits for its table)
 *
 * With an annotation (params.long_read_ref_te_annotation, else
 * params.repeatmasker: RepeatMasker .out, GFF3 or BED)
 * LR_PLACE and LR_EXPORT get it as --ref-te-annotation (+ --family-map when
 * a family map is given), LR_ABSENCE runs and its table goes to LR_EXPORT
 * as --ref-absence, as run-all does. Without one, none of that.
 *
 * Channels are joined on meta ([ id, read_type ]), the same map at every
 * stage of one sample. Every alignment input carries the BAM/CRAM, its index
 * and the lr-align sidecar (<id>.lr.meta.tsv), staged side by side so each
 * stage checks the sidecar as in run-all.
 *
 * Take: samples            [ meta, [ FASTQs ] or [], BAM/CRAM or [], its index or [] ]
 *                          (one per long-read sample; exactly one source;
 *                          the index found by the caller)
 *       genome_with_index  [ genome, [ index files ] ]   (value channel)
 *       te_library         TE library FASTA
 *       annotation         reference TE annotation, or []
 *       family_map         family map TSV, or [] (ignored without an annotation)
 * Emit: characterized      [ meta, <target>.<te_name>.all_nonref_insert.characTErized.txt ]
 *       versions           versions.yml of every task
 */

include { RELOCATE3_LR_ALIGN      } from '../../modules/local/relocate3_lr_align/main'
include { RELOCATE3_LR_SIGNATURES } from '../../modules/local/relocate3_lr_signatures/main'
include { RELOCATE3_LR_CLUSTER    } from '../../modules/local/relocate3_lr_cluster/main'
include { RELOCATE3_LR_ANNOTATE   } from '../../modules/local/relocate3_lr_annotate/main'
include { RELOCATE3_LR_CALL       } from '../../modules/local/relocate3_lr_call/main'
include { RELOCATE3_LR_PLACE      } from '../../modules/local/relocate3_lr_place/main'
include { RELOCATE3_LR_GENOTYPE   } from '../../modules/local/relocate3_lr_genotype/main'
include { RELOCATE3_LR_ABSENCE    } from '../../modules/local/relocate3_lr_absence/main'
include { RELOCATE3_LR_EXPORT     } from '../../modules/local/relocate3_lr_export/main'

workflow LONG_READ_SAMPLE {
    take:
    samples
    genome_with_index
    te_library
    annotation
    family_map

    main:
    ch_versions = channel.empty()
    // run-all passes --family-map only with an annotation
    def fmap = annotation ? family_map : []

    RELOCATE3_LR_ALIGN(samples, genome_with_index)
    ch_versions = ch_versions.mix(RELOCATE3_LR_ALIGN.out.versions)
    // [ meta, <id>.lr.{bam,cram}, index, <id>.lr.meta.tsv ]
    ch_alignment = RELOCATE3_LR_ALIGN.out.alignment

    RELOCATE3_LR_SIGNATURES(ch_alignment, genome_with_index)
    ch_versions = ch_versions.mix(RELOCATE3_LR_SIGNATURES.out.versions)
    ch_signatures = RELOCATE3_LR_SIGNATURES.out.signatures

    RELOCATE3_LR_CLUSTER(ch_signatures)
    ch_versions = ch_versions.mix(RELOCATE3_LR_CLUSTER.out.versions)
    ch_clusters = RELOCATE3_LR_CLUSTER.out.clusters

    RELOCATE3_LR_ANNOTATE(ch_signatures, te_library)
    ch_versions = ch_versions.mix(RELOCATE3_LR_ANNOTATE.out.versions)

    // [ meta, clusters, signatures, te_hits ]
    RELOCATE3_LR_CALL(
        ch_clusters
            .join(ch_signatures)
            .join(RELOCATE3_LR_ANNOTATE.out.te_hits)
    )
    ch_versions = ch_versions.mix(RELOCATE3_LR_CALL.out.versions)

    // [ meta, calls, clusters, signatures ]
    RELOCATE3_LR_PLACE(
        RELOCATE3_LR_CALL.out.calls
            .join(ch_clusters)
            .join(ch_signatures),
        genome_with_index,
        te_library,
        annotation,
        fmap
    )
    ch_versions = ch_versions.mix(RELOCATE3_LR_PLACE.out.versions)

    // [ meta, sites, clusters, signatures, alignment, index, sidecar ]
    RELOCATE3_LR_GENOTYPE(
        RELOCATE3_LR_PLACE.out.sites
            .join(ch_clusters)
            .join(ch_signatures)
            .join(ch_alignment),
        genome_with_index
    )
    ch_versions = ch_versions.mix(RELOCATE3_LR_GENOTYPE.out.versions)

    // [ meta, genotypes, ref_absence table or [] ]
    ch_export = RELOCATE3_LR_GENOTYPE.out.genotypes
        .map { meta, genotypes -> [ meta, genotypes, [] ] }
    if (annotation) {
        RELOCATE3_LR_ABSENCE(ch_alignment, genome_with_index, annotation, fmap)
        ch_versions = ch_versions.mix(RELOCATE3_LR_ABSENCE.out.versions)
        ch_export = RELOCATE3_LR_GENOTYPE.out.genotypes
            .join(RELOCATE3_LR_ABSENCE.out.absence)
    }

    RELOCATE3_LR_EXPORT(ch_export, genome_with_index, annotation, fmap)
    ch_versions = ch_versions.mix(RELOCATE3_LR_EXPORT.out.versions)

    emit:
    characterized = RELOCATE3_LR_EXPORT.out.characterized
    versions      = ch_versions
}
