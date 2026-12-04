/*
 * RELOCATE3_LR_PLACE: long-read stage 6 (run-all's lr-place): exact
 * breakpoints, TSDs and the inserted TE sequence of every call.
 *
 *   relocaTE3 lr-place --sample <id> -o longread --calls <id>.calls.tsv.gz
 *       --clusters <id>.clusters.tsv.gz --signatures <id>.signatures.tsv.gz
 *       --genome <genome> --te-library <library>
 *       --consensus-engine <params.consensus_engine> --threads <cpus>
 *       [--ref-te-annotation <annotation> [--family-map <params.ref_te_family_map>]]
 *
 * Arguments are those run-all passes to lr-place. Optional inputs are []
 * when absent: the annotation without params.long_read_ref_te_annotation
 * or params.repeatmasker (no ref_te_boundary flag), the family map without
 * params.ref_te_family_map
 * (passed only with an annotation, as run-all does).
 *
 * versions.yml records both consensus engines (pyabpoa, pyspoa: which one
 * --consensus-engine auto picked is in the sites table's schema line) from
 * their package metadata, without importing pyabpoa, whose import can crash
 * on CPUs without AVX2 (RelocaTE3.longread.consensus).
 *
 * Input:  [ meta, calls, clusters, signatures ]
 *         [ genome, [ genome index files ] ]
 *         TE library FASTA
 *         reference TE annotation (RepeatMasker .out, GFF3 or BED), or []
 *         family map TSV, or []
 * Output: sites      [ meta, longread/<id>.sites.tsv.gz ]
 *         insertions [ meta, longread/<id>.te_insertions.fa ]
 *         versions   versions.yml
 */

process RELOCATE3_LR_PLACE {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(calls), path(clusters), path(signatures)
    tuple path(genome), path(genome_index)
    path te_library
    path annotation
    path family_map

    output:
    tuple val(meta), path("longread/${meta.id}.sites.tsv.gz"), emit: sites
    tuple val(meta), path("longread/${meta.id}.te_insertions.fa"), emit: insertions
    path "versions.yml", emit: versions

    script:
    def ref_te = annotation ? "--ref-te-annotation ${annotation}" + (family_map ? " --family-map ${family_map}" : '') : ''
    """
    # Temporary files (Python tempfile) in the task directory, not /tmp.
    export TMPDIR="\${PWD}"

    relocaTE3 lr-place \\
        --sample ${meta.id} \\
        -o longread \\
        --calls ${calls} \\
        --clusters ${clusters} \\
        --signatures ${signatures} \\
        --genome ${genome} \\
        --te-library ${te_library} \\
        --consensus-engine ${params.consensus_engine} \\
        --threads ${task.cpus} \\
        ${ref_te}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
        minimap2: \$(minimap2 --version)
        pysam: \$(python -c "from importlib.metadata import version; print(version('pysam'))" 2>/dev/null || echo 'not installed')
        pyabpoa: \$(python -c "from importlib.metadata import version; print(version('pyabpoa'))" 2>/dev/null || echo 'not installed')
        pyspoa: \$(python -c "from importlib.metadata import version; print(version('pyspoa'))" 2>/dev/null || echo 'not installed')
    END_VERSIONS
    """

    stub:
    def ref_te = annotation ? "--ref-te-annotation ${annotation}" + (family_map ? " --family-map ${family_map}" : '') : ''
    """
    # relocaTE3 lr-place ${ref_te}   (named here so tests can check the inputs)
    mkdir -p longread
    touch longread/${meta.id}.sites.tsv.gz longread/${meta.id}.te_insertions.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
