/*
 * RELOCATE3_LR_EXPORT: long-read last stage (run-all's lr-export): the
 * genotyped PASS sites as the short-read per-sample files, under results/.
 *
 *   relocaTE3 lr-export --sample <id> -o results --genotypes <id>.genotypes.tsv.gz
 *       --target <params.target> --te-name <params.te_name> --genome <genome>
 *       [--ref-te-annotation <params.repeatmasker> [--family-map <params.ref_te_family_map>]]
 *       [--ref-absence <id>.ref_absence.tsv.gz]
 *
 * Arguments are those run-all passes to lr-export. Optional inputs are []
 * when absent (no params.repeatmasker: no annotation, family map or absence
 * table). Writes results/<target>.<te_name>.all_nonref_insert{.txt,.gff,
 * .raw/.all/.high_conf tiers,.characTErized.{gff,txt}} and, with an absence
 * table, results/<target>.<te_name>.ref_absence.txt: the names the
 * short-read path writes, so the cohort reads both alike.
 *
 * TMPDIR is left as the executor sets it, unlike the other modules: the
 * only temporary file is the reference TE BED, which lr-export writes in a
 * tempfile directory when its path in the task directory matches the
 * short-read RepeatMasker name hint ('rm', '.out' or 'repeatmasker'); a
 * TMPDIR inside the task directory would match again.
 *
 * Input:  [ meta, genotypes, ref_absence table or [] ]
 *         [ genome, [ genome index files ] ]
 *         reference TE annotation, or []
 *         family map TSV, or []
 * Output: results       [ meta, [ results/<target>.<te_name>.* ] ]
 *         characterized [ meta, results/<target>.<te_name>.all_nonref_insert.characTErized.txt ]
 *         versions      versions.yml
 */

process RELOCATE3_LR_EXPORT {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(genotypes), path(ref_absence, arity: '0..*')
    tuple path(genome), path(genome_index)
    path annotation
    path family_map

    output:
    tuple val(meta), path("results/${params.target}.${params.te_name}.*"), emit: results
    tuple val(meta), path("results/${params.target}.${params.te_name}.all_nonref_insert.characTErized.txt"), emit: characterized
    path "versions.yml", emit: versions

    script:
    def ref_te = annotation ? "--ref-te-annotation ${annotation}" + (family_map ? " --family-map ${family_map}" : '') : ''
    def absence = ref_absence ? "--ref-absence ${ref_absence[0]}" : ''
    """
    relocaTE3 lr-export \\
        --sample ${meta.id} \\
        -o results \\
        --genotypes ${genotypes} \\
        --target ${params.target} \\
        --te-name ${params.te_name} \\
        --genome ${genome} \\
        ${ref_te} \\
        ${absence}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: \$(relocaTE3 --version)
    END_VERSIONS
    """

    stub:
    def stem = "results/${params.target}.${params.te_name}"
    def absence = ref_absence ? "--ref-absence ${ref_absence[0]}" : ''
    """
    # relocaTE3 lr-export ${absence}   (named here so tests can check the inputs)
    mkdir -p results
    for suffix in .txt .gff .raw.txt .raw.gff .all.txt .all.gff .high_conf.txt .high_conf.gff .characTErized.gff .characTErized.txt; do
        touch ${stem}.all_nonref_insert\${suffix}
    done
    ${ref_absence ? "touch ${stem}.ref_absence.txt" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        relocate3: stub
    END_VERSIONS
    """
}
