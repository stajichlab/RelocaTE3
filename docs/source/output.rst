Output format
=============

Directory layout
----------------

.. code-block:: text

   <outdir>/
     <sample>.left.bam / <sample>.right.bam    reads aligned to the TE library (map)
     <sample>.repeat.minimap.sorted.bam        flanking reads aligned to genome (align-genome)
     te_containing/
       <sample>.read_repeat_name.txt           read → TE family assignment
       <sample>.left.ContainingReads.fq
       <sample>.right.ContainingReads.fq
     flanking/
       <sample>.left.flankingReads.fq          trimmed flanking reads (5′)
       <sample>.right.flankingReads.fq         trimmed flanking reads (3′)
     te_portions/
       <sample>.five_prime.fa                  5′ TE-matching portions
       <sample>.three_prime.fa                 3′ TE-matching portions
     results/
       <target>.<te_name>.all_nonref_insert.txt                 non-reference insertions (find-insertions)
       <target>.<te_name>.all_nonref_insert.characTErized.gff   genotyped insertions (characterize)
       <target>.<te_name>.all_nonref_insert.characTErized.txt

``<target>`` and ``<te_name>`` come from ``find-insertions --target`` / ``--te-name``.
The ``annotate-ref`` subcommand separately writes ``existingTE.bed`` (reference TE
copies) when run.

Long-read layout
----------------

``relocaTE3 run-all --read-type {ont,ont-hq,hifi,clr}`` (and the pipeline's
long-read samples) write:

.. code-block:: text

   <outdir>/
     longread/
       <sample>.lr.bam (or .lr.cram) + index   reads on the genome (lr-align; a linked --bam)
       <sample>.lr.meta.tsv                    lr-align sidecar
       <sample>.signatures.tsv.gz              lr-signatures
       <sample>.clusters.tsv.gz                lr-cluster
       <sample>.te_hits.tsv.gz                 lr-annotate
       <sample>.calls.tsv.gz                   lr-call
       <sample>.te_insertions.fa               lr-place
       <sample>.sites.tsv.gz                   lr-place
       <sample>.genotypes.tsv.gz               lr-genotype
       <sample>.ref_absence.tsv.gz             lr-absence (with an annotation)
       timing.tsv                              per-stage time (run-all only)
     results/
       <target>.<te_name>.all_nonref_insert.{txt,gff}            lr-export, short-read names
       <target>.<te_name>.all_nonref_insert.{raw,all,high_conf}.{txt,gff}
       <target>.<te_name>.all_nonref_insert.characTErized.{gff,txt}
       <target>.<te_name>.ref_absence.txt                         with an annotation
       timing.tsv                                                 lr-export's time (run-all only)

There is no ``all_nonref_supporting`` file for long reads.

The stage tables keep one row per call: ``sites`` and ``genotypes`` hold
every call ``lr-call`` made, but only calls it passed (``filter`` ``PASS``)
are placed and genotyped. A call it filtered has placement ``skipped`` (the
call position, no TSD or consensus, no FASTA record) and genotype class
``not_genotyped`` (zero read counts and allele fraction, not measured). In
``ref_absence.tsv.gz`` deletions that match no annotated copy keep a row
(class ``unannotated_deletion``) but are not genotyped either: their counts
are zeros, and the schema line records ``unannotated_genotyped=no``. Only
PASS sites and absent annotated copies reach ``results/``.

Long-read filters
~~~~~~~~~~~~~~~~~

The ``filter`` column of ``calls``, ``sites`` and ``genotypes`` is ``PASS``
or a comma-separated list of these reasons, in this order:

``no_te_hit``
    No read's inserted or clipped sequence hits the TE library (lr-call).
``few_te_reads``
    Fewer than 80% of the call's reads hit the TE library (lr-call).
``family_discordant``
    The top TE family holds fewer than 80% of the reads with a hit (lr-call).
``low_support``
    Fewer reads than ``lr-call --min-support`` (default 2 for ``hifi`` and
    ``ont-hq``, 3 for ``ont`` and ``clr``).
``low_te_fraction``
    Median TE coverage of the reads' inserted (spanning calls) or clipped
    (clip-only calls) sequence below ``lr-call --min-te-coverage``
    (0.80). Applies to clip-only calls since L8; before, spanning calls
    only.
``duplicate``
    A nearby PASS site of the same family with more reads was kept as the
    same insertion (lr-place).
``ref_te_boundary``
    A clip-only call inside or at the edge of an annotated reference copy of
    the same family (lr-place, with a reference TE annotation).
``shared_reads``
    Since L8: after the other lr-call filters, fewer than the minimum reads
    are left once reads already held by stronger calls on another sequence
    or more than ``--shared-read-window`` bp away (default 500000; ``0``
    off) are removed. Such "ghost" calls come from reads with a
    supplementary alignment onto another copy of the repeat. Never combined
    with another reason.

GFF3 attribute fields
---------------------

Each non-reference insertion feature has the following GFF3 ``attributes``
column entries, preserving the RelocaTE2 convention:

``Name``
    Single primary TE family name (from the TE library FASTA header).

``TE_family_support``
    Comma-separated ``family=count`` junction-read votes, ordered by decreasing
    support and then family name.

``TE_family_confidence``
    Fraction of informative family votes supporting ``Name``. This measures
    assignment agreement, not insertion-call confidence.

``TE_family_status``
    ``unique`` when only one family received votes, ``dominant`` when the
    primary family has an absolute majority, ``ambiguous`` when no family has
    a majority, or ``unassigned`` when no informative family vote is available.

``TE_supporting_family_support``
    Comma-separated ``family=count`` votes from bracketing supporting mates.
    These are reported separately because a mate links the TE family to the
    locus indirectly and cannot change the junction-driven ``Name``.

``TE_supporting_family_confidence``
    Fraction of informative supporting-mate votes assigned to their most
    supported family.

``TE_supporting_family_status``
    ``unique``, ``dominant``, ``ambiguous``, or ``unassigned``, using the same
    vote rules as the junction-family status.

``TE_family_concordance``
    Relationship between the junction and supporting primary families:
    ``concordant``, ``discordant``, ``junction_only``, ``supporting_only``, or
    ``unassigned``.

``TSD``
    Target-site duplication sequence (the genomic bases duplicated at the
    insertion point).  ``NA`` when no TSD is detectable.

``Note``
    Insertion category. The installed staged pipeline emits ``Non-reference``;
    ``Reference-Only`` / ``Shared`` come from reference/shared calling (planned
    ``find-reference`` subcommand).

``Left_junction_reads``
    Number of junction reads supporting the left (5′) end of the insertion.

``Right_junction_reads``
    Number of junction reads supporting the right (3′) end of the insertion.

``Left_support_reads``
    Number of paired-end reads whose mate is in the TE and whose read maps to
    the left flank.

``Right_support_reads``
    Paired-end support reads on the right flank.

Genotyping outputs
    The ``characterize`` subcommand writes genotyping results to
    ``<target>.<te_name>.all_nonref_insert.characTErized.gff`` and
    ``<target>.<te_name>.all_nonref_insert.characTErized.txt`` (the input
    non-reference table is unchanged).

Tab-delimited TXT format
------------------------

The ``.txt`` file has one row per insertion with the same fields as the GFF
``attributes`` column, plus the genomic coordinates, written as plain
tab-separated text for easy downstream processing with ``awk`` or pandas. The
family-evidence columns are appended so the established RelocaTE2-compatible
columns retain their positions.

read_repeat_name.txt
--------------------

A two-column tab-delimited file mapping each TE-containing read name to the
TE family it matched:

.. code-block:: text

   read_name<TAB>TE_family_name

This table is used by the insertion finder and the reference-insertion caller
to assign TE identity to each junction cluster.
