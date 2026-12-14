"""RelocaTE3 command-line interface (canonical implementation)."""

from __future__ import annotations

import argparse
import shlex
import re
import sys
import textwrap
from pathlib import Path

from RelocaTE3 import __author__, __entry_points__, __version__, logger
from RelocaTE3.aligners import BLAT_CHUNK_SEQS, GENOME_ALIGNERS, TE_ALIGNERS
from RelocaTE3.longread.cli import register_longread_commands


class CustomHelpFormatter(argparse.HelpFormatter):
    """HelpFormatter that have customized function for text filling, line splitting and default parameter showing."""

    def _fill_text(self, text, width, indent):
        text = [
            self._whitespace_matcher.sub(" ", line).strip()
            for line in text.split("\n\n")
            if line != ""
        ]
        return "\n\n".join([textwrap.fill(line, width) for line in text])

    def _split_lines(self, text, width):
        text = [
            self._whitespace_matcher.sub(" ", line).strip()
            for line in text.split("\n")
            if line != ""
        ]
        formatted_text = []
        for line in text:
            formatted_text.extend(textwrap.wrap(line, width))
        return formatted_text

    def _get_help_string(self, action):
        help = action.help
        pattern = r"\(default: .+\)"
        if re.search(pattern, action.help) is None and action.default not in [
            argparse.SUPPRESS,
            None,
            False,
        ]:
            defaulting_nargs = [argparse.OPTIONAL, argparse.ZERO_OR_MORE]
            if action.option_strings or action.nargs in defaulting_nargs:
                help += " (default: %(default)s)"
        return help


def _tsd_mode(value: str) -> str:
    """argparse type for ``--tsd``: only RelocaTE2's ``UNK`` mode is accepted."""
    from RelocaTE3.insertions import UNKNOWN_TSD_ONLY, require_unknown_tsd

    try:
        return require_unknown_tsd(value)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"invalid value {value!r}: {UNKNOWN_TSD_ONLY}"
        ) from None


def _add_common_args(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Add --verbose and --version flags shared by all subcommands."""
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Verbose mode for debug"
    )
    parser.add_argument("-V", "--version", action="version", version=__version__)
    return parser


def _menu_map(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'map' subcommand."""
    parser.add_argument(
        "-l",
        "--left",
        "--r1",
        required=True,
        metavar="R1",
        help="Left/R1 read file (FASTQ)",
    )
    parser.add_argument(
        "-r",
        "--right",
        "--r2",
        metavar="R2",
        help="Right/R2 read file for paired-end (FASTQ)",
    )
    parser.add_argument(
        "-T",
        "--te-library",
        required=True,
        dest="te_library",
        metavar="FASTA",
        help="Transposon library FASTA file",
    )
    parser.add_argument(
        "-n",
        "--name",
        required=True,
        help="Sample/individual name (used as output prefix)",
    )
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--threads", type=int, default=1, help="CPU threads for alignment"
    )
    parser.add_argument(
        "--te-aligner",
        "--aligner",
        dest="te_aligner",
        default="blat",
        choices=list(TE_ALIGNERS),
        help="Aligner for TE-library search (default: blat, matching RelocaTE2; "
        "--aligner is a deprecated alias)",
    )
    parser.add_argument(
        "--te-opts",
        dest="te_opts",
        default="",
        help=(
            "Extra options passed verbatim to the TE-search aligner, e.g. "
            '"-minIdentity=80" (blat) or "-B 4" (minimap2)'
        ),
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_map)
    return parser


def _menu_trim(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'trim' subcommand."""
    parser.add_argument(
        "-b",
        "--bam",
        nargs="+",
        required=True,
        metavar="BAM",
        help="BAM file(s) from TE library alignment (output of 'map')",
    )
    parser.add_argument(
        "-f",
        "--fastq",
        nargs="+",
        metavar="FASTQ",
        help="Original FASTQ file(s), in the same order as --bam. Restores "
        "original qualities before trimming; required for exact "
        "BLAT/RelocaTE2 parity",
    )
    parser.add_argument("-n", "--name", required=True, help="Sample/individual name")
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--min-match",
        type=int,
        default=10,
        dest="minimum_match_length",
        help="Minimum alignment match length to TE",
    )
    parser.add_argument(
        "--min-trimmed",
        type=int,
        default=10,
        dest="minimum_trimmed_length",
        help="Minimum trimmed flanking sequence length to retain",
    )
    parser.add_argument(
        "--mismatch",
        type=int,
        default=2,
        dest="mismatch_allowance",
        help="Allowed mismatches in TE alignment (default: 2, matching RelocaTE2)",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_trim)
    return parser


def _menu_run(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'run' subcommand (full pipeline)."""
    parser.add_argument(
        "-l",
        "--left",
        "--r1",
        required=True,
        metavar="R1",
        help="Left/R1 read file (FASTQ)",
    )
    parser.add_argument(
        "-r",
        "--right",
        "--r2",
        metavar="R2",
        help="Right/R2 read file for paired-end (FASTQ)",
    )
    parser.add_argument(
        "-T",
        "--te-library",
        required=True,
        dest="te_library",
        metavar="FASTA",
        help="Transposon library FASTA file",
    )
    parser.add_argument(
        "-n",
        "--name",
        required=True,
        help="Sample/individual name (used as output prefix)",
    )
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--threads", type=int, default=1, help="CPU threads for alignment"
    )
    parser.add_argument(
        "--te-aligner",
        "--aligner",
        dest="te_aligner",
        default="blat",
        choices=list(TE_ALIGNERS),
        help="Aligner for TE-library search (default: blat, matching RelocaTE2; "
        "--aligner is a deprecated alias)",
    )
    parser.add_argument(
        "--te-opts",
        dest="te_opts",
        default="",
        help=(
            "Extra options passed verbatim to the TE-search aligner, e.g. "
            '"-minIdentity=80" (blat) or "-B 4" (minimap2)'
        ),
    )
    parser.add_argument(
        "--min-match",
        type=int,
        default=10,
        dest="minimum_match_length",
        help="Minimum alignment match length to TE",
    )
    parser.add_argument(
        "--min-trimmed",
        type=int,
        default=10,
        dest="minimum_trimmed_length",
        help="Minimum trimmed flanking sequence length to retain",
    )
    parser.add_argument(
        "--mismatch",
        type=int,
        default=2,
        dest="mismatch_allowance",
        help="Allowed mismatches in TE alignment (default: 2, matching RelocaTE2)",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_run)
    return parser


# Read-file options of the scatter subcommands: run-all's -1/-2 and run's -l/-r.
def _add_scatter_reads(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-1",
        "-l",
        "--left",
        "--r1",
        required=True,
        dest="left",
        metavar="R1",
        help="Left/R1 read file (FASTQ, may be gzipped)",
    )
    parser.add_argument(
        "-2",
        "-r",
        "--right",
        "--r2",
        dest="right",
        metavar="R2",
        help="Right/R2 read file for paired-end (FASTQ, may be gzipped)",
    )


def _add_te_library(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-T",
        "--te-library",
        required=True,
        dest="te_library",
        metavar="FASTA",
        help="Transposon library FASTA file",
    )


def _add_threads(parser: argparse.ArgumentParser, help: str) -> None:
    parser.add_argument("--threads", type=int, default=1, help=help)


def _menu_te_split(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for 'te-split' (BLAT TE search, step 1 of 3)."""
    _add_scatter_reads(parser)
    parser.add_argument(
        "-n",
        "--name",
        required=True,
        help="Sample/individual name (used as output prefix)",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        default=".",
        help="Output directory; chunks and manifest.tsv go to <outdir>/<name>.te_chunks/",
    )
    parser.add_argument(
        "--chunk-reads",
        type=int,
        default=BLAT_CHUNK_SEQS,
        dest="chunk_reads",
        metavar="N",
        help="Reads per chunk (RelocaTE2's 200,000 by default). Outputs do not "
        "depend on it; smaller chunks mean more, shorter te-search-chunk jobs",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_te_split)
    return parser


def _menu_te_search_chunk(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for 'te-search-chunk' (BLAT TE search, step 2 of 3)."""
    _add_te_library(parser)
    parser.add_argument(
        "--manifest",
        required=True,
        metavar="TSV",
        help="manifest.tsv written by te-split (gives each chunk's mate)",
    )
    parser.add_argument(
        "--chunk",
        required=True,
        nargs="+",
        action="extend",
        dest="chunks",
        metavar="FASTA",
        help="Chunk FASTA(s) from te-split; may be repeated",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        default=".",
        help="Output directory for <chunk>.bam and <chunk>.bam.bai",
    )
    _add_threads(parser, "Chunks searched at once (BLAT is single-threaded)")
    parser.add_argument(
        "--te-opts",
        dest="te_opts",
        default="",
        help=(
            "Extra BLAT options, appended after RelocaTE2's -minScore=10 "
            '-tileSize=7, e.g. "-minIdentity=80"; as for run --te-opts'
        ),
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_te_search_chunk)
    return parser


def _menu_te_merge_trim(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for 'te-merge-trim' (BLAT TE search, step 3 of 3)."""
    _add_scatter_reads(parser)
    _add_te_library(parser)
    parser.add_argument(
        "-n",
        "--name",
        required=True,
        help="Sample/individual name (used as output prefix)",
    )
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--manifest",
        required=True,
        metavar="TSV",
        help="manifest.tsv written by te-split",
    )
    parser.add_argument(
        "--chunk-bams",
        required=True,
        nargs="+",
        action="extend",
        dest="chunk_bams",
        metavar="BAM",
        help="Every chunk BAM from te-search-chunk, any order (matched to the "
        "manifest by file name); may be repeated",
    )
    _add_threads(parser, "Threads for samtools merge")
    parser.add_argument(
        "--min-match",
        type=int,
        default=10,
        dest="minimum_match_length",
        help="Minimum alignment match length to TE",
    )
    parser.add_argument(
        "--min-trimmed",
        type=int,
        default=10,
        dest="minimum_trimmed_length",
        help="Minimum trimmed flanking sequence length to retain",
    )
    parser.add_argument(
        "--mismatch",
        type=int,
        default=2,
        dest="mismatch_allowance",
        help="Allowed mismatches in TE alignment (default: 2, matching RelocaTE2)",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_te_merge_trim)
    return parser


def _menu_characterize(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'characterize' subcommand."""
    parser.add_argument(
        "-s",
        "--sites-file",
        required=True,
        dest="sites_file",
        metavar="TXT",
        help="RelocaTE non-reference insertion table (e.g. SAMPLE.mping.all_nonref.txt)",
    )
    parser.add_argument(
        "-b",
        "--bam",
        nargs="+",
        required=True,
        metavar="BAM_OR_CRAM",
        dest="bam",
        help="BAM or CRAM file(s) of original reads aligned to the reference genome (before TE trimming)",
    )
    parser.add_argument(
        "-g",
        "--genome-fasta",
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA (required for CRAM input or --excision)",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        default=None,
        help="Output directory (default: directory of the sites file)",
    )
    parser.add_argument(
        "-x",
        "--excision",
        action="store_true",
        help="Also search for excision events that leave a footprint",
    )
    parser.add_argument(
        "--samtools", default="samtools", help="Path to samtools executable"
    )
    parser.add_argument(
        "--bcftools", default="bcftools", help="Path to bcftools executable"
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_characterize)
    return parser


def _menu_annotate_ref(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'annotate-ref' subcommand (step 0)."""
    parser.add_argument(
        "-T",
        "--te-library",
        required=True,
        dest="te_library",
        metavar="FASTA",
        help="Transposon library FASTA file",
    )
    parser.add_argument(
        "-g",
        "--genome-fasta",
        required=True,
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA file",
    )
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--threads", type=int, default=1, help="CPU threads for minimap2"
    )
    parser.add_argument(
        "--min-identity",
        type=float,
        default=0.8,
        dest="min_identity",
        help="Minimum alignment identity to keep an existing-TE copy",
    )
    parser.add_argument(
        "--min-coverage",
        type=float,
        default=0.8,
        dest="min_coverage",
        help="Minimum TE query coverage to keep an existing-TE copy",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_annotate_ref)
    return parser


def _add_pipeline_tuning_args(parser: argparse.ArgumentParser) -> None:
    """Per-stage tuning flags shared by ``run-all`` and ``run-batch``.

    Kept in one place so a batch run cannot drift from a single-sample run:
    the two commands must expose exactly the same knobs, or "reproduce this
    with run-all" stops being true.
    """
    te = parser.add_argument_group("TE-library search (steps 2-3)")
    te.add_argument(
        "--te-aligner",
        dest="te_aligner",
        default="blat",
        choices=["minimap2", "bwa", "bwamem2", "bwaaln", "bowtie2", "blat"],
        help="Aligner for TE-library search (default: blat, matching RelocaTE2)",
    )
    te.add_argument(
        "--te-opts",
        dest="te_opts",
        default="",
        help="Extra options passed verbatim to the TE-search aligner. Values "
        'start with "-", so the --te-opts=VALUE form is required',
    )
    te.add_argument(
        "--min-match",
        type=int,
        default=10,
        dest="minimum_match_length",
        help="Minimum alignment match length to TE",
    )
    te.add_argument(
        "--min-trimmed",
        type=int,
        default=10,
        dest="minimum_trimmed_length",
        help="Minimum trimmed flanking sequence length to retain",
    )
    te.add_argument(
        "--mismatch",
        type=int,
        default=2,
        dest="mismatch_allowance",
        help="Allowed mismatches, TE alignment and read/genome comparison "
        "(default: 2, matching RelocaTE2's --mismatch and --mismatch_junction)",
    )

    gen = parser.add_argument_group("Genome placement (step 4)")
    gen.add_argument(
        "--genome-aligner",
        dest="genome_aligner",
        default="bwaaln",
        choices=["minimap2", "bwa", "bwamem2", "bwaaln", "bowtie2"],
        help="Aligner for genome re-alignment (default: bwaaln, matching "
        "RelocaTE2; blat is not supported here)",
    )
    gen.add_argument(
        "--genome-opts",
        dest="genome_opts",
        default="",
        help="Extra options passed verbatim to the genome aligner "
        "(use the --genome-opts=VALUE form)",
    )

    call = parser.add_argument_group("Insertion calling (step 5)")
    call.add_argument(
        "--tsd",
        default="UNK",
        type=_tsd_mode,
        help="TSD mode; only UNK is supported: each TSD is inferred from the reads "
        "and reported per insertion, as RelocaTE2 does (relocaTE2.py:346)",
    )
    call.add_argument(
        "-c", "--target", default="ALL", help="Chromosome to analyze, or ALL"
    )
    call.add_argument(
        "--te-name",
        dest="te_name",
        default="repeat",
        help="TE label used in output filenames",
    )
    call.add_argument(
        "-s",
        "--size",
        type=int,
        default=500,
        dest="insert_size",
        help="Library insert size for mate-pair-only insertions "
        "(default: 500, matching RelocaTE2)",
    )
    call.add_argument(
        "--distance",
        type=int,
        default=3,
        dest="distance",
        help="Reference-TE boundary window for dropping one-sided calls "
        "(default: 3, matching RelocaTE2)",
    )
    call.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        dest="min_mapq",
        help="Minimum MAPQ for a read to be admitted as evidence "
        "(default: 0 = no MAPQ gate, matching RelocaTE2, which marks "
        "low-MAPQ reads instead of dropping them)",
    )
    call.add_argument(
        "--require-both-junctions",
        action=argparse.BooleanOptionalAction,
        default=True,
        dest="require_both_junctions",
        help="Require junction reads on BOTH sides of an insertion (default: on). Use --no-require-both-junctions to also emit single-sided calls, which raises sensitivity but costs precision sharply on multi-family TE libraries",
    )

    ref = parser.add_argument_group("Reference TEs (steps 0/6)")
    ref.add_argument(
        "--repeatmasker",
        metavar="OUT",
        default=None,
        help="Reference TE annotation. Short reads: RepeatMasker .out; filters "
        "novel calls that land on a known reference TE, and additionally emits "
        "all_ref_insert.{gff,txt}. Long reads: RepeatMasker .out, GFF3 or BED; "
        "enables lr-absence and the ref_te_boundary filter",
    )

    gt = parser.add_argument_group("Genotyping (step 7)")
    gt.add_argument(
        "--genotype",
        action="store_true",
        help="Classify each insertion as homozygous/heterozygous/somatic. Aligns "
        "the original reads to the genome unless --genotype-bam is given",
    )
    gt.add_argument(
        "--genotype-bam",
        dest="genotype_bam",
        default=None,
        metavar="BAM",
        help="Existing BAM/CRAM of the original reads aligned to the genome, "
        "reused for genotyping instead of realigning (implies --genotype)",
    )
    gt.add_argument(
        "-x",
        "--excision",
        action="store_true",
        help="Also search for excision events that leave a footprint",
    )
    gt.add_argument(
        "--bcftools", default="bcftools", help="Path to bcftools executable"
    )


class _LeftReadsAction(argparse.Action):
    """Store ``run-all -1``: the first FASTQ in ``left``, all in ``reads``.

    ``left`` stays a string, as before; long reads take several FASTQs,
    short reads one.
    """

    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, "left", values[0])
        setattr(namespace, "reads", list(values))


def _add_long_read_args(
    parser: argparse.ArgumentParser, *, single_sample: bool
) -> None:
    """``--read-type`` and the long-read-only options of run-all/run-batch.

    A long-read type runs lr-align ... lr-export (+ lr-absence with
    ``--repeatmasker``) instead of the short-read steps; see
    :mod:`RelocaTE3.longread.run`.
    """
    from RelocaTE3.longread.consensus import ENGINES
    from RelocaTE3.samples import READ_TYPES

    lr = parser.add_argument_group(
        "Read type and long reads (--read-type ont, ont-hq, hifi or clr)"
    )
    lr.add_argument(
        "--read-type",
        dest="read_type",
        choices=READ_TYPES,
        default="short",
        help="Read type: short (the short-read pipeline) or a long-read type, "
        "which runs the long-read stages lr-align ... lr-export (lr-absence "
        "too with --repeatmasker). Options of the other read type are refused"
        + ("" if single_sample else "; a sheet's read_type column wins per row"),
    )
    if single_sample:
        lr.add_argument(
            "--bam",
            default=None,
            metavar="BAM",
            help="Long reads only: an existing coordinate-sorted, indexed "
            "BAM/CRAM of the reads on --genome-fasta, linked instead of "
            "aligning -1 (give one of -1 and --bam)",
        )
    lr.add_argument(
        "--family-map",
        dest="family_map",
        default=None,
        metavar="TSV",
        help="Long reads only: annotation-name -> TE-library-family map for "
        "the --repeatmasker annotation (lr-place, lr-absence, lr-export)",
    )
    lr.add_argument(
        "--consensus-engine",
        dest="consensus_engine",
        choices=ENGINES,
        default="auto",
        help="Long reads only: consensus engine of lr-place",
    )
    lr.add_argument(
        "--min-depth",
        dest="min_depth",
        type=int,
        default=None,
        help="Long reads only: minimum reads at a site to genotype it "
        "(lr-genotype, lr-absence; default: theirs, 5)",
    )
    lr.add_argument(
        "--shared-read-window",
        dest="shared_read_window",
        type=int,
        default=500_000,
        help="Long reads only: lr-call filters a call (shared_reads) whose "
        "reads stronger calls on another sequence or more than this many bp "
        "away hold (0: off)",
    )


def _menu_run_all(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'run-all' subcommand (whole pipeline, one command)."""
    parser.add_argument(
        "-1",
        "--left",
        "--r1",
        nargs="+",
        action=_LeftReadsAction,
        dest="left",
        metavar="R1",
        help="Left/R1 read file (FASTQ, may be gzipped); required for "
        "--read-type short, which takes one file. A long-read type takes one "
        "or more FASTQs here (or --bam)",
    )
    parser.add_argument(
        "-2",
        "--right",
        "--r2",
        dest="right",
        metavar="R2",
        help="Right/R2 read file for paired-end (FASTQ, may be gzipped)",
    )
    parser.add_argument(
        "-T",
        "--te-library",
        required=True,
        dest="te_library",
        metavar="FASTA",
        help="Transposon library FASTA file",
    )
    parser.add_argument(
        "-g",
        "--genome-fasta",
        required=True,
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA file (indexed automatically if needed)",
    )
    parser.add_argument("-n", "--name", required=True, help="Sample/individual name")
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--threads", type=int, default=1, help="CPU threads for alignment"
    )

    _add_pipeline_tuning_args(parser)
    _add_long_read_args(parser, single_sample=True)
    _add_common_args(parser)
    parser.set_defaults(func=cmd_run_all, reads=None)
    return parser


def _menu_run_batch(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'run-batch' subcommand (many samples, one command)."""
    source = parser.add_argument_group("Sample source (give exactly one)")
    source.add_argument(
        "--samples",
        metavar="SHEET",
        help="CSV/TSV sample sheet with columns sample_id,r1_fq[,r2_fq] and "
        "optional per-row te_library / reference_genome / repeatmasker / "
        "read_type overrides (an empty read_type means --read-type)",
    )
    source.add_argument(
        "--fq-dir",
        dest="fq_dir",
        metavar="DIR",
        help="Directory of paired FASTQs to discover (RelocaTE2's --fq_dir). "
        "Pairs <sample>_R1/_R2 and <sample>_1/_2",
    )
    parser.add_argument(
        "-T",
        "--te-library",
        required=True,
        dest="te_library",
        metavar="FASTA",
        help="Transposon library FASTA (per-row te_library in the sheet wins)",
    )
    parser.add_argument(
        "-g",
        "--genome-fasta",
        required=True,
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA (per-row reference_genome in the sheet wins)",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        default=".",
        help="Root output directory; each sample writes to <outdir>/<sample>",
    )
    parser.add_argument("--threads", type=int, default=1, help="CPU threads per sample")
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Samples to process concurrently (each still uses --threads)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run samples that already have a results table (a long-read "
        "sample reruns every stage)",
    )
    parser.add_argument(
        "--keep-going",
        action="store_true",
        dest="keep_going",
        help="Continue after a sample fails instead of stopping at the first one",
    )
    _add_pipeline_tuning_args(parser)
    _add_long_read_args(parser, single_sample=False)
    _add_common_args(parser)
    parser.set_defaults(func=cmd_run_batch)
    return parser


def _menu_cohort(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'cohort' subcommand (combine per-sample tables)."""
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        nargs="+",
        action="extend",
        dest="inputs",
        metavar="TABLE",
        help="Per-sample *.all_nonref_insert.characTErized.txt tables, as PATH "
        "(sample name read from the strain column) or NAME=PATH (required for a "
        "header-only table). Repeatable; order does not matter",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        required=True,
        help="Output directory for cohort.characTErized.txt, "
        "cohort.genotype_matrix.tsv and cohort.summary_mqc.tsv",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_cohort)
    return parser


def _menu_sample_stats(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'sample-stats' subcommand (per-sample report counts)."""
    parser.add_argument(
        "-d",
        "--sample-dir",
        required=True,
        dest="sample_dir",
        help="The sample's output directory, in run-all layout (te_containing/, "
        "flanking/, results/)",
    )
    parser.add_argument("-n", "--name", required=True, help="Sample name")
    parser.add_argument(
        "-c", "--target", default="ALL", help="--target of the run (names the tables)"
    )
    parser.add_argument(
        "--te-name",
        default="repeat",
        dest="te_name",
        help="--te-name of the run (names the tables)",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output file, conventionally <name>.stats_mqc.tsv",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_sample_stats)
    return parser


def _menu_find_reference(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'find-reference' subcommand (steps 0/6)."""
    parser.add_argument(
        "-b",
        "--bam",
        required=True,
        help="Sorted BAM of flanking reads aligned to the genome (output of align-genome)",
    )
    parser.add_argument(
        "-R",
        "--read-repeat",
        required=True,
        dest="read_repeat",
        metavar="TXT",
        help="read_repeat_name table from the trim step (read -> TE mapping)",
    )
    parser.add_argument(
        "--repeatmasker",
        required=True,
        metavar="OUT",
        help="RepeatMasker .out annotation of reference TE copies",
    )
    parser.add_argument("-n", "--name", required=True, help="Sample/experiment name")
    parser.add_argument(
        "-o", "--outdir", default=".", help="Output directory (writes results/ subdir)"
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_find_reference)
    return parser


def _menu_index_genome(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'index-genome' subcommand (step 1)."""
    parser.add_argument(
        "-g",
        "--genome-fasta",
        required=True,
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA file",
    )
    parser.add_argument(
        "--genome-aligner",
        dest="genome_aligner",
        default="bwaaln",
        choices=list(GENOME_ALIGNERS),
        help="Aligner whose genome index to build, as later used by align-genome "
        "(default: bwaaln, matching RelocaTE2; blat is not supported here)",
    )
    parser.add_argument(
        "--force", action="store_true", help="Recreate indexes even if present"
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_index_genome)
    return parser


def _menu_align_reads(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'align-reads' subcommand (genotyping alignment)."""
    parser.add_argument(
        "-1",
        "--left",
        "--r1",
        required=True,
        dest="left",
        metavar="R1",
        help="Original left/R1 read file (FASTQ, may be gzipped)",
    )
    parser.add_argument(
        "-2",
        "--right",
        "--r2",
        dest="right",
        metavar="R2",
        help="Original right/R2 read file for paired-end (FASTQ, may be gzipped)",
    )
    parser.add_argument(
        "-g",
        "--genome-fasta",
        required=True,
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA file",
    )
    parser.add_argument(
        "-n", "--name", required=True, help="Sample/individual name (output prefix)"
    )
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "--threads", type=int, default=1, help="CPU threads for alignment"
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_align_reads)
    return parser


def _menu_align_genome(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'align-genome' subcommand (step 4)."""
    parser.add_argument(
        "-g",
        "--genome-fasta",
        required=True,
        dest="genome_fasta",
        metavar="FASTA",
        help="Reference genome FASTA file",
    )
    parser.add_argument(
        "-f",
        "--fastq",
        nargs="+",
        required=True,
        metavar="FASTQ",
        dest="fastq",
        help="Trimmed flanking-read FASTQ file(s) from the trim step",
    )
    parser.add_argument(
        "-n", "--name", required=True, help="Sample/individual name (output prefix)"
    )
    parser.add_argument("-o", "--outdir", default=".", help="Output directory")
    parser.add_argument(
        "-1",
        "--left",
        "--r1",
        default=None,
        metavar="R1",
        help="Original left/R1 reads (FASTQ). When given (with --right), junction "
        "flanks are aligned paired with their genomic mate so ambiguous flanks are "
        "anchored to the true insertion, and original junction reads are aligned "
        "for false-junction filtering (reads te_hit_names from --outdir).",
    )
    parser.add_argument(
        "-2",
        "--right",
        "--r2",
        default=None,
        metavar="R2",
        help="Original right/R2 reads (FASTQ), the mate file for --left.",
    )
    parser.add_argument(
        "--paired",
        action="store_true",
        help="Align the first two FASTQs as a read pair (legacy; prefer -1/-2 for "
        "mate-anchored flank alignment)",
    )
    parser.add_argument(
        "--genome-aligner",
        dest="genome_aligner",
        default="bwaaln",
        choices=list(GENOME_ALIGNERS),
        help="Aligner for genome re-alignment (default: bwaaln, matching "
        "RelocaTE2; blat is not supported here)",
    )
    parser.add_argument(
        "--genome-opts",
        dest="genome_opts",
        default="",
        help=(
            "Extra options passed verbatim to the genome aligner, e.g. "
            '"-n 0.10" (bwa aln edit-distance budget)'
        ),
    )
    parser.add_argument(
        "--threads", type=int, default=1, help="CPU threads for alignment"
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_align_genome)
    return parser


def _menu_find_insertions(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Arguments for the 'find-insertions' subcommand (step 5)."""
    parser.add_argument(
        "-b",
        "--bam",
        required=True,
        metavar="BAM",
        help="Sorted BAM of flanking reads aligned to the genome (output of align-genome)",
    )
    parser.add_argument(
        "-R",
        "--read-repeat",
        required=True,
        dest="read_repeat",
        metavar="TXT",
        help="read_repeat_name table from the trim step (read -> TE mapping)",
    )
    parser.add_argument(
        "--tsd",
        default="UNK",
        type=_tsd_mode,
        help="TSD mode; only UNK is supported: each TSD is inferred from the reads "
        "and reported per insertion, as RelocaTE2 does (relocaTE2.py:346)",
    )
    parser.add_argument(
        "-c", "--target", default="ALL", help="Chromosome to analyze, or ALL"
    )
    parser.add_argument("-n", "--name", required=True, help="Sample/experiment name")
    parser.add_argument(
        "-o", "--outdir", default=".", help="Output directory (writes results/ subdir)"
    )
    parser.add_argument(
        "--te-name",
        default="repeat",
        dest="te_name",
        help="TE label used in output filenames",
    )
    parser.add_argument(
        "--reference-ins",
        dest="reference_ins",
        metavar="FILE",
        help="Existing-TE RepeatMasker .out or BED to skip reference insertions",
    )
    parser.add_argument(
        "--mismatch",
        type=int,
        default=2,
        dest="mismatch_allow",
        help="Allowed read/genome mismatches, excluding indels "
        "(default: 2, matching RelocaTE2's --mismatch_junction)",
    )
    parser.add_argument(
        "-s",
        "--size",
        type=int,
        default=500,
        dest="insert_size",
        help="Sequencing library insert size, used to span insertions supported "
        "by mate pairs alone (default: 500, matching RelocaTE2's -s/--size)",
    )
    parser.add_argument(
        "--fullreads-bam",
        dest="fullreads_bam",
        default=None,
        metavar="BAM",
        help="BAM of the original untrimmed reads aligned to the genome. Enables "
        "RelocaTE2's false-junction filter: a call whose junction reads map "
        "straight through the breakpoint is dropped",
    )
    parser.add_argument(
        "--distance",
        type=int,
        default=3,
        dest="distance",
        help="Reference-TE boundary window for dropping one-sided calls "
        "(default: 3, matching RelocaTE2's clean_false_positive -d)",
    )
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        dest="min_mapq",
        help="Minimum MAPQ for a read to be admitted as evidence "
        "(default: 0 = no MAPQ gate, matching RelocaTE2, which marks "
        "low-MAPQ reads instead of dropping them)",
    )
    parser.add_argument(
        "--require-both-junctions",
        action=argparse.BooleanOptionalAction,
        default=True,
        dest="require_both_junctions",
        help="Require junction reads on BOTH sides of an insertion (default: on). Use --no-require-both-junctions to also emit single-sided calls, which raises sensitivity but costs precision sharply on multi-family TE libraries",
    )
    _add_common_args(parser)
    parser.set_defaults(func=cmd_find_insertions)
    return parser


# ---------------------------------------------------------------------------
# Command handlers
# ---------------------------------------------------------------------------


def cmd_map(args: argparse.Namespace) -> int:
    """Align reads to TE library and write BAM files."""
    from RelocaTE3.ReadLibrary import ReadLibrary

    fileset = [args.left] + ([args.right] if args.right else [])
    reads = ReadLibrary(fileset, args.name)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    from RelocaTE3.aligners import get_aligner

    backend = get_aligner(
        args.te_aligner,
        args.threads,
        te_opts=split_aligner_opts(getattr(args, "te_opts", "")),
    )
    backend.index(args.te_library)
    bamfiles = backend.map_te_library(reads, args.te_library, out)
    logger.info("%d BAM file(s) written to %s", len(bamfiles), args.outdir)
    return 0


def cmd_trim(args: argparse.Namespace) -> int:
    """Trim TE sequence from TE-library BAM reads and emit junction-named flanking FASTQs."""
    from RelocaTE3.librelocate import RelocaTE

    bam_paths = [Path(b) for b in args.bam]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    relocate = RelocaTE(verbose=int(args.verbose))
    directions = relocate._bam_directions(bam_paths)
    flank_written = relocate.write_trimmed_reads(
        args.name,
        list(zip(directions, bam_paths)),
        out,
        source_fastqs=args.fastq,
        minimum_match_length=args.minimum_match_length,
        minimum_trimmed_length=args.minimum_trimmed_length,
        mismatch_allowance=args.mismatch_allowance,
    )
    logger.info("Wrote %d flanking read(s) to %s", flank_written, out / "flanking")
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    """Identify TE-containing reads and generate flanking reads (map + trim).

    Maps reads to the TE library then trims the TE-matching portion. This is
    steps 2-3 (TE-read identification and flank generation), not the complete
    insertion-calling pipeline.
    """
    from RelocaTE3.librelocate import RelocaTE
    from RelocaTE3.ReadLibrary import ReadLibrary

    fileset = [args.left] + ([args.right] if args.right else [])
    reads = ReadLibrary(fileset, args.name)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    relocate = RelocaTE(
        TElib=args.te_library, threads=args.threads, verbose=int(args.verbose)
    )
    n = relocate.identify_TE_reads(
        reads,
        out,
        te_aligner=args.te_aligner,
        te_opts=split_aligner_opts(getattr(args, "te_opts", "")),
        len_cut_match=args.minimum_match_length,
        len_cut_trim=args.minimum_trimmed_length,
        mismatch_allowance=args.mismatch_allowance,
    )
    logger.info("%d read(s) written", n)
    return 0


def cmd_te_split(args: argparse.Namespace) -> int:
    """BLAT TE search step 1: split the reads into chunk FASTAs plus a manifest."""
    from RelocaTE3 import te_scatter

    fileset = [args.left] + ([args.right] if args.right else [])
    manifest = te_scatter.split_reads(fileset, args.name, args.outdir, args.chunk_reads)
    logger.info("Chunk manifest: %s", manifest)
    return 0


def cmd_te_search_chunk(args: argparse.Namespace) -> int:
    """BLAT TE search step 2: search chunk FASTAs into chunk BAMs."""
    from RelocaTE3 import te_scatter

    bams = te_scatter.search_chunks(
        args.te_library,
        args.manifest,
        args.chunks,
        args.outdir,
        te_opts=split_aligner_opts(args.te_opts),
        threads=args.threads,
    )
    logger.info("%d chunk BAM(s) written to %s", len(bams), args.outdir)
    return 0


def cmd_te_merge_trim(args: argparse.Namespace) -> int:
    """BLAT TE search step 3: merge the chunk BAMs and trim; run's outputs."""
    from RelocaTE3 import te_scatter
    from RelocaTE3.librelocate import merge_trim

    fileset = [args.left] + ([args.right] if args.right else [])
    sides = te_scatter.sides_from_manifest(
        te_scatter.read_manifest(args.manifest), args.chunk_bams, fileset
    )
    n = merge_trim(
        args.name,
        sides,
        Path(args.outdir),
        args.te_library,
        threads=args.threads,
        minimum_match_length=args.minimum_match_length,
        minimum_trimmed_length=args.minimum_trimmed_length,
        mismatch_allowance=args.mismatch_allowance,
    )
    logger.info("%d read(s) written", n)
    return 0


def cmd_characterize(args: argparse.Namespace) -> int:
    """Characterize insertion sites as homozygous, heterozygous, somatic or excised."""
    from RelocaTE3.characterize import Characterizer

    characterizer = Characterizer(
        samtools=args.samtools, bcftools=args.bcftools, verbose=int(args.verbose)
    )
    bam_paths = [Path(b) for b in args.bam]
    txt_path, gff_path = characterizer.characterize(
        sites_file=Path(args.sites_file),
        bam_files=bam_paths,
        genome_fasta=Path(args.genome_fasta) if args.genome_fasta else None,
        outdir=Path(args.outdir) if args.outdir else None,
        excision=args.excision,
    )
    logger.info("Characterization written to %s and %s", txt_path, gff_path)
    return 0


def cmd_annotate_ref(args: argparse.Namespace) -> int:
    """Annotate existing/reference TE copies in the genome with minimap2 (step 0)."""
    from RelocaTE3.reference_te import ReferenceTEAnnotator

    annotator = ReferenceTEAnnotator(threads=args.threads, verbose=int(args.verbose))
    bed = annotator.annotate_minimap(
        te_library=Path(args.te_library),
        genome_fasta=Path(args.genome_fasta),
        outdir=Path(args.outdir),
        min_identity=args.min_identity,
        min_coverage=args.min_coverage,
    )
    logger.info("Existing-TE annotation written to %s", bed)
    return 0


# run-all options by read type (argparse dests). Every run-all option is in
# exactly one set (tests/run_all_read_type_test.py). A value other than the
# option's default counts as given; an option of the other read type is
# refused before any work (proposal decision 6). An option given at its
# default value (e.g. --mismatch 2, --consensus-engine auto) cannot be told
# from one not given, so it is accepted with either read type.
SHARED_DESTS = frozenset({
    "left", "te_library", "genome_fasta", "name", "outdir", "threads",
    "target", "te_name", "repeatmasker", "read_type",
})  # fmt: skip
SHORT_ONLY_DESTS = frozenset({
    "right", "te_aligner", "te_opts", "minimum_match_length",
    "minimum_trimmed_length", "mismatch_allowance", "genome_aligner",
    "genome_opts", "tsd", "insert_size", "distance", "min_mapq",
    "require_both_junctions", "genotype", "genotype_bam", "excision",
    "bcftools",
})  # fmt: skip
LONG_ONLY_DESTS = frozenset({
    "bam", "family_map", "consensus_engine", "min_depth", "shared_read_window",
})  # fmt: skip


def _option_defaults(menu) -> dict[str, tuple[object, str]]:
    """``dest -> (default, "-x/--long")`` for the options of one subcommand."""
    parser = argparse.ArgumentParser(add_help=False)
    menu(parser)
    return {
        a.dest: (a.default, "/".join(a.option_strings))
        for a in parser._actions
        if a.option_strings
    }


def _given(args: argparse.Namespace, dests, defaults) -> list[str]:
    """Return the options in ``dests`` not at their default, in parser order."""
    return [
        flags
        for dest, (default, flags) in defaults.items()
        if dest in dests and getattr(args, dest, default) != default
    ]


def _refuse_other_read_type(
    read_type: str, short: list[str], long_: list[str], where: str | None = None
) -> None:
    """Refuse the given options of the other read type.

    ``where`` names the long read type(s) in the message (default
    ``--read-type <read_type>``; run-batch passes its rows' read types).
    """
    if read_type != "short" and short:
        raise ValueError(
            f"short-read options are not used with "
            f"{where or f'--read-type {read_type}'}: {', '.join(short)}"
        )
    if read_type == "short" and long_:
        raise ValueError(
            "long-read options need a long-read --read-type (ont, ont-hq, hifi, "
            f"clr), not --read-type short: {', '.join(long_)}"
        )


def _check_run_all_read_type(args: argparse.Namespace) -> None:
    """Refuse options of the other read type and check the read inputs."""
    read_type = getattr(args, "read_type", "short")
    defaults = _option_defaults(_menu_run_all)
    _refuse_other_read_type(
        read_type,
        _given(args, SHORT_ONLY_DESTS, defaults),
        _given(args, LONG_ONLY_DESTS, defaults),
    )
    reads = getattr(args, "reads", None)
    if read_type == "short":
        if not args.left:
            raise ValueError("run-all: -1/--left is required for --read-type short")
        if reads is not None and len(reads) > 1:
            raise ValueError(
                "run-all: --read-type short takes one -1/--left FASTQ "
                f"(got {len(reads)}); give the mate with -2/--right"
            )
        return
    have_reads = bool(reads or args.left)
    if have_reads == bool(getattr(args, "bam", None)):
        raise ValueError(
            f"run-all --read-type {read_type}: give -1/--left FASTQ(s) or --bam"
            + (", not both" if have_reads else "")
        )
    if getattr(args, "family_map", None) and not args.repeatmasker:
        raise ValueError("run-all: --family-map needs --repeatmasker")
    _check_long_read_options(args)


def _check_long_read_options(args: argparse.Namespace) -> None:
    """Check the long-read option values before any stage runs.

    ``--min-depth`` at least 1; ``--shared-read-window`` at least 0;
    ``--family-map`` and ``--bam`` exist; the ``--bam`` has its index next
    to it (as lr-align requires).
    """
    min_depth = getattr(args, "min_depth", None)
    if min_depth is not None and min_depth < 1:
        raise ValueError(f"--min-depth must be at least 1, got {min_depth}")
    window = getattr(args, "shared_read_window", 0)
    if window < 0:
        raise ValueError(f"--shared-read-window must be at least 0, got {window}")
    family_map = getattr(args, "family_map", None)
    if family_map and not Path(family_map).is_file():
        raise ValueError(f"--family-map not found: {family_map}")
    bam = getattr(args, "bam", None)
    if bam:
        from RelocaTE3.longread.align import find_index

        if not Path(bam).is_file():
            raise ValueError(f"--bam not found: {bam}")
        if find_index(Path(bam)) is None:
            raise ValueError(
                f"--bam {bam} has no index next to it (.bai or .csi for a BAM, "
                ".crai for a CRAM); run samtools index"
            )


def cmd_run_all(args: argparse.Namespace) -> int:
    """Run the whole pipeline for one sample with a single command.

    ``--read-type`` other than ``short`` runs the long-read stages instead
    (:func:`RelocaTE3.longread.run.run_long_read_sample`); options of the
    other read type are refused before any work.

    This is deliberately a thin orchestrator over the *same* ``cmd_*`` handlers
    the staged workflow uses (``index-genome`` -> ``run`` -> ``align-genome`` ->
    ``find-insertions`` -> optionally ``find-reference``, ``align-reads`` and
    ``characterize``),
    rather than a second implementation.

    That matters: RelocaTE3 has two non-equivalent insertion callers -- the
    CLI's ``InsertionFinder`` (the path validated against RelocaTE2 on the
    benchmark) and ``pipeline.run_sample``'s module-level ``find_insertions``.
    Wrapping the latter would give a one-command mode that quietly produces
    different numbers from the documented workflow, so we compose the former.
    """
    _check_run_all_read_type(args)
    if getattr(args, "read_type", "short") != "short":
        from RelocaTE3.longread import run as lr_run

        return lr_run.run_long_read_sample(args)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    verbose = args.verbose

    def _step(label, handler, /, **kwargs):
        # positional-only: the steps below pass name=/outdir=/bam= through as
        # kwargs, which would otherwise collide with these parameter names.
        logger.info("run-all: %s", label)
        rc = handler(argparse.Namespace(verbose=verbose, **kwargs))
        if rc != 0:
            raise RuntimeError(f"run-all: step '{label}' failed with exit code {rc}")

    # Step 1 -- index the genome. Always delegated: every index it builds
    # (faidx, minimap2 .mmi, the genome aligner's own index) is skipped when
    # already present, and .fai/.mmi alone do not imply the aligner's index.
    _step(
        "index-genome",
        cmd_index_genome,
        genome_fasta=args.genome_fasta,
        genome_aligner=args.genome_aligner,
        force=False,
    )

    # Steps 2-3 -- TE-library search and trimming.
    _step(
        "run",
        cmd_run,
        left=args.left,
        right=args.right,
        te_library=args.te_library,
        name=args.name,
        outdir=str(outdir),
        threads=args.threads,
        te_aligner=args.te_aligner,
        te_opts=args.te_opts,
        minimum_match_length=args.minimum_match_length,
        minimum_trimmed_length=args.minimum_trimmed_length,
        mismatch_allowance=args.mismatch_allowance,
    )

    read_repeat = outdir / "te_containing" / f"{args.name}.read_repeat_name.txt"
    if not read_repeat.is_file() or read_repeat.stat().st_size == 0:
        raise RuntimeError(
            f"run-all: no TE-containing reads were found (missing/empty {read_repeat}). "
            "Check that the TE library matches the reads."
        )

    flanking = sorted(
        str(p) for p in (outdir / "flanking").glob(f"{args.name}.*.flankingReads.fq")
    )
    if not flanking:
        raise RuntimeError(
            f"run-all: no flanking FASTQs were produced under {outdir / 'flanking'}"
        )

    # Step 4 -- place flanks on the genome. Passing the original reads enables
    # mate-anchored alignment, which is what recovers ambiguous short flanks.
    _step(
        "align-genome",
        cmd_align_genome,
        genome_fasta=args.genome_fasta,
        fastq=flanking,
        name=args.name,
        outdir=str(outdir),
        left=args.left,
        right=args.right,
        paired=False,
        genome_aligner=args.genome_aligner,
        genome_opts=args.genome_opts,
        threads=args.threads,
    )

    genome_bam = _find_genome_bam(outdir, args.name)
    junction_fullreads_bam = outdir / "genome_aln" / f"{args.name}.fullreads.genome.bam"

    # Step 5 -- cluster junctions into non-reference insertion calls.
    _step(
        "find-insertions",
        cmd_find_insertions,
        bam=str(genome_bam),
        read_repeat=str(read_repeat),
        tsd=args.tsd,
        target=args.target,
        name=args.name,
        outdir=str(outdir),
        te_name=args.te_name,
        reference_ins=args.repeatmasker,
        # align-genome writes a junction-only BAM with original sequences and
        # qualities using the same genome aligner. This mirrors RelocaTE2's
        # false-junction evidence; the all-read genotyping BAM is a separate
        # artifact with different membership semantics.
        fullreads_bam=(
            str(junction_fullreads_bam) if junction_fullreads_bam.is_file() else None
        ),
        mismatch_allow=args.mismatch_allowance,
        min_mapq=args.min_mapq,
        require_both_junctions=args.require_both_junctions,
        insert_size=args.insert_size,
        distance=args.distance,
    )

    # Steps 0/6 -- reference/shared calls (RelocaTE2's all_ref_insert.*).
    if args.repeatmasker:
        _step(
            "find-reference",
            cmd_find_reference,
            bam=str(genome_bam),
            read_repeat=str(read_repeat),
            repeatmasker=args.repeatmasker,
            name=args.name,
            outdir=str(outdir),
        )

    # Step 7 -- zygosity, which needs the ORIGINAL (untrimmed) reads on the
    # genome. Build that BAM unless the user supplied one.
    if args.genotype or args.genotype_bam:
        sites = (
            outdir / "results" / f"{args.target}.{args.te_name}.all_nonref_insert.txt"
        )
        if not sites.is_file():
            raise RuntimeError(f"run-all: expected insertion table not found: {sites}")

        genotype_bam = args.genotype_bam
        if not genotype_bam:
            _step(
                "align-reads",
                cmd_align_reads,
                left=args.left,
                right=args.right,
                genome_fasta=args.genome_fasta,
                name=args.name,
                outdir=str(outdir),
                threads=args.threads,
            )
            genotype_bam = str(_reads_genome_bam(outdir, args.name))

        _step(
            "characterize",
            cmd_characterize,
            sites_file=str(sites),
            bam=[genotype_bam],
            genome_fasta=args.genome_fasta,
            outdir=str(outdir / "results"),
            excision=args.excision,
            samtools="samtools",
            bcftools=args.bcftools,
        )

    logger.info("run-all: complete; results under %s", outdir / "results")
    return 0


def cmd_run_batch(args: argparse.Namespace) -> int:
    """Run the pipeline for every sample in a sheet or a FASTQ directory.

    Each sample goes through :func:`cmd_run_all` into its own ``<outdir>/<name>``
    subdirectory, so a batch is exactly N single-sample runs and reproducing one
    of them by hand is a matter of copying the logged command.
    """
    from concurrent.futures import ThreadPoolExecutor

    from RelocaTE3.samples import discover_fastq_dir, read_sample_sheet

    if bool(args.samples) == bool(args.fq_dir):
        raise ValueError("give exactly one of --samples or --fq-dir")
    if args.fq_dir and args.read_type != "short":
        raise ValueError(
            f"run-batch --read-type {args.read_type}: --fq-dir finds paired "
            "short reads; use --samples (a read_type column per row)"
        )

    samples = (
        read_sample_sheet(args.samples)
        if args.samples
        else discover_fastq_dir(args.fq_dir)
    )

    def _read_type(sample) -> str:
        return sample.read_type or args.read_type

    def _is_long(sample) -> bool:
        return _read_type(sample) != "short"

    for sample in samples:
        if _is_long(sample) and sample.r2:
            raise ValueError(
                f"sample '{sample.name}': r2_fq given, but read type "
                f"{_read_type(sample)} takes its long reads in r1_fq only"
            )

    # The global flags apply to the rows of their read type; refuse only the
    # ones no row can use (a long-read row never sees a short-read flag).
    defaults = _option_defaults(_menu_run_batch)
    long_types = list(dict.fromkeys(_read_type(s) for s in samples if _is_long(s)))
    _refuse_other_read_type(
        long_types[0] if long_types else "short",
        (
            []
            if not all(map(_is_long, samples))
            else _given(args, SHORT_ONLY_DESTS, defaults)
        ),
        _given(args, LONG_ONLY_DESTS, defaults),
        where=f"read type{'s' if len(long_types) > 1 else ''} " + ", ".join(long_types),
    )
    if long_types:
        _check_long_read_options(args)

    root = Path(args.outdir)
    root.mkdir(parents=True, exist_ok=True)
    logger.info("run-batch: %d sample(s)", len(samples))

    def _plan(sample):
        """Build one sample's Namespace.

        Sheet overrides win over the global flags; the other read type's
        flags are reset to their defaults.
        """
        values = vars(args).copy()
        for key in ("samples", "fq_dir", "jobs", "force", "keep_going"):
            values.pop(key, None)
        # Short-read run-all reruns every step anyway; the long-read stages
        # skip done ones, so --force has to reach them.
        values["force"] = bool(args.force and _is_long(sample))
        other = SHORT_ONLY_DESTS if _is_long(sample) else LONG_ONLY_DESTS
        for dest in other & values.keys():
            values[dest] = defaults[dest][0]
        values.update(
            name=sample.name,
            left=sample.r1,
            right=sample.r2,
            reads=[sample.r1],
            read_type=_read_type(sample),
            outdir=str(root / sample.name),
            te_library=sample.te_library or args.te_library,
            genome_fasta=sample.genome or args.genome_fasta,
            repeatmasker=sample.repeatmasker or args.repeatmasker,
        )
        return argparse.Namespace(**values)

    genotyping = bool(args.genotype or args.genotype_bam)

    def _already_done(sample) -> bool:
        """Return True when the sample's results are complete.

        Long reads: every long-read stage is done (its marker exists, not
        older than the previous stage's; lr-align's marker is
        ``longread/<sample>.lr.meta.tsv``), so stale short-read results do
        not count and a sample with zero calls (an empty nonref table) does.
        Short reads: the nonref table exists; with genotyping, also a
        characterized table not older than it (a crashed earlier batch can
        leave it missing or stale).
        """
        if _is_long(sample):
            from RelocaTE3.longread import run as lr_run

            return lr_run.stages_done(lr_run.plan_stages(_plan(sample)))
        stem = root / sample.name / "results" / f"{args.target}.{args.te_name}"
        table = Path(f"{stem}.all_nonref_insert.txt")
        if not (table.is_file() and table.stat().st_size > 0):
            return False
        if not genotyping:
            return True
        characterized = Path(f"{stem}.all_nonref_insert.characTErized.txt")
        if not characterized.is_file():
            logger.info(
                "run-batch: %s has no characterized table; re-running", sample.name
            )
            return False
        if characterized.stat().st_mtime < table.stat().st_mtime:
            logger.info(
                "run-batch: %s's characterized table is older than its nonref "
                "table; re-running",
                sample.name,
            )
            return False
        return True

    pending = []
    for sample in samples:
        if not args.force and _already_done(sample):
            logger.info("run-batch: %s already complete, skipping", sample.name)
            continue
        pending.append(sample)

    if not pending:
        logger.info("run-batch: nothing to do (use --force to re-run)")

    failures: list[tuple[str, str]] = []

    def _one(sample) -> None:
        logger.info("run-batch: starting %s", sample.name)
        rc = cmd_run_all(_plan(sample))
        if rc != 0:
            raise RuntimeError(f"run-all exited {rc}")

    if args.jobs > 1:
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(_one, s): s for s in pending}
            for future, sample in futures.items():
                try:
                    future.result()
                except Exception as err:  # noqa: BLE001 - reported per sample
                    failures.append((sample.name, str(err)))
                    logger.error("run-batch: %s failed: %s", sample.name, err)
                    if not args.keep_going:
                        for other in futures:
                            other.cancel()
                        break
    else:
        for sample in pending:
            try:
                _one(sample)
            except Exception as err:  # noqa: BLE001 - reported per sample
                failures.append((sample.name, str(err)))
                logger.error("run-batch: %s failed: %s", sample.name, err)
                if not args.keep_going:
                    break

    if pending:
        done = len(pending) - len(failures)
        logger.info("run-batch: %d succeeded, %d failed", done, len(failures))
    cohort_failed = False
    if not failures or args.keep_going:
        # Every sample not failed in this run: re-run ones and ones skipped as
        # already complete, so a resumed batch still gets the whole cohort.
        # Long-read samples are always genotyped; short-read ones only with
        # --genotype/--genotype-bam.
        failed = {name for name, _ in failures}
        short_left_out = sum(not _is_long(s) for s in samples)
        if not genotyping and short_left_out and long_types:
            logger.info(
                "run-batch: cohort: %d short-read samples not genotyped, left out",
                short_left_out,
            )
        cohort = [
            s.name
            for s in samples
            if s.name not in failed and (genotyping or _is_long(s))
        ]
        try:
            _batch_cohort(args, root, cohort, genotyping or any(map(_is_long, samples)))
        except Exception as err:  # noqa: BLE001 - reported with the sample failures
            cohort_failed = True
            logger.error("run-batch: cohort step failed: %s", err)
    for name, err in failures:
        logger.error("  failed: %s (%s)", name, err)
    return 1 if failures or cohort_failed else 0


def cmd_cohort(args: argparse.Namespace) -> int:
    """Combine per-sample characterized tables into cohort-level outputs.

    See :mod:`RelocaTE3.cohort` for the exact file formats and rules.
    """
    from RelocaTE3.cohort import write_cohort

    logger.info("cohort: %d input table(s) -> %s", len(args.inputs), args.outdir)
    write_cohort(args.inputs, args.outdir)
    return 0


def cmd_sample_stats(args: argparse.Namespace) -> int:
    """Count one sample's reads and calls for the MultiQC report.

    See :mod:`RelocaTE3.sample_stats` for the columns and the files counted.
    """
    from RelocaTE3.sample_stats import write_sample_stats

    out = write_sample_stats(
        args.sample_dir,
        args.name,
        args.output,
        target=args.target,
        te_name=args.te_name,
    )
    logger.info("sample-stats: %s -> %s", args.name, out)
    return 0


def _batch_cohort(
    args: argparse.Namespace, root: Path, names: list[str], genotyping: bool
) -> None:
    """Write ``<root>/cohort/`` from the samples' characterized tables.

    Only when this run genotypes (``--genotype`` or ``--genotype-bam``): a
    characterized table left by an earlier run must not enter a cohort of a
    run that did not genotype. Delegates to :func:`cmd_cohort`, so run-batch
    and ``relocaTE3 cohort`` produce identical files. Inputs are passed as
    ``NAME=PATH`` so a sample with no characterized calls still gets its own
    matrix column. Samples without a table are left out; with none, it is
    skipped. A skipped cohort never deletes an existing ``<root>/cohort/``.
    """
    cohort_dir = root / "cohort"

    def _skipped(reason: str) -> None:
        logger.info("run-batch: cohort skipped: %s", reason)
        if cohort_dir.exists():
            logger.warning(
                "run-batch: %s is from an earlier run and was not updated by this one",
                cohort_dir,
            )

    if not genotyping:
        _skipped("run without --genotype")
        return
    tables, missing = [], []
    for name in names:
        table = (
            root
            / name
            / "results"
            / f"{args.target}.{args.te_name}.all_nonref_insert.characTErized.txt"
        )
        if table.is_file():
            tables.append(f"{name}={table}")
        else:
            missing.append(name)
    if not tables:
        _skipped("no characterized tables")
        return
    if missing:
        logger.warning(
            "run-batch: no characterized table for %s; left out of the cohort",
            ", ".join(missing),
        )
    rc = cmd_cohort(
        argparse.Namespace(inputs=tables, outdir=str(cohort_dir), verbose=args.verbose)
    )
    if rc != 0:
        raise RuntimeError(f"run-batch: cohort failed with exit code {rc}")


def _find_genome_bam(outdir: Path, sample: str) -> Path:
    """Locate the genome BAM written by align-genome.

    The filename embeds the aligner (e.g. ``.repeat.bwaaln.sorted.bam``), so it
    is discovered rather than reconstructed.
    """
    matches = sorted(outdir.glob(f"{sample}.repeat.*.sorted.bam"))
    if not matches:
        raise RuntimeError(
            f"run-all: align-genome produced no BAM matching "
            f"{sample}.repeat.*.sorted.bam in {outdir}"
        )
    return matches[0]


def cmd_find_reference(args: argparse.Namespace) -> int:
    """Call reference/shared TE insertions from junction reads (steps 0/6).

    Distinct from ``annotate-ref``: that only records where reference TE copies
    ARE (an ``existingTE.bed`` used to filter novel calls). This command asks
    which of those copies are also supported by reads in *this sample*, and
    emits them as RelocaTE2's ``all_ref_insert.{gff,txt}``.
    """
    from RelocaTE3.genome_align import read_read_repeat
    from RelocaTE3.insertions import write_insertions_gff, write_insertions_txt
    from RelocaTE3.reference_te import (
        find_reference_insertions,
        write_existing_te_bed_from_rm,
    )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    result_dir = outdir / "results"
    result_dir.mkdir(parents=True, exist_ok=True)

    bed_path = outdir / "existingTE.bed"
    reference_tes = write_existing_te_bed_from_rm(args.repeatmasker, bed_path)
    logger.info("Wrote %d reference TE copies to %s", len(reference_tes), bed_path)

    read_repeat = read_read_repeat(Path(args.read_repeat))
    insertions = find_reference_insertions(str(args.bam), read_repeat, reference_tes)

    gff_path = result_dir / f"{args.name}.all_ref_insert.gff"
    txt_path = result_dir / f"{args.name}.all_ref_insert.txt"
    write_insertions_gff(insertions, gff_path, args.name)
    write_insertions_txt(insertions, txt_path)
    logger.info(
        "Wrote %d reference/shared insertions to %s and %s",
        len(insertions),
        txt_path,
        gff_path,
    )
    return 0


def cmd_index_genome(args: argparse.Namespace) -> int:
    """Index/format the reference genome (step 1).

    Builds the samtools faidx + minimap2 indexes, then the index of the chosen
    genome aligner, so align-genome never has to build it on demand (parallel
    samples would otherwise race to build the same index).
    """
    from RelocaTE3.align import Aligner
    from RelocaTE3.aligners import get_aligner

    aln = Aligner()
    aln.verbose = bool(args.verbose)
    aln.index_genome(args.genome_fasta, force=args.force)
    get_aligner(args.genome_aligner).index(args.genome_fasta, force=args.force)
    logger.info(
        "Indexed genome %s (genome aligner: %s)",
        args.genome_fasta,
        args.genome_aligner,
    )
    return 0


def _reads_genome_bam(outdir: str | Path, name: str) -> Path:
    """Path of the genotyping BAM that align-reads writes for ``name``."""
    return Path(outdir) / "genome_aln" / f"{name}.reads.genome.bam"


def cmd_align_reads(args: argparse.Namespace) -> int:
    """Align the original (untrimmed) reads to the genome for genotyping.

    Writes ``OUTDIR/genome_aln/NAME.reads.genome.bam`` (coordinate-sorted,
    indexed), the all-read BAM that ``characterize`` uses for zygosity. It is
    independent of the TE search, so it can run in parallel with it.
    """
    from RelocaTE3.align import Aligner
    from RelocaTE3.ReadLibrary import ReadLibrary

    fileset = [args.left] + ([args.right] if args.right else [])
    reads = ReadLibrary(fileset, args.name)
    genotype_bam = str(_reads_genome_bam(args.outdir, args.name))
    logger.info("Aligning original reads to the genome for genotyping")
    Aligner(args.threads).map_library_to_genome(
        args.genome_fasta, reads, genotype_bam, cpu_threads=args.threads
    )
    logger.info("Genotyping BAM written to %s", genotype_bam)
    return 0


def cmd_align_genome(args: argparse.Namespace) -> int:
    """Align trimmed flanking reads to the reference genome (step 4)."""
    if args.left:
        # Mate-anchored path: pair each junction flank with its genomic mate so
        # ambiguous (multi-mapping) flanks are anchored to the true insertion.
        import tempfile

        from RelocaTE3.aligners import get_aligner
        from RelocaTE3.genome_align import (
            align_junction_fullreads,
            align_flanks_anchored,
            flanking_read_bases,
            read_te_hit_names,
        )
        from RelocaTE3.ReadLibrary import ReadLibrary

        reads = ReadLibrary(
            [args.left] + ([args.right] if args.right else []), args.name
        )
        outdir = Path(args.outdir)
        te_hits_path = outdir / "te_containing" / f"{args.name}.te_hit_names.txt"
        if not te_hits_path.is_file():
            raise FileNotFoundError(
                f"All-TE-hit table not found: {te_hits_path}; rerun the map/trim "
                "step with this RelocaTE3 version"
            )
        all_te_hits = read_te_hit_names(
            te_hits_path, bases=flanking_read_bases(list(args.fastq))
        )
        suffix = "minimap" if args.genome_aligner == "minimap2" else args.genome_aligner
        out_bam = outdir / f"{args.name}.repeat.{suffix}.sorted.bam"
        backend = get_aligner(
            args.genome_aligner,
            args.threads,
            genome_opts=split_aligner_opts(getattr(args, "genome_opts", "")),
        )
        backend.index(args.genome_fasta)
        with tempfile.TemporaryDirectory() as tmp:
            bam = align_flanks_anchored(
                backend,
                args.genome_fasta,
                list(args.fastq),
                all_te_hits,
                reads,
                out_bam,
                args.threads,
                tmp,
            )
            fullreads_bam, _ = align_junction_fullreads(
                backend,
                args.genome_fasta,
                list(args.fastq),
                reads,
                outdir / "genome_aln" / f"{args.name}.fullreads.genome.bam",
                args.threads,
                tmp,
            )
        logger.info("Genome-aligned BAM (mate-anchored) written to %s", bam)
        if fullreads_bam is not None:
            logger.info("Junction full-read BAM written to %s", fullreads_bam)
        return 0
    if args.genome_aligner == "minimap2":
        # Preserve the original minimap2 path byte-for-byte (tuned flags, paired
        # handling, and the {name}.repeat.minimap.sorted.bam output name).
        from RelocaTE3.align import Aligner

        aln = Aligner(threads=args.threads)
        aln.verbose = bool(args.verbose)
        bam = aln.map_genome_minimap(
            genome=args.genome_fasta,
            fastqs=args.fastq,
            name=args.name,
            outdir=args.outdir,
            paired=args.paired,
        )
    else:
        from RelocaTE3.aligners import get_aligner

        out_bam = (
            Path(args.outdir) / f"{args.name}.repeat.{args.genome_aligner}.sorted.bam"
        )
        backend = get_aligner(
            args.genome_aligner,
            args.threads,
            genome_opts=split_aligner_opts(getattr(args, "genome_opts", "")),
        )
        backend.index(args.genome_fasta)
        bam = backend.map_genome(
            args.genome_fasta,
            args.fastq,
            out_bam,
            paired=args.paired,
            threads=args.threads,
        )
    logger.info("Genome-aligned BAM written to %s", bam)
    return 0


def cmd_find_insertions(args: argparse.Namespace) -> int:
    """Find non-reference insertions from genome-aligned flanking reads (step 5)."""
    from RelocaTE3.insertions import InsertionFinder, write_insertion_tiers

    finder = InsertionFinder(
        mismatch_allow=args.mismatch_allow,
        min_mapq=args.min_mapq,
        verbose=int(args.verbose),
        require_both_junctions=getattr(args, "require_both_junctions", False),
        insert_size=getattr(args, "insert_size", 500),
    )
    out_txt = finder.find_insertions(
        bam_file=Path(args.bam),
        read_repeat_file=Path(args.read_repeat),
        tsd=args.tsd,
        target=args.target,
        sample=args.name,
        outdir=Path(args.outdir),
        te_name=args.te_name,
        reference_ins=Path(args.reference_ins) if args.reference_ins else None,
        fullreads_bam=(
            Path(args.fullreads_bam) if getattr(args, "fullreads_bam", None) else None
        ),
    )
    # RelocaTE2 publishes tiered call sets rather than one file
    # (clean_false_positive.py); write the same tiers so a RelocaTE3 run can be
    # compared against a RelocaTE2 run like for like.
    write_insertion_tiers(
        out_txt,
        sample=args.name,
        reference_ins=args.reference_ins,
        distance=getattr(args, "distance", 3),
    )
    logger.info(
        "Non-reference insertions written to %s (+ .all/.high_conf tiers)", out_txt
    )
    return 0


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def split_aligner_opts(value) -> list[str]:
    """Split a --te-opts/--genome-opts string into argv tokens.

    The value is passed through verbatim to the aligner, so it is split with
    shell-like quoting rather than a naive ``str.split``. ``None``/empty yields
    no extra options.
    """
    if not value:
        return []
    if isinstance(value, (list, tuple)):
        return [str(v) for v in value]
    return shlex.split(value)


def build_parser() -> argparse.ArgumentParser:
    """Build the top-level argument parser with all subcommands registered."""
    prog = __entry_points__.get(__name__, "relocaTE3")

    parser = argparse.ArgumentParser(
        prog=prog,
        formatter_class=CustomHelpFormatter,
        description=main.__doc__,
        epilog=f"Written by {__author__}",
    )
    parser.add_argument("-V", "--version", action="version", version=__version__)

    subparsers = parser.add_subparsers(dest="command", metavar="COMMAND")
    subparsers.required = True

    _menu_map(
        subparsers.add_parser(
            "map",
            formatter_class=CustomHelpFormatter,
            help="Align reads to TE library (produces BAM files)",
            description="Align FASTQ reads to a transposon sequence library using minimap2 or bwa.",
        )
    )
    _menu_trim(
        subparsers.add_parser(
            "trim",
            formatter_class=CustomHelpFormatter,
            help="Trim TE sequences from TE-library-aligned BAM files",
            description="Process BAM files from 'map' to identify and trim transposon sequences from reads.",
        )
    )
    _menu_run(
        subparsers.add_parser(
            "run",
            formatter_class=CustomHelpFormatter,
            help="Identify TE-containing reads and generate flanking reads (map + trim)",
            description="Map reads to the TE library then trim the TE-matching "
            "portion, emitting flanking reads and the read_repeat_name table. "
            "This is TE-read identification and flank generation (steps 2-3), "
            "NOT the complete insertion-calling pipeline.",
        )
    )
    _menu_te_split(
        subparsers.add_parser(
            "te-split",
            formatter_class=CustomHelpFormatter,
            help="BLAT TE search across jobs, 1/3: split reads into chunks",
            description="Step 1 of the BLAT TE search spread over jobs (te-split -> "
            "te-search-chunk -> te-merge-trim, together identical to 'run' with "
            "--te-aligner blat). Converts each read file to FASTA chunks of "
            "--chunk-reads reads in <outdir>/<name>.te_chunks/, with manifest.tsv "
            "(side, index, chunk, n_reads, mate, read_file).",
        )
    )
    _menu_te_search_chunk(
        subparsers.add_parser(
            "te-search-chunk",
            formatter_class=CustomHelpFormatter,
            help="BLAT TE search across jobs, 2/3: search chunks against the TE library",
            description="Step 2 of the BLAT TE search spread over jobs. BLATs each "
            "--chunk FASTA against the TE library with RelocaTE2's options (plus "
            "--te-opts) into <outdir>/<chunk>.bam (+ .bai), sorted, read names "
            "carrying the mate from the manifest. Run it on any subsets of the "
            "chunks, in any number of jobs, all on one shared TE library (its .fai "
            "index is created atomically if missing).",
        )
    )
    _menu_te_merge_trim(
        subparsers.add_parser(
            "te-merge-trim",
            formatter_class=CustomHelpFormatter,
            help="BLAT TE search across jobs, 3/3: merge chunk BAMs and trim",
            description="Step 3 of the BLAT TE search spread over jobs. Checks the "
            "chunk BAMs against the manifest (none missing, extra or repeated) and "
            "the TE library (same @SQ list), "
            "merges each side in chunk order and trims, writing exactly what 'run' "
            "writes: <name>.{left,right}.bam(.bai), te_containing/, flanking/ and "
            "te_portions/. The chunk BAMs are left in place.",
        )
    )
    _menu_annotate_ref(
        subparsers.add_parser(
            "annotate-ref",
            formatter_class=CustomHelpFormatter,
            help="Annotate existing TE copies in the reference genome (step 0)",
            description="Align the TE library to the reference genome with minimap2 to record existing "
            "(reference) transposon copies, so novel-insertion calling can skip them.",
        )
    )
    _menu_run_all(
        subparsers.add_parser(
            "run-all",
            formatter_class=CustomHelpFormatter,
            help="Run the whole pipeline for one sample (one command)",
            description="Run every step for a single sample: index-genome -> run "
            "(map + trim) -> align-genome -> find-insertions, plus find-reference "
            "when --repeatmasker is given and characterize when --genotype is. "
            "Dispatches the same handlers as the staged subcommands, so results "
            "match the staged workflow exactly.",
        )
    )
    _menu_run_batch(
        subparsers.add_parser(
            "run-batch",
            formatter_class=CustomHelpFormatter,
            help="Run the whole pipeline for many samples (sample sheet or FASTQ dir)",
            description="Run the full pipeline for every sample in a CSV/TSV sample "
            "sheet or a directory of paired FASTQs, one 'run-all' per sample into "
            "<outdir>/<sample>. Resumable: samples with a results table (and, with "
            "--genotype or --genotype-bam, a characterized table not older than it) "
            "are skipped unless --force; a long-read sample is skipped when every "
            "stage is done. With --genotype or --genotype-bam, also "
            "writes <outdir>/cohort/ via 'relocaTE3 cohort' from every sample that "
            "did not fail, including ones skipped as complete; exits non-zero if "
            "that cohort step fails. Sample names may not be 'cohort' or contain '='.",
        )
    )
    _menu_find_reference(
        subparsers.add_parser(
            "find-reference",
            formatter_class=CustomHelpFormatter,
            help="Call reference/shared TE insertions present in this sample (steps 0/6)",
            description="Call TE copies that are annotated in the reference AND supported by "
            "junction reads in this sample, emitting RelocaTE2's all_ref_insert.{gff,txt}. "
            "Unlike 'annotate-ref' (which only records where reference TEs are, to filter "
            "novel calls), this reports them as insertion calls.",
        )
    )
    _menu_index_genome(
        subparsers.add_parser(
            "index-genome",
            formatter_class=CustomHelpFormatter,
            help="Index/format the reference genome (step 1)",
            description="Create samtools (.fai) and minimap2 (.mmi) indexes for the "
            "reference genome, plus the index of the chosen --genome-aligner.",
        )
    )
    _menu_align_genome(
        subparsers.add_parser(
            "align-genome",
            formatter_class=CustomHelpFormatter,
            help="Align trimmed flanking reads to the reference genome (step 4)",
            description="Align trimmed flanking-read FASTQs to the reference genome with minimap2, "
            "producing a sorted, indexed BAM for insertion finding.",
        )
    )
    _menu_align_reads(
        subparsers.add_parser(
            "align-reads",
            formatter_class=CustomHelpFormatter,
            help="Align the original reads to the genome for genotyping",
            description="Align the original (untrimmed) reads to the reference genome "
            "with minimap2, producing the sorted, indexed "
            "genome_aln/<name>.reads.genome.bam that 'characterize' uses for "
            "zygosity. Independent of the TE search.",
        )
    )
    _menu_find_insertions(
        subparsers.add_parser(
            "find-insertions",
            formatter_class=CustomHelpFormatter,
            help="Find non-reference TE insertions from genome-aligned flanking reads (step 5)",
            description="Cluster genome-aligned flanking reads into candidate non-reference insertion "
            "sites and write the all_nonref_insert table consumed by 'characterize'.",
        )
    )
    _menu_cohort(
        subparsers.add_parser(
            "cohort",
            formatter_class=CustomHelpFormatter,
            help="Combine per-sample characterized tables into cohort outputs",
            description="Combine per-sample characterTErized tables into a cohort "
            "call table (rows unchanged, ordered by sample), a sites-by-samples "
            "genotype matrix keyed by exact chromosome/start/end/strand/TE "
            "('.' = no call; nearby sites are not merged) and a MultiQC "
            "summary table. The TSD is not part of the site key: samples with "
            "different TSDs at the same site share a matrix row (their TSDs stay "
            "in the cohort table), and one sample with two rows at the same key "
            "is an error. Output does not depend on input order.",
        )
    )
    _menu_sample_stats(
        subparsers.add_parser(
            "sample-stats",
            formatter_class=CustomHelpFormatter,
            help="Count one sample's reads and calls for the MultiQC report",
            description="Count TE-containing reads, flanking reads, non-reference "
            "calls per tier, characterized calls and reference calls from the files "
            "a sample's run wrote (run-all layout), and write them as one MultiQC "
            "custom-content table row. Counts lines only; changes no file.",
        )
    )
    _menu_characterize(
        subparsers.add_parser(
            "characterize",
            formatter_class=CustomHelpFormatter,
            help="Characterize insertion sites (homozygous/heterozygous/somatic/excision)",
            description="Characterize RelocaTE non-reference insertion sites using read support from "
            "genome-aligned BAM files, classifying each site by zygosity and excision status.",
        )
    )
    register_longread_commands(subparsers)

    return parser


def main(args: list[str] | None = None) -> int:
    """Tool for identifying Transposable transposition from WGS data by comparison to a reference genome."""
    parser = build_parser()

    try:
        cli_args = args or sys.argv[1:]
        if not cli_args:
            parser.print_help(sys.stderr)
            raise SystemExit(0)

        parsed = parser.parse_args(cli_args)

        if getattr(parsed, "verbose", False):
            logger.setLevel("DEBUG")
            for handler in logger.handlers:
                handler.setLevel("DEBUG")
            logger.debug("Debug mode enabled.")

        return parsed.func(parsed)

    except KeyboardInterrupt:
        logger.warning("Terminated by user.")
        return 1

    except SystemExit as err:
        if err.code != 0:
            logger.error(err)
            return 1

    except Exception as err:
        logger.error(err)
        return 1

    return 0
