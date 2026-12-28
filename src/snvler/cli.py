from __future__ import annotations

import argparse
import sys

_REPORT_MODE_CHOICES = ("auto", "flagstat", "idxstats")


def _get_choice_tuples() -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    from .assembly import ENGINE_CHOICES, PLATFORM_CHOICES
    from .qc import QC_TOOL_CHOICES

    return tuple(PLATFORM_CHOICES), tuple(ENGINE_CHOICES), tuple(QC_TOOL_CHOICES)


def main(argv: list[str] | None = None) -> int:
    args_list = list(sys.argv[1:] if argv is None else argv)
    if args_list and args_list[0].startswith("--") and args_list[0] not in {"--help", "-h"}:
        args_list = ["assemble", *args_list]

    parser = build_parser()
    args = parser.parse_args(args_list)
    return args.func(args)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="snvler",
        description="Platform-aware viral genome assembly pipeline.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    assemble_parser = subparsers.add_parser("assemble", help="Assemble one sample or read set.")
    add_assembly_args(assemble_parser)
    assemble_parser.set_defaults(func=run_assemble)

    batch_parser = subparsers.add_parser("batch", help="Assemble samples listed in a CSV or Excel file.")
    batch_parser.add_argument("--samplefile", required=True, help="CSV or Excel file containing sample file names.")
    batch_parser.add_argument("--col", default="sample", help="Column containing sample file names.")
    batch_parser.add_argument("--r1-col", dest="r1_col", help="Column containing Illumina paired-end R1 files.")
    batch_parser.add_argument("--r2-col", dest="r2_col", help="Column containing Illumina paired-end R2 files.")
    batch_parser.add_argument("--base_path", "--base-path", dest="base_path", help="Directory containing sample files.")
    add_assembly_args(batch_parser, include_input=False)
    batch_parser.set_defaults(func=run_batch)

    primers_parser = subparsers.add_parser("primers-to-bed", help="Generate a primer BED file from Excel.")
    primers_parser.add_argument("--excel_file", "--excel-file", dest="excel_file", required=True)
    primers_parser.add_argument("--fasta_file", "--fasta-file", dest="fasta_file", required=True)
    primers_parser.add_argument("--bed_output", "--bed-output", dest="bed_output", required=True)
    primers_parser.add_argument(
        "--max_mismatches",
        "--max-mismatches",
        dest="max_mismatches",
        type=int,
        default=2,
        help="Maximum mismatches allowed when locating primer binding sites on the reference.",
    )
    primers_parser.set_defaults(func=run_primers_to_bed)

    doctor_parser = subparsers.add_parser("doctor", help="Check native extension and external tool availability.")
    doctor_parser.set_defaults(func=run_doctor)

    return parser


def add_assembly_args(parser: argparse.ArgumentParser, *, include_input: bool = True) -> None:
    platform_choices, engine_choices, qc_tool_choices = _get_choice_tuples()

    if include_input:
        parser.add_argument("--input", nargs="+", required=True, help="Input FASTQ/FAST5 files.")
    parser.add_argument("--references", nargs="+", required=True, help="Reference FASTA files for each segment.")
    parser.add_argument(
        "--primer_bed",
        "--primer-bed",
        dest="primer_bed",
        nargs="+",
        help="Primer BED files matched to references by order.",
    )
    parser.add_argument("--skip_qc", "--skip-qc", dest="skip_qc", action="store_true", help="Skip QC and trimming.")
    parser.add_argument(
        "--skip_masking",
        "--skip-masking",
        dest="skip_masking",
        action="store_true",
        help="Skip primer masking.",
    )
    parser.add_argument("--dryrun", "--dry-run", dest="dryrun", action="store_true", help="Print commands only.")
    parser.add_argument("--output", required=True, help="Output directory.")
    parser.add_argument("--stringent", action="store_true", help="Use stringent consensus parameters.")
    parser.add_argument(
        "--platform",
        choices=platform_choices,
        default="ont",
        help="Sequencing platform preset for minimap2. Use illumina-paired for R1/R2 inputs.",
    )
    parser.add_argument(
        "--engine",
        choices=engine_choices,
        default="auto",
        help="Assembly backend (auto uses the compiled C++17 streaming engine when available, else ivar).",
    )
    parser.add_argument(
        "--qc-tool",
        dest="qc_tool",
        choices=qc_tool_choices,
        default="auto",
        help="Read QC and trimming backend.",
    )
    parser.add_argument(
        "--min-depth",
        dest="min_depth",
        type=int,
        default=None,
        help="Minimum read depth for consensus base calls (default: 5 normal, 10 stringent).",
    )
    parser.add_argument(
        "--min-freq",
        dest="min_freq",
        type=float,
        default=None,
        help="Minimum allele frequency for consensus calls (default: 0.6 normal, 0.75 stringent).",
    )
    parser.add_argument(
        "--min-indel-freq",
        dest="min_indel_freq",
        type=float,
        default=None,
        help="Minimum allele frequency for consensus indels (default: 0.6 normal, 0.75 stringent).",
    )
    parser.add_argument(
        "--min-qual",
        dest="min_qual",
        type=int,
        default=None,
        help="Minimum base quality for consensus calls (default: 10 normal, 15 stringent).",
    )
    parser.add_argument(
        "--min-trimmed-len",
        dest="min_trimmed_len",
        type=int,
        default=30,
        help="Minimum read length retained after primer trimming.",
    )
    parser.add_argument(
        "--max-depth",
        dest="max_depth",
        type=int,
        default=100000,
        help="Maximum pileup depth considered during consensus calling.",
    )

    bams_group = parser.add_mutually_exclusive_group()
    bams_group.add_argument(
        "--keep-bams",
        dest="keep_bams",
        action="store_true",
        default=False,
        help="Write sorted/indexed BAM files (disabled by default for native streaming speed).",
    )
    bams_group.add_argument(
        "--no-bams",
        "--no-keep-bams",
        dest="keep_bams",
        action="store_false",
        help="Skip writing intermediate BAM files in native streaming mode (default).",
    )

    parser.add_argument(
        "--combined-reference",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Map once to a combined multi-segment reference (auto-enabled for multi-segment runs).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Threads passed to minimap2 and samtools (auto-budgeted by default).",
    )

    index_group = parser.add_mutually_exclusive_group()
    index_group.add_argument(
        "--use-index",
        dest="use_index",
        action="store_true",
        default=True,
        help="Build and reuse minimap2 .mmi indexes (default).",
    )
    index_group.add_argument(
        "--no-index",
        "--no-use-index",
        dest="use_index",
        action="store_false",
        help="Disable minimap2 .mmi index caching.",
    )

    parser.add_argument("--index-dir", help="Directory for cached minimap2 indexes and combined references.")
    parser.add_argument(
        "--report-mode",
        choices=_REPORT_MODE_CHOICES,
        default="auto",
        help="Mapping report mode (auto uses native streaming counts when available, else idxstats/flagstat).",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=None,
        help="Parallel samples for batch mode (auto-budgeted by default; ignored by single-sample assemble).",
    )


def run_assemble(args: argparse.Namespace) -> int:
    from .assembly import assemble_sample, build_segments

    segments = build_segments(args.references, args.primer_bed)
    assemble_sample(
        args.input,
        segments,
        args.output,
        skip_qc=args.skip_qc,
        skip_masking=args.skip_masking,
        stringent=args.stringent,
        combined_reference=args.combined_reference,
        threads=args.threads,
        platform=args.platform,
        use_index=args.use_index,
        index_dir=args.index_dir,
        report_mode=args.report_mode,
        engine=args.engine,
        qc_tool=args.qc_tool,
        min_depth=args.min_depth,
        min_freq=args.min_freq,
        min_indel_freq=args.min_indel_freq,
        min_qual=args.min_qual,
        min_trimmed_len=args.min_trimmed_len,
        max_depth=args.max_depth,
        keep_bams=args.keep_bams,
        dryrun=args.dryrun,
    )
    return 0


def run_batch(args: argparse.Namespace) -> int:
    from .batch import assemble_batch

    assemble_batch(
        args.samplefile,
        args.output,
        references=args.references,
        primer_beds=args.primer_bed,
        column=args.col,
        base_path=args.base_path,
        skip_qc=args.skip_qc,
        skip_masking=args.skip_masking,
        stringent=args.stringent,
        combined_reference=args.combined_reference,
        threads=args.threads,
        jobs=args.jobs,
        platform=args.platform,
        r1_column=args.r1_col,
        r2_column=args.r2_col,
        use_index=args.use_index,
        index_dir=args.index_dir,
        report_mode=args.report_mode,
        engine=args.engine,
        qc_tool=args.qc_tool,
        min_depth=args.min_depth,
        min_freq=args.min_freq,
        min_indel_freq=args.min_indel_freq,
        min_qual=args.min_qual,
        min_trimmed_len=args.min_trimmed_len,
        max_depth=args.max_depth,
        keep_bams=args.keep_bams,
        dryrun=args.dryrun,
    )
    return 0


def run_primers_to_bed(args: argparse.Namespace) -> int:
    from .primers import generate_bed_from_excel

    generate_bed_from_excel(
        args.excel_file,
        args.fasta_file,
        args.bed_output,
        max_mismatches=args.max_mismatches,
    )
    return 0


def run_doctor(args: argparse.Namespace) -> int:
    from .assembly import ensure_tools_available

    try:
        from ._native import NATIVE_AVAILABLE
    except ImportError:
        NATIVE_AVAILABLE = False

    if NATIVE_AVAILABLE:
        print("snvler._native: compiled (C++17)")
    else:
        print("snvler._native: not built (using ivar fallback)")

    core_tools = ("minimap2", "samtools", "ivar")
    core_status = ensure_tools_available(core_tools)
    print("Core alignment/assembly tools:")
    for tool in core_tools:
        path = core_status.get(tool)
        if path is not None:
            print(f"  {tool}: {path}")
        elif tool == "minimap2" or not NATIVE_AVAILABLE:
            print(f"  {tool}: MISSING")
        else:
            print(f"  {tool}: not found (optional with native engine)")

    from .qc import detect_qc_tools

    qc_status = detect_qc_tools()

    print("QC tools:")
    print(f"  builtin: {qc_status['builtin']}")

    for tool in ("chopper", "fastp", "nanoQC", "porechop"):
        path = qc_status.get(tool)
        tag = "legacy, optional" if tool in {"nanoQC", "porechop"} else "optional"
        if path is None:
            print(f"  {tool}: not found ({tag})")
        else:
            print(f"  {tool}: {path}")

    required_tools = ("minimap2",) if NATIVE_AVAILABLE else ("minimap2", "samtools", "ivar")
    missing_required = [tool for tool in required_tools if core_status.get(tool) is None]
    if missing_required:
        print("Missing required tools: " + ", ".join(missing_required))
        return 1

    if NATIVE_AVAILABLE:
        print("Ready (native C++17 engine available).")
    else:
        print("All required external tools are available.")
    return 0
