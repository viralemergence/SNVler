from __future__ import annotations

import csv
import gzip
import hashlib
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import threading
import uuid
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Mapping, Sequence

try:
    from . import _native as _native_mod

    NATIVE_AVAILABLE = bool(
        getattr(_native_mod, "NATIVE_AVAILABLE", True)
        and hasattr(_native_mod, "stream_assemble")
    )
except ImportError:
    _native_mod = None
    NATIVE_AVAILABLE = False

PathInput = str | os.PathLike[str]
LogFn = Callable[[str], None]

EXTERNAL_TOOLS = ("nanoQC", "porechop", "minimap2", "samtools", "ivar")
ENGINE_CHOICES = ("auto", "native", "ivar")
REPORT_MODE_CHOICES = ("auto", "idxstats", "flagstat")
PLATFORM_PRESETS = {
    "ont": "map-ont",
    "nanopore": "map-ont",
    "illumina": "sr",
    "illumina-single": "sr",
    "illumina-paired": "sr",
    "pacbio": "map-pb",
    "pacbio-hifi": "map-hifi",
}
PLATFORM_CHOICES = tuple(PLATFORM_PRESETS)

# Safe biological consensus defaults (mode-aware)
DEFAULT_MIN_DEPTH = 5
DEFAULT_MIN_FREQ = 0.6
DEFAULT_MIN_INDEL_FREQ = 0.6
DEFAULT_MIN_QUAL = 10

STRINGENT_MIN_DEPTH = 10
STRINGENT_MIN_FREQ = 0.75
STRINGENT_MIN_INDEL_FREQ = 0.75
STRINGENT_MIN_QUAL = 15

DEFAULT_MIN_TRIMMED_LEN = 30
DEFAULT_MAX_DEPTH = 100000
DEFAULT_MIN_MAPQ = 0

_CACHE_LOCKS_GUARD = threading.Lock()
_CACHE_LOCKS: dict[Path, threading.Lock] = {}


def _path_lock(path: Path) -> threading.Lock:
    """Return a per-path lock to serialize concurrent cache writes within a process."""
    key = path.resolve(strict=False)
    with _CACHE_LOCKS_GUARD:
        lock = _CACHE_LOCKS.get(key)
        if lock is None:
            lock = threading.Lock()
            _CACHE_LOCKS[key] = lock
        return lock


def resolve_consensus_params(
    *,
    stringent: bool = False,
    min_depth: int | None = None,
    min_freq: float | None = None,
    min_indel_freq: float | None = None,
    min_qual: int | None = None,
) -> dict[str, int | float]:
    """Resolve consensus parameters from mode defaults and explicit overrides."""
    base_depth = STRINGENT_MIN_DEPTH if stringent else DEFAULT_MIN_DEPTH
    base_freq = STRINGENT_MIN_FREQ if stringent else DEFAULT_MIN_FREQ
    base_indel_freq = STRINGENT_MIN_INDEL_FREQ if stringent else DEFAULT_MIN_INDEL_FREQ
    base_qual = STRINGENT_MIN_QUAL if stringent else DEFAULT_MIN_QUAL

    resolved_depth = base_depth if min_depth is None else int(min_depth)
    resolved_freq = base_freq if min_freq is None else float(min_freq)
    resolved_indel_freq = base_indel_freq if min_indel_freq is None else float(min_indel_freq)
    resolved_qual = base_qual if min_qual is None else int(min_qual)

    if resolved_depth < 1:
        raise ValueError(f"min_depth must be >= 1, got {resolved_depth}.")
    if not 0.0 <= resolved_freq <= 1.0:
        raise ValueError(f"min_freq must be between 0.0 and 1.0, got {resolved_freq}.")
    if not 0.0 <= resolved_indel_freq <= 1.0:
        raise ValueError(f"min_indel_freq must be between 0.0 and 1.0, got {resolved_indel_freq}.")
    if resolved_qual < 0:
        raise ValueError(f"min_qual must be >= 0, got {resolved_qual}.")

    return {
        "min_depth": resolved_depth,
        "min_freq": resolved_freq,
        "min_indel_freq": resolved_indel_freq,
        "min_qual": resolved_qual,
    }


def resolve_engine(engine: str = "auto") -> str:
    """Resolve the assembly engine ('auto', 'native', or 'ivar')."""
    normalized = engine.lower().strip()
    if normalized not in ENGINE_CHOICES:
        choices = ", ".join(ENGINE_CHOICES)
        raise ValueError(f"Unsupported engine '{engine}'. Choose one of: {choices}.")
    if normalized == "auto":
        return "native" if NATIVE_AVAILABLE else "ivar"
    if normalized == "native" and not NATIVE_AVAILABLE:
        raise RuntimeError(
            "Native C++ engine (snvler._native) is not available. "
            "Build the extension with `python -m pip install -e .` or pass `engine='ivar'`."
        )
    return normalized


def default_threads(threads: int | None) -> int:
    """Return a sensible thread count when threads is None or <= 0."""
    if threads is None or threads <= 0:
        return min(4, max(1, os.cpu_count() or 1))
    return int(threads)


@dataclass
class Segment:
    """Reference and optional primer BED for one genome segment."""

    name: str
    reference: PathInput
    primer_bed: PathInput | None = None

    def __post_init__(self) -> None:
        self.reference = Path(self.reference)
        if self.primer_bed is not None:
            self.primer_bed = Path(self.primer_bed)

    @classmethod
    def from_reference(
        cls,
        reference: PathInput,
        primer_bed: PathInput | None = None,
        name: str | None = None,
    ) -> "Segment":
        reference_path = Path(reference)
        return cls(
            name=name or sample_stem(reference_path),
            reference=reference_path,
            primer_bed=primer_bed,
        )


@dataclass
class SegmentResult:
    segment: Segment
    mapping_dir: Path
    consensus_dir: Path
    report_csv: Path
    mapped_bams: list[Path] = field(default_factory=list)
    consensus_bams: list[Path] = field(default_factory=list)
    consensus_fastas: list[Path] = field(default_factory=list)
    mean_depth: float | None = None
    percent_non_n: float | None = None
    mapped_reads: int | None = None
    percentage_mapped: float | None = None
    primer_dropout_csv: Path | None = None


@dataclass
class AssemblyResult:
    input_reads: list[Path]
    output_dir: Path
    qc_dir: Path
    processed_reads: list[Path]
    segment_results: list[SegmentResult] = field(default_factory=list)
    engine: str = "ivar"
    qc_summaries: list[dict] = field(default_factory=list)
    combined_bam: Path | None = None


def sample_stem(path: PathInput) -> str:
    """Return a stable sample-like stem without truncating IDs at underscores."""
    name = Path(path).name
    lower_name = name.lower()
    for suffix in (
        ".fastq.gz",
        ".fq.gz",
        ".fasta.gz",
        ".fna.gz",
        ".fa.gz",
        ".fastq",
        ".fq",
        ".fasta",
        ".fna",
        ".fa",
        ".bam",
    ):
        if lower_name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def consensus_sample_name(path: PathInput) -> str:
    """Normalize pipeline output names back to the original sample stem."""
    stem = Path(path).with_suffix("").name
    suffixes = (
        "_trimmed_trimmed_sorted",
        "_trimmed_sorted",
        "_trimmed_mapped",
        "_mapped",
        "_trimmed",
    )
    changed = True
    while changed:
        changed = False
        for suffix in suffixes:
            if stem.endswith(suffix):
                stem = stem[: -len(suffix)]
                changed = True
                break
    return stem


def normalize_platform(platform: str) -> str:
    normalized = platform.lower().replace("_", "-")
    if normalized not in PLATFORM_PRESETS:
        choices = ", ".join(PLATFORM_CHOICES)
        raise ValueError(f"Unsupported platform '{platform}'. Choose one of: {choices}.")
    return normalized


def minimap2_preset(platform: str = "ont") -> str:
    """Return the minimap2 preset used for a sequencing platform."""
    return PLATFORM_PRESETS[normalize_platform(platform)]


def is_ont_platform(platform: str) -> bool:
    return normalize_platform(platform) in {"ont", "nanopore"}


def is_paired_platform(platform: str) -> bool:
    return normalize_platform(platform) == "illumina-paired"


def _strip_illumina_pair_suffix(stem: str) -> str:
    """Remove common R1/R2 suffixes from a FASTQ stem."""
    patterns = (
        r"([._-])R[12]([._-]?00[1-9])?$",
        r"([._-])[12]([._-]?00[1-9])?$",
    )
    for pattern in patterns:
        stripped = re.sub(pattern, "", stem, flags=re.IGNORECASE)
        if stripped != stem:
            return stripped.rstrip("._-")
    return stem


def paired_sample_stem(read_files: Sequence[PathInput]) -> str:
    """Infer a sample name from a paired-end R1/R2 read set."""
    stems = [sample_stem(read_file) for read_file in read_files]
    stripped_stems = [_strip_illumina_pair_suffix(stem) for stem in stems]
    if stripped_stems and len(set(stripped_stems)) == 1:
        return stripped_stems[0]

    common_prefix = os.path.commonprefix(stems).rstrip("._-")
    return common_prefix or stems[0]


def read_groups(input_reads: Sequence[PathInput], platform: str = "ont") -> list[tuple[str, list[Path]]]:
    """Group input reads into minimap2 mapping units."""
    paths = [Path(read_file) for read_file in input_reads]
    if is_paired_platform(platform):
        if len(paths) != 2:
            raise ValueError("--platform illumina-paired requires exactly two input read files: R1 and R2.")
        return [(paired_sample_stem(paths), paths)]
    return [(sample_stem(path), [path]) for path in paths]


def build_segments(
    references: Sequence[PathInput],
    primer_beds: Sequence[PathInput] | None = None,
) -> list[Segment]:
    """Build segment configs by pairing references with 0, 1 shared, or per-reference primer BEDs."""
    if not references:
        raise ValueError("At least one reference FASTA is required.")

    beds = list(primer_beds or [])
    if len(beds) > 1 and len(beds) != len(references):
        raise ValueError(
            f"Received {len(beds)} primer BED files for {len(references)} references; "
            "provide 0, 1 combined BED file, or one BED file per reference."
        )

    return [
        Segment.from_reference(
            reference,
            primer_bed=(beds[0] if len(beds) == 1 else beds[index]) if beds else None,
        )
        for index, reference in enumerate(references)
    ]


def _open_text_maybe_gzip(path: Path):
    with path.open("rb") as probe:
        is_gz = probe.read(2) == b"\x1f\x8b"
    if is_gz:
        return gzip.open(path, "rt")
    return path.open("r")


def _load_reference_records(fasta_file: PathInput) -> list[tuple[str, str]]:
    """Load all (record_id, uppercase_sequence) tuples from a plain or gzipped FASTA."""
    records: list[tuple[str, str]] = []
    record_id: str | None = None
    seq_parts: list[str] = []
    with _open_text_maybe_gzip(Path(fasta_file)) as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                if record_id is not None:
                    records.append((record_id, "".join(seq_parts).upper()))
                record_id = stripped[1:].strip().split()[0]
                seq_parts = []
            elif record_id is not None:
                seq_parts.append(stripped)
    if record_id is not None:
        records.append((record_id, "".join(seq_parts).upper()))
    if not records:
        raise ValueError(f"No FASTA header found in {fasta_file}")
    return records


def _load_reference_record(fasta_file: PathInput) -> tuple[str, str]:
    """Load the first FASTA record ID and uppercase sequence (plain or gzipped)."""
    return _load_reference_records(fasta_file)[0]


def _expand_multirecord_segments(
    segments: Sequence[Segment],
    cache_dir: Path,
    *,
    dryrun: bool = False,
    log: LogFn = print,
) -> list[Segment]:
    """Expand any multi-record reference FASTA into one Segment per contig."""
    expanded: list[Segment] = []
    split_dir = cache_dir / "split_refs"
    for segment in segments:
        ref_path = Path(segment.reference)
        if not ref_path.exists():
            expanded.append(segment)
            continue
        records = _load_reference_records(ref_path)
        if len(records) == 1:
            expanded.append(segment)
            continue

        sig = reference_signature([ref_path])
        log(f"Expanding multi-record reference {ref_path.name} into {len(records)} segments...")
        for idx, (contig_id, seq_upper) in enumerate(records):
            safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", contig_id).strip("_") or f"segment_{idx + 1}"
            split_fa = split_dir / f"{ref_path.stem}.{sig}.{safe_name}.fasta"
            if not dryrun:
                split_dir.mkdir(parents=True, exist_ok=True)
                with _path_lock(split_fa):
                    if not split_fa.exists() or split_fa.stat().st_mtime_ns < ref_path.stat().st_mtime_ns:
                        tmp_fa = split_fa.with_name(
                            f".{split_fa.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex[:8]}.tmp"
                        )
                        try:
                            tmp_fa.write_text(f">{contig_id}\n{seq_upper}\n")
                            os.replace(tmp_fa, split_fa)
                        except BaseException:
                            tmp_fa.unlink(missing_ok=True)
                            raise
            expanded.append(Segment(name=safe_name, reference=split_fa, primer_bed=segment.primer_bed))
    return expanded


_REVERSE_PRIMER_RE = re.compile(
    r"(?:^|[_-])(?:RIGHT|REV|REVERSE|R)(?:[_-](?:alt)?\d+|[a-z]?\d*)?$",
    re.IGNORECASE,
)


def _infer_bed_strand(name: str, raw_strand: str | None) -> str:
    if raw_strand in {"+", "-"}:
        return raw_strand
    return "-" if _REVERSE_PRIMER_RE.search(name) else "+"


def _load_primer_bed(
    bed_file: PathInput,
    *,
    contig_filter: str | None = None,
    log: LogFn | None = None,
) -> list[tuple[str, int, int, str, str]]:
    """Parse a 4+ column BED file into (contig_id, start_0based, end_0based, name, strand) tuples."""
    primers: list[tuple[str, int, int, str, str]] = []
    total_entries = 0
    with Path(bed_file).open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if (
                not line
                or line.startswith("#")
                or line in {"track", "browser"}
                or line.startswith(("track ", "track\t", "browser ", "browser\t"))
            ):
                continue
            fields = line.split("\t") if "\t" in line else line.split()
            if len(fields) < 4:
                continue
            total_entries += 1
            contig_id = fields[0]
            if contig_filter is not None and contig_id != contig_filter:
                continue
            start = int(fields[1])
            end = int(fields[2])
            name = fields[3]
            raw_strand = fields[5] if len(fields) >= 6 else None
            strand = _infer_bed_strand(name, raw_strand)
            primers.append((contig_id, start, end, name, strand))
    if contig_filter is not None and total_entries > 0 and not primers and log is not None:
        log(
            f"Warning: primer BED '{bed_file}' has {total_entries} entries, but 0 match "
            f"reference contig '{contig_filter}'. Check that BED column 1 matches the FASTA header ID."
        )
    return primers


def first_fasta_record_id(fasta_file: PathInput) -> str:
    """Return the first FASTA record ID, matching samtools/minimap2 contig naming."""
    return first_fasta_record_info(fasta_file)[0]


def first_fasta_record_info(fasta_file: PathInput) -> tuple[str, int]:
    """Return the first FASTA record ID and sequence length."""
    record_id, sequence = _load_reference_record(fasta_file)
    return record_id, len(sequence)


def segment_contig(segment: Segment) -> str:
    return first_fasta_record_id(segment.reference)


def reference_signature(references: Sequence[PathInput]) -> str:
    """Build a short cache signature for reference paths and file metadata."""
    hasher = hashlib.sha1()
    for reference in references:
        path = Path(reference).resolve()
        hasher.update(str(path).encode())
        if path.exists():
            stat = path.stat()
            hasher.update(str(stat.st_size).encode())
            hasher.update(str(int(stat.st_mtime_ns)).encode())
    return hasher.hexdigest()[:16]


def reference_index_path(
    reference: PathInput,
    index_dir: PathInput,
    *,
    preset: str = "map-ont",
) -> Path:
    reference_path = Path(reference)
    signature = reference_signature([reference_path])
    return Path(index_dir) / f"{reference_path.stem}.{preset}.{signature}.mmi"


def build_minimap2_index(
    reference: PathInput,
    index_path: PathInput,
    *,
    preset: str = "map-ont",
    dryrun: bool = False,
    log: LogFn = print,
) -> Path:
    """Build a preset-specific minimap2 index atomically if it is absent or stale."""
    reference_path = Path(reference)
    index = Path(index_path)
    index.parent.mkdir(parents=True, exist_ok=True)

    if dryrun and not reference_path.exists():
        run_command(["minimap2", "-x", preset, "-d", index, reference_path], dryrun=dryrun, log=log)
        return index

    def _is_fresh() -> bool:
        if not index.exists():
            return False
        stat = index.stat()
        if stat.st_size == 0:
            return False
        return stat.st_mtime_ns >= reference_path.stat().st_mtime_ns

    if _is_fresh():
        log(f"Using cached minimap2 index: {index}")
        return index

    if dryrun:
        run_command(["minimap2", "-x", preset, "-d", index, reference_path], dryrun=dryrun, log=log)
        return index

    with _path_lock(index):
        if _is_fresh():
            log(f"Using cached minimap2 index: {index}")
            return index
        tmp_index = index.with_name(
            f".{index.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex[:8]}.tmp.mmi"
        )
        try:
            run_command(["minimap2", "-x", preset, "-d", tmp_index, reference_path], dryrun=False, log=log)
            os.replace(tmp_index, index)
        except BaseException:
            tmp_index.unlink(missing_ok=True)
            raise
    return index


def mapping_reference(
    reference: PathInput,
    *,
    use_index: bool = False,
    index_dir: PathInput | None = None,
    preset: str = "map-ont",
    dryrun: bool = False,
    log: LogFn = print,
) -> Path:
    reference_path = Path(reference)
    if not use_index:
        return reference_path

    cache_dir = Path(index_dir) if index_dir else reference_path.parent / ".snvler_indexes"
    index_path = reference_index_path(reference_path, cache_dir, preset=preset)
    return build_minimap2_index(reference_path, index_path, preset=preset, dryrun=dryrun, log=log)


def combined_reference_path(segments: Sequence[Segment], cache_dir: PathInput) -> Path:
    signature = reference_signature([segment.reference for segment in segments])
    return Path(cache_dir) / f"combined_reference.{signature}.fasta"


def _validate_unique_segment_contigs(segments: Sequence[Segment]) -> None:
    seen: dict[str, str] = {}
    for segment in segments:
        path = Path(segment.reference)
        if not path.exists():
            continue
        contig = first_fasta_record_id(path)
        prev = seen.get(contig)
        if prev is not None:
            raise ValueError(
                f"Duplicate reference contig ID '{contig}' across segments '{prev}' and '{segment.name}'. "
                "Use distinct FASTA headers or pass --no-combined-reference."
            )
        seen[contig] = segment.name


def write_combined_reference(
    segments: Sequence[Segment],
    output_path: PathInput,
    *,
    dryrun: bool = False,
    log: LogFn = print,
) -> Path:
    """Write a multi-record reference FASTA atomically, preserving contig IDs."""
    _validate_unique_segment_contigs(segments)
    combined_path = Path(output_path)
    combined_path.parent.mkdir(parents=True, exist_ok=True)
    source_paths = [Path(segment.reference) for segment in segments]

    def _is_fresh() -> bool:
        if not combined_path.exists():
            return False
        stat = combined_path.stat()
        if stat.st_size == 0:
            return False
        return all(
            stat.st_mtime_ns >= path.stat().st_mtime_ns
            for path in source_paths
            if path.exists()
        )

    if _is_fresh():
        log(f"Using cached combined reference: {combined_path}")
        return combined_path

    if dryrun:
        log(f"[DRYRUN] Would write combined reference to {combined_path}")
        return combined_path

    with _path_lock(combined_path):
        if _is_fresh():
            log(f"Using cached combined reference: {combined_path}")
            return combined_path
        tmp_path = combined_path.with_name(
            f".{combined_path.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex[:8]}.tmp"
        )
        try:
            with tmp_path.open("w") as out_handle:
                for path in source_paths:
                    with _open_text_maybe_gzip(path) as in_handle:
                        text = in_handle.read()
                    out_handle.write(text)
                    if text and not text.endswith("\n"):
                        out_handle.write("\n")
            os.replace(tmp_path, combined_path)
        except BaseException:
            tmp_path.unlink(missing_ok=True)
            raise
    log(f"Combined reference written to {combined_path}")
    return combined_path


def command_to_string(cmd: Sequence[object] | str) -> str:
    if isinstance(cmd, str):
        return cmd
    return shlex.join(str(part) for part in cmd)


def run_command(
    cmd: Sequence[object] | str,
    *,
    dryrun: bool = False,
    log: LogFn = print,
) -> subprocess.CompletedProcess[str] | None:
    """Run one command or print it in dry-run mode."""
    cmd_str = command_to_string(cmd)
    if dryrun:
        log(f"[DRYRUN] {cmd_str}")
        return None

    if isinstance(cmd, str):
        return subprocess.run(cmd, shell=True, check=True, text=True)
    return subprocess.run([str(part) for part in cmd], check=True, text=True)


def ensure_tools_available(
    tools: Sequence[str] = EXTERNAL_TOOLS,
) -> dict[str, str | None]:
    """Return PATH locations for required external tools."""
    return {tool: shutil.which(tool) for tool in tools}


def missing_tools(tools: Sequence[str] = EXTERNAL_TOOLS) -> list[str]:
    return [tool for tool, path in ensure_tools_available(tools).items() if path is None]


def run_fastqc(
    input_reads: Sequence[PathInput],
    output_dir: PathInput,
    *,
    dryrun: bool = False,
    log: LogFn = print,
) -> None:
    """Run nanoQC for each input read file."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    for read_file in input_reads:
        run_command(["nanoQC", "-o", output_path, read_file], dryrun=dryrun, log=log)
        log(f"QC complete for {read_file}")


def run_nanopore_qc(
    input_reads: Sequence[PathInput],
    output_dir: PathInput,
    *,
    dryrun: bool = False,
    log: LogFn = print,
) -> list[Path]:
    """Trim Nanopore adapters with porechop."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    trimmed_files: list[Path] = []

    for read_file in input_reads:
        read_path = Path(read_file)
        out_file = output_path / f"{sample_stem(read_path)}_trimmed.fastq"
        run_command(["porechop", "-i", read_path, "-o", out_file], dryrun=dryrun, log=log)
        log(f"Porechop trimming complete for {read_path}")
        trimmed_files.append(out_file)

    return trimmed_files


def run_mapping(
    input_reads: Sequence[PathInput],
    reference: PathInput,
    mapping_dir: PathInput,
    *,
    threads: int = 1,
    platform: str = "ont",
    use_index: bool = False,
    index_dir: PathInput | None = None,
    dryrun: bool = False,
    log: LogFn = print,
) -> list[Path]:
    """Map reads to a reference and write coordinate-sorted, indexed BAM files."""
    mapping_path = Path(mapping_dir)
    mapping_path.mkdir(parents=True, exist_ok=True)
    reference_path = Path(reference)
    preset = minimap2_preset(platform)
    reference_for_mapping = mapping_reference(
        reference_path,
        use_index=use_index,
        index_dir=index_dir,
        preset=preset,
        dryrun=dryrun,
        log=log,
    )
    mapped_files: list[Path] = []

    for sample_base, read_paths in read_groups(input_reads, platform):
        bam_out = mapping_path / f"{sample_base}_mapped.bam"
        bam_with_idx = f"{bam_out}##idx##{bam_out}.bai"
        quoted_reads = " ".join(shlex.quote(str(read_path)) for read_path in read_paths)
        pipeline = (
            f"minimap2 -t {threads} -ax {preset} {shlex.quote(str(reference_for_mapping))} "
            f"{quoted_reads} | "
            f"samtools sort -@ {threads} --write-index -o {shlex.quote(bam_with_idx)} -"
        )
        run_command(["bash", "-o", "pipefail", "-c", pipeline], dryrun=dryrun, log=log)
        log(f"Mapping complete for {', '.join(str(path) for path in read_paths)} -> {bam_out}")
        mapped_files.append(bam_out)

    return mapped_files


def run_combined_mapping(
    input_reads: Sequence[PathInput],
    segments: Sequence[Segment],
    output_dir: PathInput,
    *,
    threads: int = 1,
    platform: str = "ont",
    use_index: bool = False,
    index_dir: PathInput | None = None,
    dryrun: bool = False,
    log: LogFn = print,
) -> dict[str, list[Path]]:
    """Map reads once to a combined reference, then split indexed BAMs by segment contig."""
    output_path = Path(output_dir)
    cache_dir = Path(index_dir) if index_dir else output_path / ".snvler_cache"
    combined_ref = write_combined_reference(
        segments,
        combined_reference_path(segments, cache_dir),
        dryrun=dryrun,
        log=log,
    )
    preset = minimap2_preset(platform)
    reference_for_mapping = mapping_reference(
        combined_ref,
        use_index=use_index,
        index_dir=cache_dir,
        preset=preset,
        dryrun=dryrun,
        log=log,
    )
    combined_mapping_dir = output_path / "Mapping" / "_combined"
    combined_mapping_dir.mkdir(parents=True, exist_ok=True)
    mapped_by_segment: dict[str, list[Path]] = {segment.name: [] for segment in segments}
    awk_script = (
        'BEGIN{FS=OFS="\\t"} '
        '/^@SQ/ {keep=0; for (i=1; i<=NF; i++) if ($i=="SN:" contig) keep=1; '
        'if (keep) print; next} '
        '/^@/ {print; next} '
        '{print}'
    )

    for sample_base, read_paths in read_groups(input_reads, platform):
        combined_bam = combined_mapping_dir / f"{sample_base}_combined_mapped.bam"
        combined_bam_with_idx = f"{combined_bam}##idx##{combined_bam}.bai"
        quoted_reads = " ".join(shlex.quote(str(read_path)) for read_path in read_paths)
        pipeline = (
            f"minimap2 -t {threads} -ax {preset} {shlex.quote(str(reference_for_mapping))} "
            f"{quoted_reads} | "
            f"samtools sort -@ {threads} --write-index -o {shlex.quote(combined_bam_with_idx)} -"
        )
        run_command(["bash", "-o", "pipefail", "-c", pipeline], dryrun=dryrun, log=log)
        log(f"Combined mapping complete for {', '.join(str(path) for path in read_paths)} -> {combined_bam}")

        def _split_segment(segment: Segment) -> tuple[str, Path]:
            segment_mapping_dir = output_path / "Mapping" / segment.name
            segment_mapping_dir.mkdir(parents=True, exist_ok=True)
            segment_bam = segment_mapping_dir / f"{sample_base}_mapped.bam"
            segment_bam_with_idx = f"{segment_bam}##idx##{segment_bam}.bai"
            contig = segment_contig(segment)
            split_cmd = (
                f"samtools view -@ {threads} -h {shlex.quote(str(combined_bam))} {shlex.quote(contig)} | "
                f"awk -v contig={shlex.quote(contig)} {shlex.quote(awk_script)} | "
                f"samtools view -@ {threads} -b -o {shlex.quote(segment_bam_with_idx)} --write-index -"
            )
            run_command(["bash", "-o", "pipefail", "-c", split_cmd], dryrun=dryrun, log=log)
            log(f"Split {segment.name} mappings for {', '.join(str(path) for path in read_paths)} -> {segment_bam}")
            return segment.name, segment_bam

        split_workers = min(len(segments), max(1, threads))
        if not dryrun and split_workers > 1:
            with ThreadPoolExecutor(max_workers=split_workers) as executor:
                for seg_name, seg_bam in executor.map(_split_segment, segments):
                    mapped_by_segment[seg_name].append(seg_bam)
        else:
            for segment in segments:
                seg_name, seg_bam = _split_segment(segment)
                mapped_by_segment[seg_name].append(seg_bam)

    return mapped_by_segment


def primer_masking(
    bam_files: Sequence[PathInput],
    primer_bed: PathInput,
    *,
    threads: int = 1,
    min_trimmed_len: int = DEFAULT_MIN_TRIMMED_LEN,
    dryrun: bool = False,
    log: LogFn = print,
) -> list[Path]:
    """Trim primer sequence with iVar and return coordinate-sorted, indexed BAM files."""
    primer_bed_path = Path(primer_bed)
    trimmed_sorted_bams: list[Path] = []

    for bam in bam_files:
        bam_path = Path(bam)
        sample_base = bam_path.with_suffix("").name
        if sample_base.endswith("_mapped"):
            sample_base = sample_base[: -len("_mapped")]
        out_dir = bam_path.parent
        trimmed_unsorted = out_dir / f"{sample_base}_trimmed.bam"
        output_prefix = trimmed_unsorted.with_suffix("")

        run_command(
            [
                "ivar",
                "trim",
                "-i",
                bam_path,
                "-b",
                primer_bed_path,
                "-p",
                output_prefix,
                "-q",
                "0",
                "-m",
                str(min_trimmed_len),
                "-s",
                "4",
                "-e",
            ],
            dryrun=dryrun,
            log=log,
        )
        log(f"Primer masking complete for {bam_path} -> {trimmed_unsorted}")

        trimmed_sorted = trimmed_unsorted.with_name(f"{trimmed_unsorted.stem}_sorted.bam")
        trimmed_sorted_with_idx = f"{trimmed_sorted}##idx##{trimmed_sorted}.bai"
        run_command(
            [
                "samtools",
                "sort",
                "-@",
                threads,
                "--write-index",
                "-o",
                trimmed_sorted_with_idx,
                trimmed_unsorted,
            ],
            dryrun=dryrun,
            log=log,
        )
        if not dryrun and trimmed_unsorted.exists():
            trimmed_unsorted.unlink()
        trimmed_sorted_bams.append(trimmed_sorted)

    return trimmed_sorted_bams


def call_consensus(
    bam_files: Sequence[PathInput],
    reference: PathInput,
    consensus_dir: PathInput,
    *,
    stringent: bool = False,
    min_depth: int | None = None,
    min_freq: float | None = None,
    min_indel_freq: float | None = None,
    min_qual: int | None = None,
    max_depth: int = DEFAULT_MAX_DEPTH,
    dryrun: bool = False,
    log: LogFn = print,
) -> list[Path]:
    """Generate iVar consensus FASTA files from sorted BAM files."""
    _ = reference  # Retained for API compatibility; BAQ (-f) is intentionally omitted.
    params = resolve_consensus_params(
        stringent=stringent,
        min_depth=min_depth,
        min_freq=min_freq,
        min_indel_freq=min_indel_freq,
        min_qual=min_qual,
    )
    if abs(float(params["min_indel_freq"]) - float(params["min_freq"])) > 1e-9:
        log(
            f"Warning: iVar consensus applies --min-freq ({params['min_freq']}) to indels too; "
            f"--min-indel-freq ({params['min_indel_freq']}) is ignored under --engine ivar."
        )
    consensus_path = Path(consensus_dir)
    consensus_path.mkdir(parents=True, exist_ok=True)
    consensus_fastas: list[Path] = []

    for bam in bam_files:
        bam_path = Path(bam)
        sample_name = consensus_sample_name(bam_path)
        output_prefix = consensus_path / sample_name
        cmd_mpileup = [
            "samtools",
            "mpileup",
            "-aa",
            "-A",
            "-d",
            str(max_depth),
            "-B",
            "-Q",
            "0",
            bam_path,
        ]
        cmd_ivar = [
            "ivar",
            "consensus",
            "-p",
            output_prefix,
            "-i",
            sample_name,
            "-q",
            str(params["min_qual"]),
            "-t",
            str(params["min_freq"]),
            "-m",
            str(params["min_depth"]),
            "-n",
            "N",
        ]

        pipeline = f"{command_to_string(cmd_mpileup)} | {command_to_string(cmd_ivar)}"
        run_command(["bash", "-o", "pipefail", "-c", pipeline], dryrun=dryrun, log=log)

        fasta_file = output_prefix.with_suffix(".fa")
        log(f"Consensus generated for {bam_path} with prefix {output_prefix}")
        consensus_fastas.append(fasta_file)

    return consensus_fastas


def rename_fasta_headers(fasta_file: PathInput) -> None:
    """Rename all FASTA headers to the sample name in place."""
    fasta_path = Path(fasta_file)
    sample_name = fasta_path.stem
    lines = fasta_path.read_text().splitlines(keepends=True)
    rewritten = [f">{sample_name}\n" if line.startswith(">") else line for line in lines]
    fasta_path.write_text("".join(rewritten))


def _fasta_percent_non_n(fasta_file: PathInput) -> float:
    """Compute the percentage of non-N bases in a consensus FASTA."""
    path = Path(fasta_file)
    if not path.exists():
        return 0.0
    total = 0
    non_n = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            seq = line.strip().upper()
            total += len(seq)
            non_n += len(seq) - seq.count("N")
    if total == 0:
        return 0.0
    return round((non_n / total) * 100.0, 2)


def _count_fastq_file_reads(path: Path) -> int:
    """Count reads in a single plain or gzipped FASTQ file."""
    if NATIVE_AVAILABLE and _native_mod is not None and hasattr(_native_mod, "count_fastq_fast"):
        return int(_native_mod.count_fastq_fast(str(path)))

    opener = gzip.open if path.name.lower().endswith(".gz") else open
    newlines = 0
    last_byte = b""
    with opener(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 20)
            if not chunk:
                break
            newlines += chunk.count(b"\n")
            last_byte = chunk[-1:]
    if last_byte and last_byte != b"\n":
        newlines += 1
    return newlines // 4


def count_fastq_reads(read_files: Sequence[PathInput], platform: str = "ont") -> dict[str, int]:
    """Count reads in FASTQ/FASTQ.GZ files by sample stem."""
    counts: dict[str, int] = {}
    for stem, group_reads in read_groups(read_files, platform):
        count = sum(_count_fastq_file_reads(Path(read_file)) for read_file in group_reads)
        counts[stem] = count
        counts[consensus_sample_name(stem)] = count
    return counts


def _idxstats_by_contig(bam_file: PathInput) -> tuple[int, dict[str, int]]:
    """Return (total_records, {contig: mapped_count}) from samtools idxstats."""
    result = subprocess.run(
        ["samtools", "idxstats", str(bam_file)],
        capture_output=True,
        text=True,
        check=True,
    )
    total = 0
    mapped_by_contig: dict[str, int] = {}
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 4:
            continue
        contig = fields[0]
        mapped = int(fields[2])
        unmapped = int(fields[3])
        total += mapped + unmapped
        if contig != "*":
            mapped_by_contig[contig] = mapped
    return total, mapped_by_contig


def fast_mapped_reads(bam_file: PathInput) -> int:
    """Count mapped reads, preferring indexed BAM stats when available."""
    result = subprocess.run(
        ["samtools", "idxstats", str(bam_file)],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        result = subprocess.run(
            ["samtools", "view", "-c", "-F", "4", str(bam_file)],
            capture_output=True,
            text=True,
            check=True,
        )
        return int(result.stdout.strip() or 0)

    mapped = 0
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[0] != "*":
            mapped += int(fields[2])
    return mapped


def _write_mapping_report_rows(
    report_csv: PathInput,
    rows: Sequence[Mapping[str, object]],
    *,
    log: LogFn = print,
) -> Path:
    report_path = Path(report_csv)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with report_path.open("w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=["sample", "mapped_reads", "percentage_mapped"])
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "sample": row["sample"],
                    "mapped_reads": row["mapped_reads"],
                    "percentage_mapped": f"{float(row['percentage_mapped']):.2f}",
                }
            )
    log(f"Mapping report saved to {report_path}")
    return report_path


def _write_primer_dropout_report(
    dropout_csv: PathInput,
    rows: Sequence[Mapping[str, object]],
    *,
    min_depth: int,
    log: LogFn = print,
) -> Path:
    dropout_path = Path(dropout_csv)
    dropout_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["sample", "primer", "contig", "start", "end", "strand", "read_count", "status"]
    with dropout_path.open("w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            rc = int(row["read_count"])
            if rc == 0:
                status = "dropout"
            elif rc < min_depth:
                status = "low"
            else:
                status = "ok"
            writer.writerow(
                {
                    "sample": row["sample"],
                    "primer": row["primer"],
                    "contig": row["contig"],
                    "start": row["start"],
                    "end": row["end"],
                    "strand": row["strand"],
                    "read_count": rc,
                    "status": status,
                }
            )
    log(f"Primer dropout report saved to {dropout_path}")
    return dropout_path


def _generate_mapping_report_with_stats(
    mapped_files: Sequence[PathInput],
    report_csv: PathInput,
    *,
    total_reads_by_sample: Mapping[str, int] | None = None,
    mapped_reads_by_sample: Mapping[str, int] | None = None,
    report_mode: str = "flagstat",
    dryrun: bool = False,
    log: LogFn = print,
) -> tuple[Path, list[dict[str, object]]]:
    report_path = Path(report_csv)
    report_path.parent.mkdir(parents=True, exist_ok=True)

    if dryrun:
        log(f"[DRYRUN] Would generate mapping report at {report_path} for files: {list(mapped_files)}")
        return report_path, []

    rows: list[dict[str, object]] = []
    for bam in mapped_files:
        bam_path = Path(bam)
        sample = consensus_sample_name(bam_path)
        total_reads = total_reads_by_sample.get(sample) if total_reads_by_sample else None
        precomputed_mapped = mapped_reads_by_sample.get(sample) if mapped_reads_by_sample else None

        if report_mode in {"idxstats", "auto"} and total_reads is not None:
            mapped_reads = precomputed_mapped if precomputed_mapped is not None else fast_mapped_reads(bam_path)
        else:
            result = subprocess.run(
                ["samtools", "flagstat", str(bam_path)],
                capture_output=True,
                text=True,
                check=True,
            )
            mapped_reads = None
            for line in result.stdout.splitlines():
                if "in total" in line:
                    total_reads = int(line.split()[0])
                if "mapped (" in line:
                    mapped_reads = int(line.split()[0])
                    break
        if total_reads and mapped_reads is not None:
            percentage = (mapped_reads / total_reads) * 100.0
        else:
            percentage = 0.0
        mapped_val = int(mapped_reads) if mapped_reads is not None else 0
        rows.append(
            {
                "sample": sample,
                "mapped_reads": mapped_val,
                "percentage_mapped": round(percentage, 2),
            }
        )
        log(f"Report entry for {sample}: {mapped_val} mapped ({percentage:.2f}%)")

    _write_mapping_report_rows(report_path, rows, log=log)
    return report_path, rows


def generate_mapping_report(
    mapped_files: Sequence[PathInput],
    report_csv: PathInput,
    *,
    total_reads_by_sample: Mapping[str, int] | None = None,
    mapped_reads_by_sample: Mapping[str, int] | None = None,
    report_mode: str = "flagstat",
    dryrun: bool = False,
    log: LogFn = print,
) -> Path:
    """Generate a CSV report with read mapping counts from idxstats or samtools flagstat."""
    report_path, _ = _generate_mapping_report_with_stats(
        mapped_files,
        report_csv,
        total_reads_by_sample=total_reads_by_sample,
        mapped_reads_by_sample=mapped_reads_by_sample,
        report_mode=report_mode,
        dryrun=dryrun,
        log=log,
    )
    return report_path


def _assemble_sample_native(
    processed_reads: Sequence[Path],
    segments: Sequence[Segment],
    output_path: Path,
    *,
    skip_masking: bool,
    params: Mapping[str, int | float],
    threads: int,
    platform: str,
    use_index: bool,
    index_dir: Path,
    min_mapq: int,
    max_depth: int,
    min_trimmed_len: int,
    include_reads_without_primers: bool,
    keep_bams: bool,
    separate_bams: bool = False,
    dryrun: bool,
    log: LogFn,
) -> tuple[list[SegmentResult], Path | None]:
    """Stream minimap2 SAM directly into the native C++ primer-trimming & pileup engine."""
    if not dryrun and (not NATIVE_AVAILABLE or _native_mod is None):
        raise RuntimeError(
            "Native C++ engine (snvler._native) is not available. "
            "Build the extension with `python -m pip install -e .` or pass `engine='ivar'`."
        )

    if len(segments) > 1:
        mapping_ref_source = write_combined_reference(
            segments,
            combined_reference_path(segments, index_dir),
            dryrun=dryrun,
            log=log,
        )
    else:
        mapping_ref_source = Path(segments[0].reference)

    preset = minimap2_preset(platform)
    ref_for_mapping = mapping_reference(
        mapping_ref_source,
        use_index=use_index,
        index_dir=index_dir,
        preset=preset,
        dryrun=dryrun,
        log=log,
    )

    references: list[tuple[str, str, str]] = []
    primers: list[tuple[str, int, int, str, str]] = []
    primers_by_segment: dict[str, tuple[int, list[tuple[str, int, int, str, str]]]] = {
        seg.name: (0, []) for seg in segments
    }
    if not dryrun:
        for segment in segments:
            contig_id, seq_upper = _load_reference_record(segment.reference)
            references.append((segment.name, contig_id, seq_upper))
            if not skip_masking and segment.primer_bed is not None:
                offset = len(primers)
                seg_primers = _load_primer_bed(segment.primer_bed, contig_filter=contig_id, log=log)
                primers_by_segment[segment.name] = (offset, seg_primers)
                primers.extend(seg_primers)

    has_any_primers = (not skip_masking) and any(seg.primer_bed is not None for seg in segments)
    effective_skip_masking = skip_masking or (not has_any_primers)
    groups = read_groups(processed_reads, platform)

    seg_consensus_fastas: dict[str, list[Path]] = {seg.name: [] for seg in segments}
    seg_bams: dict[str, list[Path]] = {seg.name: [] for seg in segments}
    seg_report_rows: dict[str, list[dict[str, object]]] = {seg.name: [] for seg in segments}
    seg_dropout_rows: dict[str, list[dict[str, object]]] = {seg.name: [] for seg in segments}
    seg_metrics: dict[str, list[dict[str, float | int]]] = {seg.name: [] for seg in segments}
    last_combined_bam: Path | None = None

    for sample_base, read_paths in groups:
        sample_name = consensus_sample_name(sample_base)
        consensus_paths: dict[str, str] = {}
        for segment in segments:
            seg_cons_dir = output_path / "Consensus" / segment.name
            seg_cons_dir.mkdir(parents=True, exist_ok=True)
            fa_path = seg_cons_dir / f"{sample_name}.fa"
            consensus_paths[segment.name] = str(fa_path)
            seg_consensus_fastas[segment.name].append(fa_path)

        mm_cmd = [
            "minimap2",
            "-t",
            str(threads),
            "-ax",
            preset,
            str(ref_for_mapping),
            *(str(p) for p in read_paths),
        ]

        combined_bam: Path | None = None
        sort_cmd: list[str] | None = None
        if keep_bams:
            if separate_bams:
                bam_dir = output_path / "Mapping" / segments[0].name
                bam_dir.mkdir(parents=True, exist_ok=True)
                combined_bam = bam_dir / f"{sample_base}_mapped.bam"
            else:
                bam_dir = output_path / "Mapping" / "_combined"
                bam_dir.mkdir(parents=True, exist_ok=True)
                combined_bam = bam_dir / f"{sample_base}_combined_mapped.bam"
                last_combined_bam = combined_bam
            sort_cmd = [
                "samtools",
                "sort",
                "-@",
                str(threads),
                "-l",
                "1",
                "--write-index",
                "-o",
                f"{combined_bam}##idx##{combined_bam}.bai",
                "-",
            ]
            for segment in segments:
                seg_bams[segment.name].append(combined_bam)

        if dryrun:
            mm_str = command_to_string(mm_cmd)
            native_desc = (
                f"snvler-native-stream --sample {shlex.quote(sample_name)} "
                f"--min-depth {params['min_depth']} --min-freq {params['min_freq']} "
                f"--min-indel-freq {params['min_indel_freq']} --min-qual {params['min_qual']} "
                f"--min-trimmed-len {min_trimmed_len}"
            )
            if effective_skip_masking:
                native_desc += " --skip-masking"
            if sort_cmd is not None:
                log(f"[DRYRUN] {mm_str} | {native_desc} | {command_to_string(sort_cmd)}")
            else:
                log(f"[DRYRUN] {mm_str} | {native_desc}")
            continue

        def _cleanup_sample_outputs() -> None:
            for fa_str in consensus_paths.values():
                Path(fa_str).unlink(missing_ok=True)
            if combined_bam is not None:
                combined_bam.unlink(missing_ok=True)
                Path(f"{combined_bam}.bai").unlink(missing_ok=True)

        mm_proc: subprocess.Popen[bytes] | None = None
        sort_proc: subprocess.Popen[bytes] | None = None
        mm_rc = 0
        sort_rc = 0
        mm_err_text = ""
        sort_err_text = ""
        failed = False
        with (
            tempfile.TemporaryFile() as mm_stderr,
            tempfile.TemporaryFile() as sort_stderr,
        ):
            try:
                mm_proc = subprocess.Popen(
                    mm_cmd,
                    stdout=subprocess.PIPE,
                    stderr=mm_stderr,
                    bufsize=0,
                )
                sam_out_fd = -1
                if sort_cmd is not None:
                    sort_proc = subprocess.Popen(
                        sort_cmd,
                        stdin=subprocess.PIPE,
                        stderr=sort_stderr,
                        bufsize=0,
                    )
                    assert sort_proc.stdin is not None
                    sam_out_fd = sort_proc.stdin.fileno()

                assert mm_proc.stdout is not None
                native_stats = _native_mod.stream_assemble(
                    mm_proc.stdout.fileno(),
                    references,
                    primers,
                    consensus_paths,
                    sample_name,
                    min_depth=int(params["min_depth"]),
                    min_freq=float(params["min_freq"]),
                    min_indel_freq=float(params["min_indel_freq"]),
                    min_qual=int(params["min_qual"]),
                    min_mapq=int(min_mapq),
                    max_depth=int(max_depth),
                    min_trimmed_len=int(min_trimmed_len),
                    include_reads_without_primers=bool(include_reads_without_primers),
                    skip_masking=bool(effective_skip_masking),
                    sam_out_fd=sam_out_fd,
                )
            except BaseException:
                failed = True
                if mm_proc is not None and mm_proc.poll() is None:
                    mm_proc.terminate()
                if sort_proc is not None and sort_proc.poll() is None:
                    sort_proc.terminate()
                raise
            finally:
                if mm_proc is not None and mm_proc.stdout is not None:
                    try:
                        mm_proc.stdout.close()
                    except OSError:
                        pass
                if sort_proc is not None and sort_proc.stdin is not None:
                    try:
                        sort_proc.stdin.close()
                    except OSError:
                        pass
                if mm_proc is not None:
                    mm_rc = mm_proc.wait()
                if sort_proc is not None:
                    sort_rc = sort_proc.wait()
                mm_stderr.seek(0)
                mm_err_text = mm_stderr.read().decode("utf-8", errors="replace").strip()
                sort_stderr.seek(0)
                sort_err_text = sort_stderr.read().decode("utf-8", errors="replace").strip()
                if failed:
                    _cleanup_sample_outputs()

        if mm_rc != 0:
            _cleanup_sample_outputs()
            raise subprocess.CalledProcessError(mm_rc, mm_cmd, stderr=mm_err_text)
        if sort_proc is not None and sort_rc != 0:
            _cleanup_sample_outputs()
            raise subprocess.CalledProcessError(sort_rc, sort_cmd, stderr=sort_err_text)

        seg_stats_map = native_stats.get("segments", {})
        primer_counts_raw = native_stats.get("primer_counts", [])

        for segment in segments:
            s_stats = seg_stats_map.get(segment.name, {})
            mapped_reads = int(s_stats.get("mapped_reads", 0))
            percentage_mapped = round(float(s_stats.get("percentage_mapped", 0.0)), 2)
            mean_depth = round(float(s_stats.get("mean_depth", 0.0)), 2)
            percent_non_n = round(float(s_stats.get("percent_non_n", 0.0)), 2)

            seg_report_rows[segment.name].append(
                {
                    "sample": sample_name,
                    "mapped_reads": mapped_reads,
                    "percentage_mapped": percentage_mapped,
                }
            )
            seg_metrics[segment.name].append(
                {
                    "mapped_reads": mapped_reads,
                    "percentage_mapped": percentage_mapped,
                    "mean_depth": mean_depth,
                    "percent_non_n": percent_non_n,
                }
            )
            log(
                f"Native assembly for {sample_name} [{segment.name}]: "
                f"{mapped_reads} mapped ({percentage_mapped:.2f}%), "
                f"mean depth {mean_depth:.1f}x, {percent_non_n:.2f}% non-N"
            )

            if not effective_skip_masking and segment.primer_bed is not None:
                p_offset, seg_primers = primers_by_segment[segment.name]
                for p_idx, (p_contig, p_start, p_end, p_name, p_strand) in enumerate(seg_primers):
                    count_idx = p_offset + p_idx
                    read_count = int(primer_counts_raw[count_idx]) if count_idx < len(primer_counts_raw) else 0
                    seg_dropout_rows[segment.name].append(
                        {
                            "sample": sample_name,
                            "primer": p_name,
                            "contig": p_contig,
                            "start": p_start,
                            "end": p_end,
                            "strand": p_strand,
                            "read_count": read_count,
                        }
                    )

    segment_results: list[SegmentResult] = []
    reports_dir = output_path / "Reports"
    reports_dir.mkdir(parents=True, exist_ok=True)

    for segment in segments:
        seg_mapping_dir = output_path / "Mapping" / segment.name
        seg_consensus_dir = output_path / "Consensus" / segment.name
        seg_report = reports_dir / f"{segment.name}_mapping_report.csv"
        has_seg_primers = (not effective_skip_masking) and (segment.primer_bed is not None)
        seg_dropout = reports_dir / f"{segment.name}_primer_dropout.csv" if has_seg_primers else None

        if dryrun:
            log(f"[DRYRUN] Would generate mapping report at {seg_report}")
            if seg_dropout is not None:
                log(f"[DRYRUN] Would generate primer dropout report at {seg_dropout}")
            mean_depth_val = None
            percent_non_n_val = None
            mapped_reads_val = None
            percentage_mapped_val = None
        else:
            _write_mapping_report_rows(seg_report, seg_report_rows[segment.name], log=log)
            if seg_dropout is not None:
                _write_primer_dropout_report(
                    seg_dropout,
                    seg_dropout_rows[segment.name],
                    min_depth=int(params["min_depth"]),
                    log=log,
                )
            metrics_list = seg_metrics[segment.name]
            if len(metrics_list) == 1:
                m = metrics_list[0]
                mapped_reads_val = int(m["mapped_reads"])
                percentage_mapped_val = float(m["percentage_mapped"])
                mean_depth_val = float(m["mean_depth"])
                percent_non_n_val = float(m["percent_non_n"])
            elif metrics_list:
                n = len(metrics_list)
                mapped_reads_val = sum(int(m["mapped_reads"]) for m in metrics_list)
                percentage_mapped_val = round(sum(float(m["percentage_mapped"]) for m in metrics_list) / n, 2)
                mean_depth_val = round(sum(float(m["mean_depth"]) for m in metrics_list) / n, 2)
                percent_non_n_val = round(sum(float(m["percent_non_n"]) for m in metrics_list) / n, 2)
            else:
                mapped_reads_val = 0
                percentage_mapped_val = 0.0
                mean_depth_val = 0.0
                percent_non_n_val = 0.0

        segment_results.append(
            SegmentResult(
                segment=segment,
                mapping_dir=seg_mapping_dir,
                consensus_dir=seg_consensus_dir,
                report_csv=seg_report,
                mapped_bams=list(seg_bams[segment.name]),
                consensus_bams=list(seg_bams[segment.name]),
                consensus_fastas=list(seg_consensus_fastas[segment.name]),
                mean_depth=mean_depth_val,
                percent_non_n=percent_non_n_val,
                mapped_reads=mapped_reads_val,
                percentage_mapped=percentage_mapped_val,
                primer_dropout_csv=seg_dropout,
            )
        )

    return segment_results, last_combined_bam


def assemble_sample(
    input_reads: Sequence[PathInput],
    segments: Sequence[Segment],
    output_dir: PathInput,
    *,
    skip_qc: bool = False,
    skip_masking: bool = False,
    stringent: bool = False,
    combined_reference: bool | None = None,
    threads: int | None = None,
    platform: str = "ont",
    use_index: bool = True,
    index_dir: PathInput | None = None,
    report_mode: str = "auto",
    engine: str = "auto",
    qc_tool: str = "auto",
    qc_min_qual: float = 7.0,
    qc_min_length: int = 50,
    min_depth: int | None = None,
    min_freq: float | None = None,
    min_indel_freq: float | None = None,
    min_qual: int | None = None,
    min_mapq: int = DEFAULT_MIN_MAPQ,
    max_depth: int = DEFAULT_MAX_DEPTH,
    min_trimmed_len: int = DEFAULT_MIN_TRIMMED_LEN,
    include_reads_without_primers: bool = True,
    keep_bams: bool = False,
    dryrun: bool = False,
    log: LogFn = print,
) -> AssemblyResult:
    """Run the assembly workflow for one sample or one set of input read files."""
    if not input_reads:
        raise ValueError("At least one input read file is required.")
    if not segments:
        raise ValueError("At least one segment is required.")

    report_mode_norm = report_mode.lower().strip()
    if report_mode_norm not in REPORT_MODE_CHOICES:
        choices = ", ".join(REPORT_MODE_CHOICES)
        raise ValueError(f"Unsupported report_mode '{report_mode}'. Choose one of: {choices}.")

    platform = normalize_platform(platform)
    resolved_engine = resolve_engine(engine)
    resolved_threads = 1 if (dryrun and threads is None) else default_threads(threads)
    params = resolve_consensus_params(
        stringent=stringent,
        min_depth=min_depth,
        min_freq=min_freq,
        min_indel_freq=min_indel_freq,
        min_qual=min_qual,
    )

    read_groups(input_reads, platform)
    input_paths = [Path(read_file) for read_file in input_reads]
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    qc_dir = output_path / "QCReports"
    qc_dir.mkdir(parents=True, exist_ok=True)
    effective_index_dir = Path(index_dir) if index_dir else output_path / ".snvler_cache"
    segments = _expand_multirecord_segments(segments, effective_index_dir, dryrun=dryrun, log=log)
    resolved_combined = (len(segments) > 1) if combined_reference is None else bool(combined_reference)

    qc_summaries: list[dict] = []
    if skip_qc:
        log("Skipping quality control...")
        processed_reads = input_paths
    else:
        from .qc import run_qc_and_trim

        processed_reads, qc_summaries = run_qc_and_trim(
            input_paths,
            qc_dir,
            platform=platform,
            qc_tool=qc_tool,
            threads=resolved_threads,
            min_qual=qc_min_qual,
            min_length=qc_min_length,
            dryrun=dryrun,
            log=log,
        )

    result = AssemblyResult(
        input_reads=input_paths,
        output_dir=output_path,
        qc_dir=qc_dir,
        processed_reads=processed_reads,
        engine=resolved_engine,
        qc_summaries=qc_summaries,
    )

    if resolved_engine == "native":
        if not resolved_combined and len(segments) > 1:
            all_seg_results: list[SegmentResult] = []
            for segment in segments:
                seg_results, _ = _assemble_sample_native(
                    processed_reads,
                    [segment],
                    output_path,
                    skip_masking=skip_masking,
                    params=params,
                    threads=resolved_threads,
                    platform=platform,
                    use_index=use_index,
                    index_dir=effective_index_dir,
                    min_mapq=min_mapq,
                    max_depth=max_depth,
                    min_trimmed_len=min_trimmed_len,
                    include_reads_without_primers=include_reads_without_primers,
                    keep_bams=keep_bams,
                    separate_bams=True,
                    dryrun=dryrun,
                    log=log,
                )
                all_seg_results.extend(seg_results)
            result.segment_results = all_seg_results
            result.combined_bam = None
            return result

        segment_results, combined_bam = _assemble_sample_native(
            processed_reads,
            segments,
            output_path,
            skip_masking=skip_masking,
            params=params,
            threads=resolved_threads,
            platform=platform,
            use_index=use_index,
            index_dir=effective_index_dir,
            min_mapq=min_mapq,
            max_depth=max_depth,
            min_trimmed_len=min_trimmed_len,
            include_reads_without_primers=include_reads_without_primers,
            keep_bams=keep_bams,
            dryrun=dryrun,
            log=log,
        )
        result.segment_results = segment_results
        result.combined_bam = combined_bam
        return result

    # iVar engine path
    resolved_report_mode = "idxstats" if report_mode_norm == "auto" else report_mode_norm
    combined_mapped_files: dict[str, list[Path]] | None = None
    total_reads_by_sample: dict[str, int] | None = None
    mapped_by_segment_and_sample: dict[str, dict[str, int]] = {}

    if resolved_combined:
        combined_mapped_files = run_combined_mapping(
            processed_reads,
            segments,
            output_path,
            threads=resolved_threads,
            platform=platform,
            use_index=use_index,
            index_dir=effective_index_dir,
            dryrun=dryrun,
            log=log,
        )
        groups = read_groups(processed_reads, platform)
        combined_bams = [
            output_path / "Mapping" / "_combined" / f"{sample_base}_combined_mapped.bam"
            for sample_base, _ in groups
        ]
        if combined_bams:
            result.combined_bam = combined_bams[-1]
        if resolved_report_mode == "idxstats" and not dryrun:
            total_reads_by_sample = {}
            contig_by_seg = {seg.name: segment_contig(seg) for seg in segments}
            mapped_by_segment_and_sample = {seg.name: {} for seg in segments}
            for (sample_base, _), cbam in zip(groups, combined_bams):
                sample_name = consensus_sample_name(sample_base)
                total_records, by_contig = _idxstats_by_contig(cbam)
                total_reads_by_sample[sample_name] = total_records
                total_reads_by_sample[sample_base] = total_records
                for seg_name, contig in contig_by_seg.items():
                    mapped_by_segment_and_sample[seg_name][sample_name] = by_contig.get(contig, 0)
    elif resolved_report_mode == "idxstats" and not dryrun:
        total_reads_by_sample = count_fastq_reads(processed_reads, platform)

    seg_workers = min(len(segments), max(1, resolved_threads)) if (not dryrun and len(segments) > 1) else 1
    seg_threads = resolved_threads if dryrun else max(1, resolved_threads // seg_workers)

    def _process_segment_ivar(segment: Segment) -> SegmentResult:
        log(f"Processing segment: {segment.name}")
        segment_mapping_dir = output_path / "Mapping" / segment.name
        segment_consensus_dir = output_path / "Consensus" / segment.name
        segment_report = output_path / "Reports" / f"{segment.name}_mapping_report.csv"

        if combined_mapped_files is None:
            mapped_files = run_mapping(
                processed_reads,
                segment.reference,
                segment_mapping_dir,
                threads=seg_threads,
                platform=platform,
                use_index=use_index,
                index_dir=effective_index_dir,
                dryrun=dryrun,
                log=log,
            )
        else:
            mapped_files = combined_mapped_files[segment.name]

        if skip_masking or segment.primer_bed is None:
            log(f"Skipping masking step for segment {segment.name}")
            consensus_bams = mapped_files
        else:
            consensus_bams = primer_masking(
                mapped_files,
                segment.primer_bed,
                threads=seg_threads,
                min_trimmed_len=min_trimmed_len,
                dryrun=dryrun,
                log=log,
            )
            log(f"Masking completed for segment {segment.name}")

        consensus_fastas = call_consensus(
            consensus_bams,
            segment.reference,
            segment_consensus_dir,
            stringent=stringent,
            min_depth=int(params["min_depth"]),
            min_freq=float(params["min_freq"]),
            min_indel_freq=float(params["min_indel_freq"]),
            min_qual=int(params["min_qual"]),
            max_depth=max_depth,
            dryrun=dryrun,
            log=log,
        )
        _, report_rows = _generate_mapping_report_with_stats(
            mapped_files,
            segment_report,
            total_reads_by_sample=total_reads_by_sample,
            mapped_reads_by_sample=mapped_by_segment_and_sample.get(segment.name),
            report_mode=resolved_report_mode,
            dryrun=dryrun,
            log=log,
        )

        mapped_reads_val: int | None = None
        percentage_mapped_val: float | None = None
        percent_non_n_val: float | None = None
        if not dryrun:
            if len(report_rows) == 1:
                mapped_reads_val = int(report_rows[0]["mapped_reads"])
                percentage_mapped_val = float(report_rows[0]["percentage_mapped"])
            elif report_rows:
                mapped_reads_val = sum(int(r["mapped_reads"]) for r in report_rows)
                percentage_mapped_val = round(
                    sum(float(r["percentage_mapped"]) for r in report_rows) / len(report_rows), 2
                )
            if len(consensus_fastas) == 1:
                percent_non_n_val = _fasta_percent_non_n(consensus_fastas[0])
            elif consensus_fastas:
                percent_non_n_val = round(
                    sum(_fasta_percent_non_n(fa) for fa in consensus_fastas) / len(consensus_fastas), 2
                )

        return SegmentResult(
            segment=segment,
            mapping_dir=segment_mapping_dir,
            consensus_dir=segment_consensus_dir,
            report_csv=segment_report,
            mapped_bams=mapped_files,
            consensus_bams=consensus_bams,
            consensus_fastas=consensus_fastas,
            mean_depth=None,
            percent_non_n=percent_non_n_val,
            mapped_reads=mapped_reads_val,
            percentage_mapped=percentage_mapped_val,
        )

    if seg_workers > 1:
        with ThreadPoolExecutor(max_workers=seg_workers) as executor:
            result.segment_results = list(executor.map(_process_segment_ivar, segments))
    else:
        result.segment_results = [_process_segment_ivar(segment) for segment in segments]

    return result
