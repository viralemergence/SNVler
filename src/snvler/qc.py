from __future__ import annotations

import csv
import gzip
import json
import math
import shlex
import shutil
from pathlib import Path
from typing import Any, Sequence

from .assembly import (
    LogFn,
    PathInput,
    is_ont_platform,
    is_paired_platform,
    normalize_platform,
    paired_sample_stem,
    run_command,
    sample_stem,
)

QC_TOOL_CHOICES = ("auto", "builtin", "chopper", "fastp", "legacy")

SUMMARY_FIELDS = (
    "sample",
    "input_file",
    "output_file",
    "tool",
    "platform",
    "input_reads",
    "input_bases",
    "output_reads",
    "output_bases",
    "mean_length",
    "median_length",
    "n50",
    "mean_quality",
    "q10_pct",
    "q20_pct",
    "q30_pct",
    "gc_pct",
)

# Classify Phred+33 ASCII bytes into <Q10 (0), Q10..Q19 (1), Q20..Q29 (2), >=Q30 (3).
_Q_CLASS_TABLE = bytes(
    0 if b < 43 else (1 if b < 53 else (2 if b < 63 else 3))
    for b in range(256)
)
# Phred+33 base error probability lookup table matching _native.fastq_qc_and_trim.
_PHRED_ERR_TABLE = tuple(
    10.0 ** (-min(max(c - 33, 0), 93) / 10.0)
    for c in range(256)
)
_FLUSH_THRESHOLD = 4 * 1024 * 1024


def _get_native_module() -> Any | None:
    try:
        from . import _native
    except ImportError:
        return None
    if getattr(_native, "NATIVE_AVAILABLE", False) and hasattr(_native, "fastq_qc_and_trim"):
        return _native
    return None


def detect_qc_tools() -> dict[str, str | None]:
    """Check availability of external QC/trimming tools and the built-in backend."""
    native = _get_native_module()
    return {
        "chopper": shutil.which("chopper"),
        "fastp": shutil.which("fastp"),
        "nanoQC": shutil.which("nanoQC"),
        "porechop": shutil.which("porechop"),
        "builtin": "native" if native is not None else "python",
    }


def resolve_qc_tool(qc_tool: str, platform: str = "ont") -> str:
    """Validate and resolve a QC tool choice (including 'auto') for a platform."""
    tool = qc_tool.strip().lower()
    if tool not in QC_TOOL_CHOICES:
        choices = ", ".join(QC_TOOL_CHOICES)
        raise ValueError(f"Unsupported qc_tool '{qc_tool}'. Choose one of: {choices}.")

    norm_platform = normalize_platform(platform)
    if tool != "auto":
        return tool

    available = detect_qc_tools()
    if is_ont_platform(norm_platform):
        if available["chopper"]:
            return "chopper"
        if available["fastp"]:
            return "fastp"
        return "builtin"

    if available["fastp"]:
        return "fastp"
    return "builtin"


def _open_fastq_read(path: Path):
    with path.open("rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rb")
    return path.open("rb", buffering=1 << 20)


def _open_fastq_write(path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "wb", compresslevel=1)
    return path.open("wb", buffering=1 << 20)


class _QcAccumulator:
    """Bounded-memory streaming accumulator matching _native.fastq_qc_and_trim metrics."""

    __slots__ = (
        "input_reads",
        "input_bases",
        "output_reads",
        "output_bases",
        "stat_reads",
        "stat_bases",
        "sum_read_q",
        "q10_bases",
        "q20_bases",
        "q30_bases",
        "gc_bases",
        "lengths",
        "_sbuf",
        "_qbuf",
    )

    def __init__(self) -> None:
        self.input_reads = 0
        self.input_bases = 0
        self.output_reads = 0
        self.output_bases = 0
        self.stat_reads = 0
        self.stat_bases = 0
        self.sum_read_q = 0.0
        self.q10_bases = 0
        self.q20_bases = 0
        self.q30_bases = 0
        self.gc_bases = 0
        self.lengths: list[int] = []
        self._sbuf = bytearray()
        self._qbuf = bytearray()

    def record_input(self, raw_len: int) -> None:
        self.input_reads += 1
        self.input_bases += raw_len

    def add_stat(self, seq: bytes, qual: bytes, err_sum: float) -> None:
        n = len(seq)
        self.stat_reads += 1
        self.stat_bases += n
        self.lengths.append(n)
        if n > 0:
            self.sum_read_q += -10.0 * math.log10(err_sum / n)
            self._sbuf.extend(seq)
            self._qbuf.extend(qual)
            if len(self._sbuf) >= _FLUSH_THRESHOLD:
                self.flush()

    def flush(self) -> None:
        if not self._sbuf:
            return
        sbuf = self._sbuf
        self.gc_bases += (
            sbuf.count(b"G")
            + sbuf.count(b"C")
            + sbuf.count(b"g")
            + sbuf.count(b"c")
        )
        cls = self._qbuf.translate(_Q_CLASS_TABLE)
        c1 = cls.count(1)
        c2 = cls.count(2)
        c3 = cls.count(3)
        self.q30_bases += c3
        self.q20_bases += c2 + c3
        self.q10_bases += c1 + c2 + c3
        sbuf.clear()
        self._qbuf.clear()

    def finalize(self, *, has_output: bool) -> dict[str, int | float]:
        self.flush()
        in_reads = self.input_reads
        in_bases = self.input_bases
        out_reads = self.output_reads if has_output else in_reads
        out_bases = self.output_bases if has_output else in_bases
        stat_reads = self.stat_reads
        stat_bases = self.stat_bases

        if stat_reads == 0:
            return {
                "input_reads": in_reads,
                "input_bases": in_bases,
                "output_reads": out_reads,
                "output_bases": out_bases,
                "mean_length": 0.0,
                "median_length": 0.0,
                "n50": 0,
                "mean_quality": 0.0,
                "q10_pct": 0.0,
                "q20_pct": 0.0,
                "q30_pct": 0.0,
                "gc_pct": 0.0,
            }

        lengths = self.lengths
        lengths.sort()
        mid = stat_reads // 2
        if stat_reads & 1:
            median_length = float(lengths[mid])
        else:
            median_length = 0.5 * (lengths[mid - 1] + lengths[mid])

        cum = 0
        n50 = 0
        for length in reversed(lengths):
            cum += length
            if cum * 2 >= stat_bases:
                n50 = length
                break

        inv_bases = (100.0 / stat_bases) if stat_bases > 0 else 0.0
        return {
            "input_reads": in_reads,
            "input_bases": in_bases,
            "output_reads": out_reads,
            "output_bases": out_bases,
            "mean_length": stat_bases / stat_reads,
            "median_length": median_length,
            "n50": n50,
            "mean_quality": self.sum_read_q / stat_reads,
            "q10_pct": self.q10_bases * inv_bases,
            "q20_pct": self.q20_bases * inv_bases,
            "q30_pct": self.q30_bases * inv_bases,
            "gc_pct": self.gc_bases * inv_bases,
        }


def _evaluate_read(
    seq: bytes,
    qual: bytes,
    *,
    want_trim: bool,
    min_qual: float,
    min_length: int,
    max_length: int,
    headcrop: int,
    tailcrop: int,
) -> tuple[bytes, bytes, float, tuple[bytes, bytes, float] | None]:
    """Compute read length/error sum and optionally evaluate cropped/filtered read."""
    err_get = _PHRED_ERR_TABLE.__getitem__
    raw_len = len(seq)
    if len(qual) < raw_len:
        raw_len = len(qual)
    if len(seq) != raw_len:
        seq = seq[:raw_len]
    if len(qual) != raw_len:
        qual = qual[:raw_len]

    if not want_trim:
        read_err = sum(map(err_get, qual))
        return seq, qual, read_err, None

    if raw_len <= headcrop + tailcrop:
        return seq, qual, 0.0, None

    if headcrop == 0 and tailcrop == 0:
        tseq = seq
        tqual = qual
        tlen = raw_len
    else:
        crop_end = raw_len - tailcrop
        tseq = seq[headcrop:crop_end]
        tqual = qual[headcrop:crop_end]
        tlen = crop_end - headcrop

    if tlen < min_length or (max_length > 0 and tlen > max_length):
        return seq, qual, 0.0, None

    crop_err = sum(map(err_get, tqual))
    trimmed_q = -10.0 * math.log10(crop_err / tlen)
    if trimmed_q < min_qual:
        return seq, qual, 0.0, None

    return seq, qual, crop_err, (tseq, tqual, crop_err)


def _python_fastq_qc_and_trim(
    input_path: PathInput,
    *,
    output_path: PathInput | None = None,
    min_qual: float = 7.0,
    min_length: int = 50,
    max_length: int = 0,
    headcrop: int = 0,
    tailcrop: int = 0,
) -> dict[str, int | float]:
    """Pure-Python single-pass FASTQ QC and trimming matching _native.fastq_qc_and_trim."""
    if min_length < 0 or max_length < 0 or headcrop < 0 or tailcrop < 0:
        raise ValueError("min_length, max_length, headcrop, and tailcrop must be non-negative")

    in_path = Path(input_path)
    has_output = output_path is not None
    acc = _QcAccumulator()
    out_buf = bytearray()

    out_handle = _open_fastq_write(Path(output_path)) if has_output else None
    try:
        with _open_fastq_read(in_path) as in_handle:
            rl = in_handle.readline
            while True:
                header = rl()
                if not header:
                    break
                if not header.strip():
                    continue
                seq = rl().rstrip(b"\r\n")
                plus = rl()
                qual = rl().rstrip(b"\r\n")
                if not plus:
                    break

                seq, qual, read_err, kept = _evaluate_read(
                    seq,
                    qual,
                    want_trim=has_output,
                    min_qual=min_qual,
                    min_length=min_length,
                    max_length=max_length,
                    headcrop=headcrop,
                    tailcrop=tailcrop,
                )
                acc.record_input(len(seq))

                if not has_output:
                    acc.add_stat(seq, qual, read_err)
                elif kept is not None and out_handle is not None:
                    tseq, tqual, crop_err = kept
                    acc.output_reads += 1
                    acc.output_bases += len(tseq)
                    acc.add_stat(tseq, tqual, crop_err)
                    out_buf.extend(header.rstrip(b"\r\n"))
                    out_buf.extend(b"\n")
                    out_buf.extend(tseq)
                    out_buf.extend(b"\n+\n")
                    out_buf.extend(tqual)
                    out_buf.extend(b"\n")
                    if len(out_buf) >= _FLUSH_THRESHOLD:
                        out_handle.write(out_buf)
                        out_buf.clear()

        if out_handle is not None and out_buf:
            out_handle.write(out_buf)
            out_buf.clear()
    finally:
        if out_handle is not None:
            out_handle.close()

    return acc.finalize(has_output=has_output)


def _python_paired_fastq_qc_and_trim(
    r1_path: PathInput,
    r2_path: PathInput,
    out_r1_path: PathInput,
    out_r2_path: PathInput,
    *,
    min_qual: float = 7.0,
    min_length: int = 50,
    max_length: int = 0,
    headcrop: int = 0,
    tailcrop: int = 0,
) -> tuple[dict[str, int | float], dict[str, int | float]]:
    """Filter paired-end FASTQ files synchronously so R1/R2 mate pairing is always preserved."""
    if min_length < 0 or max_length < 0 or headcrop < 0 or tailcrop < 0:
        raise ValueError("min_length, max_length, headcrop, and tailcrop must be non-negative")

    p1 = Path(r1_path)
    p2 = Path(r2_path)
    acc1 = _QcAccumulator()
    acc2 = _QcAccumulator()
    buf1 = bytearray()
    buf2 = bytearray()

    with (
        _open_fastq_read(p1) as in1,
        _open_fastq_read(p2) as in2,
        _open_fastq_write(Path(out_r1_path)) as out1,
        _open_fastq_write(Path(out_r2_path)) as out2,
    ):
        rl1 = in1.readline
        rl2 = in2.readline

        while True:
            h1 = rl1()
            while h1 and not h1.strip():
                h1 = rl1()
            h2 = rl2()
            while h2 and not h2.strip():
                h2 = rl2()

            if not h1 and not h2:
                break
            if not h1 or not h2:
                raise ValueError(f"Paired FASTQ files have different read counts: {p1} vs {p2}")

            seq1 = rl1().rstrip(b"\r\n")
            plus1 = rl1()
            qual1 = rl1().rstrip(b"\r\n")
            seq2 = rl2().rstrip(b"\r\n")
            plus2 = rl2()
            qual2 = rl2().rstrip(b"\r\n")
            if not plus1 or not plus2:
                raise ValueError(f"Truncated paired FASTQ record in {p1} / {p2}")

            seq1, qual1, _, kept1 = _evaluate_read(
                seq1,
                qual1,
                want_trim=True,
                min_qual=min_qual,
                min_length=min_length,
                max_length=max_length,
                headcrop=headcrop,
                tailcrop=tailcrop,
            )
            seq2, qual2, _, kept2 = _evaluate_read(
                seq2,
                qual2,
                want_trim=True,
                min_qual=min_qual,
                min_length=min_length,
                max_length=max_length,
                headcrop=headcrop,
                tailcrop=tailcrop,
            )
            acc1.record_input(len(seq1))
            acc2.record_input(len(seq2))

            if kept1 is None or kept2 is None:
                continue

            tseq1, tqual1, crop_err1 = kept1
            tseq2, tqual2, crop_err2 = kept2
            acc1.output_reads += 1
            acc1.output_bases += len(tseq1)
            acc1.add_stat(tseq1, tqual1, crop_err1)
            acc2.output_reads += 1
            acc2.output_bases += len(tseq2)
            acc2.add_stat(tseq2, tqual2, crop_err2)

            buf1.extend(h1.rstrip(b"\r\n"))
            buf1.extend(b"\n")
            buf1.extend(tseq1)
            buf1.extend(b"\n+\n")
            buf1.extend(tqual1)
            buf1.extend(b"\n")

            buf2.extend(h2.rstrip(b"\r\n"))
            buf2.extend(b"\n")
            buf2.extend(tseq2)
            buf2.extend(b"\n+\n")
            buf2.extend(tqual2)
            buf2.extend(b"\n")

            if len(buf1) >= _FLUSH_THRESHOLD:
                out1.write(buf1)
                buf1.clear()
                out2.write(buf2)
                buf2.clear()

        if buf1:
            out1.write(buf1)
            buf1.clear()
        if buf2:
            out2.write(buf2)
            buf2.clear()

    return acc1.finalize(has_output=True), acc2.finalize(has_output=True)


def summarize_fastq(
    input_path: PathInput,
    *,
    output_path: PathInput | None = None,
    min_qual: float = 7.0,
    min_length: int = 50,
    max_length: int = 0,
    headcrop: int = 0,
    tailcrop: int = 0,
) -> dict[str, Any]:
    """Compute FASTQ QC statistics and optionally write filtered/trimmed reads."""
    if output_path is not None:
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)

    native = _get_native_module()
    if native is not None:
        return native.fastq_qc_and_trim(
            str(input_path),
            output_path=str(output_path) if output_path is not None else None,
            min_qual=float(min_qual),
            min_length=int(min_length),
            max_length=int(max_length),
            headcrop=int(headcrop),
            tailcrop=int(tailcrop),
        )

    return _python_fastq_qc_and_trim(
        input_path,
        output_path=output_path,
        min_qual=min_qual,
        min_length=min_length,
        max_length=max_length,
        headcrop=headcrop,
        tailcrop=tailcrop,
    )


def _make_summary_record(
    sample: str,
    input_file: Path,
    output_file: Path,
    tool: str,
    platform: str,
    stats: dict[str, Any],
) -> dict[str, Any]:
    return {
        "sample": sample,
        "input_file": str(input_file),
        "output_file": str(output_file),
        "tool": tool,
        "platform": platform,
        **stats,
    }


def _write_qc_summaries(summaries: list[dict[str, Any]], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    json_path = output_dir / "qc_summary.json"
    csv_path = output_dir / "qc_summary.csv"

    with json_path.open("w") as handle:
        json.dump(summaries, handle, indent=2)
        handle.write("\n")

    extra_fields = [
        key
        for row in summaries
        for key in row
        if key not in SUMMARY_FIELDS
    ]
    fieldnames = list(SUMMARY_FIELDS) + list(dict.fromkeys(extra_fields))
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summaries)


def _summarize_external_output(
    input_file: Path,
    output_file: Path,
    *,
    raw_reads: int | None = None,
    raw_bases: int | None = None,
) -> dict[str, Any]:
    stats = summarize_fastq(output_file, output_path=None, min_qual=0.0, min_length=0)
    if raw_reads is not None and raw_bases is not None:
        stats["input_reads"] = raw_reads
        stats["input_bases"] = raw_bases
    else:
        raw_stats = summarize_fastq(input_file, output_path=None, min_qual=0.0, min_length=0)
        stats["input_reads"] = raw_stats["input_reads"]
        stats["input_bases"] = raw_stats["input_bases"]
    return stats


def _read_fastp_before_counts(fastp_json: Path) -> tuple[int | None, int | None]:
    if not fastp_json.exists():
        return None, None
    try:
        data = json.loads(fastp_json.read_text())
        before = data.get("summary", {}).get("before_filtering", {})
        reads = before.get("total_reads")
        bases = before.get("total_bases")
        if reads is not None and bases is not None:
            return int(reads), int(bases)
    except (OSError, ValueError, TypeError):
        pass
    return None, None


def run_qc_and_trim(
    input_reads: Sequence[PathInput],
    output_dir: PathInput,
    *,
    platform: str = "ont",
    qc_tool: str = "auto",
    threads: int = 1,
    min_qual: float = 7.0,
    min_length: int = 50,
    max_length: int = 0,
    headcrop: int = 0,
    tailcrop: int = 0,
    dryrun: bool = False,
    log: LogFn = print,
) -> tuple[list[Path], list[dict]]:
    """Run platform-aware QC and trimming and write JSON/CSV QC summaries."""
    if not input_reads:
        raise ValueError("At least one input read file is required.")

    norm_platform = normalize_platform(platform)
    resolved_tool = resolve_qc_tool(qc_tool, norm_platform)
    input_paths = [Path(read_file) for read_file in input_reads]
    paired = is_paired_platform(norm_platform)
    if paired and len(input_paths) != 2:
        raise ValueError("Platform 'illumina-paired' requires exactly two input read files: R1 and R2.")

    threads = max(1, int(threads))
    output_path = Path(output_dir)
    if not dryrun:
        output_path.mkdir(parents=True, exist_ok=True)

    output_files: list[Path] = []
    summaries: list[dict[str, Any]] = []

    if resolved_tool == "builtin":
        if paired:
            r1, r2 = input_paths
            pair_stem = paired_sample_stem(input_paths)
            out_r1 = output_path / f"{pair_stem}_trimmed_R1.fastq"
            out_r2 = output_path / f"{pair_stem}_trimmed_R2.fastq"
            output_files = [out_r1, out_r2]
            if dryrun:
                log(
                    f"[DRYRUN] builtin paired QC/trim: {r1}, {r2} -> {out_r1}, {out_r2} "
                    f"(min_qual={min_qual}, min_length={min_length}, max_length={max_length}, "
                    f"headcrop={headcrop}, tailcrop={tailcrop})"
                )
                return output_files, []

            stats1, stats2 = _python_paired_fastq_qc_and_trim(
                r1,
                r2,
                out_r1,
                out_r2,
                min_qual=min_qual,
                min_length=min_length,
                max_length=max_length,
                headcrop=headcrop,
                tailcrop=tailcrop,
            )
            summaries.append(_make_summary_record(sample_stem(r1), r1, out_r1, "builtin", norm_platform, stats1))
            summaries.append(_make_summary_record(sample_stem(r2), r2, out_r2, "builtin", norm_platform, stats2))
            log(
                f"Built-in paired QC complete for {pair_stem}: "
                f"{stats1['output_reads']}/{stats1['input_reads']} pairs kept"
            )
        else:
            for read_path in input_paths:
                stem = sample_stem(read_path)
                out_file = output_path / f"{stem}_trimmed.fastq"
                output_files.append(out_file)
                if dryrun:
                    log(
                        f"[DRYRUN] builtin QC/trim: {read_path} -> {out_file} "
                        f"(min_qual={min_qual}, min_length={min_length}, max_length={max_length}, "
                        f"headcrop={headcrop}, tailcrop={tailcrop})"
                    )
                    continue

                stats = summarize_fastq(
                    read_path,
                    output_path=out_file,
                    min_qual=min_qual,
                    min_length=min_length,
                    max_length=max_length,
                    headcrop=headcrop,
                    tailcrop=tailcrop,
                )
                summaries.append(_make_summary_record(stem, read_path, out_file, "builtin", norm_platform, stats))
                log(
                    f"Built-in QC complete for {read_path}: "
                    f"{stats['output_reads']}/{stats['input_reads']} reads kept "
                    f"(mean Q={stats['mean_quality']:.1f}, N50={stats['n50']})"
                )

    elif resolved_tool == "chopper":
        if paired:
            raise ValueError("qc_tool='chopper' does not support paired-end Illumina reads; use 'fastp' or 'builtin'.")

        for read_path in input_paths:
            stem = sample_stem(read_path)
            out_file = output_path / f"{stem}_trimmed.fastq"
            output_files.append(out_file)

            chopper_cmd = [
                "chopper",
                "-t",
                str(threads),
                "-q",
                str(int(min_qual)),
                "-l",
                str(min_length),
            ]
            if max_length > 0:
                chopper_cmd.extend(["--maxlength", str(max_length)])
            if headcrop > 0:
                chopper_cmd.extend(["--headcrop", str(headcrop)])
            if tailcrop > 0:
                chopper_cmd.extend(["--tailcrop", str(tailcrop)])

            chopper_str = shlex.join(chopper_cmd)
            if read_path.name.lower().endswith(".gz"):
                pipeline = f"gzip -dc {shlex.quote(str(read_path))} | {chopper_str} > {shlex.quote(str(out_file))}"
            else:
                pipeline = f"{chopper_str} < {shlex.quote(str(read_path))} > {shlex.quote(str(out_file))}"

            run_command(["bash", "-o", "pipefail", "-c", pipeline], dryrun=dryrun, log=log)
            if not dryrun:
                stats = _summarize_external_output(read_path, out_file)
                summaries.append(_make_summary_record(stem, read_path, out_file, "chopper", norm_platform, stats))
                log(
                    f"Chopper QC complete for {read_path}: "
                    f"{stats['output_reads']}/{stats['input_reads']} reads kept"
                )

    elif resolved_tool == "fastp":
        if paired:
            r1, r2 = input_paths
            pair_stem = paired_sample_stem(input_paths)
            out_r1 = output_path / f"{pair_stem}_trimmed_R1.fastq"
            out_r2 = output_path / f"{pair_stem}_trimmed_R2.fastq"
            json_report = output_path / f"{pair_stem}_fastp.json"
            html_report = output_path / f"{pair_stem}_fastp.html"
            output_files = [out_r1, out_r2]

            cmd = [
                "fastp",
                "-w",
                str(threads),
                "-i",
                str(r1),
                "-I",
                str(r2),
                "-o",
                str(out_r1),
                "-O",
                str(out_r2),
                "-q",
                str(int(min_qual)),
                "-l",
                str(min_length),
                "-j",
                str(json_report),
                "-h",
                str(html_report),
            ]
            if max_length > 0:
                cmd.extend(["--length_limit", str(max_length)])
            if headcrop > 0:
                cmd.extend(["-f", str(headcrop), "-F", str(headcrop)])
            if tailcrop > 0:
                cmd.extend(["-t", str(tailcrop), "-T", str(tailcrop)])

            run_command(cmd, dryrun=dryrun, log=log)
            if not dryrun:
                stats1 = _summarize_external_output(r1, out_r1)
                stats2 = _summarize_external_output(r2, out_r2)
                summaries.append(_make_summary_record(sample_stem(r1), r1, out_r1, "fastp", norm_platform, stats1))
                summaries.append(_make_summary_record(sample_stem(r2), r2, out_r2, "fastp", norm_platform, stats2))
                log(f"fastp paired QC complete for {pair_stem} -> {out_r1}, {out_r2}")
        else:
            for read_path in input_paths:
                stem = sample_stem(read_path)
                out_file = output_path / f"{stem}_trimmed.fastq"
                json_report = output_path / f"{stem}_fastp.json"
                html_report = output_path / f"{stem}_fastp.html"
                output_files.append(out_file)

                cmd = [
                    "fastp",
                    "-w",
                    str(threads),
                    "-i",
                    str(read_path),
                    "-o",
                    str(out_file),
                    "-q",
                    str(int(min_qual)),
                    "-l",
                    str(min_length),
                    "-j",
                    str(json_report),
                    "-h",
                    str(html_report),
                ]
                if max_length > 0:
                    cmd.extend(["--length_limit", str(max_length)])
                if headcrop > 0:
                    cmd.extend(["-f", str(headcrop)])
                if tailcrop > 0:
                    cmd.extend(["-t", str(tailcrop)])

                run_command(cmd, dryrun=dryrun, log=log)
                if not dryrun:
                    raw_reads, raw_bases = _read_fastp_before_counts(json_report)
                    stats = _summarize_external_output(
                        read_path,
                        out_file,
                        raw_reads=raw_reads,
                        raw_bases=raw_bases,
                    )
                    summaries.append(_make_summary_record(stem, read_path, out_file, "fastp", norm_platform, stats))
                    log(f"fastp QC complete for {read_path} -> {out_file}")

    elif resolved_tool == "legacy":
        if not is_ont_platform(norm_platform):
            log(f"Skipping Nanopore QC/trimming for platform '{norm_platform}'.")
            return list(input_paths), []

        for read_path in input_paths:
            stem = sample_stem(read_path)
            out_file = output_path / f"{stem}_trimmed.fastq"
            output_files.append(out_file)

            run_command(["nanoQC", "-o", output_path, read_path], dryrun=dryrun, log=log)
            log(f"QC complete for {read_path}")
            run_command(["porechop", "-i", read_path, "-o", out_file], dryrun=dryrun, log=log)
            log(f"Porechop trimming complete for {read_path}")

            if not dryrun:
                stats = _summarize_external_output(read_path, out_file)
                summaries.append(_make_summary_record(stem, read_path, out_file, "legacy", norm_platform, stats))

    if not dryrun and summaries:
        _write_qc_summaries(summaries, output_path)

    return output_files, summaries
