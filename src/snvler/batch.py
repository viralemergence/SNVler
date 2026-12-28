from __future__ import annotations

import csv
import math
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Sequence

from .assembly import (
    AssemblyResult,
    PathInput,
    SegmentResult,
    _fasta_percent_non_n,
    assemble_sample,
    build_segments,
    consensus_sample_name,
    is_paired_platform,
    normalize_platform,
    paired_sample_stem,
    sample_stem,
)

LogFn = Callable[[str], None]

_MAX_AUTO_THREADS_PER_JOB = 4
_CANONICAL_REPORT_FIELDS = (
    "sample",
    "mapped_reads",
    "percentage_mapped",
    "segment",
    "percent_non_N",
    "mean_depth",
)


@dataclass
class BatchResult:
    sample_results: list[AssemblyResult] = field(default_factory=list)
    combined_report: Path | None = None


def _is_missing(value: object) -> bool:
    if value is None:
        return True
    if isinstance(value, float):
        return math.isnan(value)
    if isinstance(value, str):
        return value.strip() == ""
    return False


def _read_excel_rows(sample_path: Path) -> tuple[list[str], list[dict[str, object]]]:
    import pandas as pd

    frame = pd.read_excel(sample_path)
    columns = [str(col) for col in frame.columns]
    rows: list[dict[str, object]] = []
    for raw_row in frame.to_dict(orient="records"):
        rows.append({str(k): (None if pd.isna(v) else v) for k, v in raw_row.items()})
    return columns, rows


def _read_sample_rows(sample_file: PathInput) -> tuple[list[str], list[dict[str, object]]]:
    sample_path = Path(sample_file)
    extension = sample_path.suffix.lower()
    if extension == ".csv":
        with sample_path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            columns = list(reader.fieldnames or [])
            rows: list[dict[str, object]] = [dict(row) for row in reader]
        return columns, rows
    if extension in {".xls", ".xlsx"}:
        return _read_excel_rows(sample_path)
    raise ValueError("Unsupported sample file type. Use CSV or Excel.")


def read_sample_file(sample_file: PathInput, column: str = "sample") -> list[str]:
    columns, rows = _read_sample_rows(sample_file)

    if column not in columns:
        raise ValueError(f"Column '{column}' not found in the sample file.")

    return [str(row[column]) for row in rows if not _is_missing(row.get(column))]


def read_paired_sample_file(
    sample_file: PathInput,
    r1_column: str = "r1",
    r2_column: str = "r2",
) -> list[tuple[str, str]]:
    columns, rows = _read_sample_rows(sample_file)

    missing_columns = [col for col in (r1_column, r2_column) if col not in columns]
    if missing_columns:
        raise ValueError(f"Column(s) not found in the sample file: {', '.join(missing_columns)}.")

    pairs: list[tuple[str, str]] = []
    for row in rows:
        r1 = row.get(r1_column)
        r2 = row.get(r2_column)
        if not _is_missing(r1) and not _is_missing(r2):
            pairs.append((str(r1), str(r2)))
    return pairs


def _resolve_cpu_budget(
    sample_count: int,
    jobs: int | None,
    threads: int | None,
    *,
    dryrun: bool = False,
) -> tuple[int, int]:
    """Choose deterministic dry-run or core-aware batch parallelism and threads."""
    if dryrun:
        effective_jobs = 1 if jobs is None else max(1, jobs)
        effective_threads = 1 if threads is None else max(1, threads)
        return effective_jobs, effective_threads

    cpus = os.cpu_count() or 1
    n_samples = max(1, sample_count)

    if jobs is None:
        if threads == 1:
            effective_jobs = min(n_samples, cpus)
        elif threads is not None:
            effective_jobs = min(n_samples, max(1, cpus // max(1, threads)))
        else:
            effective_jobs = min(n_samples, max(1, cpus // 2))
    else:
        effective_jobs = max(1, min(n_samples, jobs))

    if threads is None:
        effective_threads = min(_MAX_AUTO_THREADS_PER_JOB, max(1, cpus // effective_jobs))
    else:
        effective_threads = max(1, threads)

    return effective_jobs, effective_threads


def assemble_batch(
    sample_file: PathInput,
    output_dir: PathInput,
    *,
    references: Sequence[PathInput],
    primer_beds: Sequence[PathInput] | None = None,
    column: str = "sample",
    base_path: PathInput | None = None,
    skip_qc: bool = False,
    skip_masking: bool = False,
    stringent: bool = False,
    combined_reference: bool | None = None,
    threads: int | None = None,
    jobs: int | None = None,
    platform: str = "ont",
    r1_column: str | None = None,
    r2_column: str | None = None,
    use_index: bool = True,
    index_dir: PathInput | None = None,
    report_mode: str = "auto",
    engine: str = "auto",
    qc_tool: str = "auto",
    min_depth: int | None = None,
    min_freq: float | None = None,
    min_indel_freq: float | None = None,
    min_qual: int | None = None,
    min_trimmed_len: int = 30,
    max_depth: int = 100000,
    keep_bams: bool = False,
    dryrun: bool = False,
    log: LogFn = print,
) -> BatchResult:
    platform = normalize_platform(platform)
    if is_paired_platform(platform):
        if not (r1_column and r2_column):
            raise ValueError("Batch mode with --platform illumina-paired requires --r1-col and --r2-col.")
        sample_sets = [list(pair) for pair in read_paired_sample_file(sample_file, r1_column, r2_column)]
    else:
        sample_sets = [[sample] for sample in read_sample_file(sample_file, column)]

    segments = build_segments(references, primer_beds)
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    base = Path(base_path) if base_path else None

    effective_jobs, effective_threads = _resolve_cpu_budget(
        len(sample_sets),
        jobs,
        threads,
        dryrun=dryrun,
    )

    shared_index_dir: Path | None = None
    if use_index:
        shared_index_dir = Path(index_dir) if index_dir else output_path / ".snvler_indexes"
        shared_index_dir.mkdir(parents=True, exist_ok=True)
    elif index_dir is not None:
        shared_index_dir = Path(index_dir)

    batch_result = BatchResult()

    def resolve_sample_paths(samples: Sequence[str]) -> list[Path]:
        return [base / sample if base else Path(sample) for sample in samples]

    def sample_label(sample_paths: Sequence[Path]) -> str:
        if is_paired_platform(platform):
            return paired_sample_stem(sample_paths)
        return sample_stem(sample_paths[0])

    sample_labels = [sample_label(resolve_sample_paths(samples)) for samples in sample_sets]

    def run_one(samples: Sequence[str]) -> AssemblyResult:
        sample_paths = resolve_sample_paths(samples)
        sample_output_dir = output_path / sample_label(sample_paths)
        log(f"Running assembly for sample: {', '.join(str(path) for path in sample_paths)}")
        return assemble_sample(
            sample_paths,
            segments,
            sample_output_dir,
            skip_qc=skip_qc,
            skip_masking=skip_masking,
            stringent=stringent,
            combined_reference=combined_reference,
            threads=effective_threads,
            platform=platform,
            use_index=use_index,
            index_dir=shared_index_dir,
            report_mode=report_mode,
            engine=engine,
            qc_tool=qc_tool,
            min_depth=min_depth,
            min_freq=min_freq,
            min_indel_freq=min_indel_freq,
            min_qual=min_qual,
            min_trimmed_len=min_trimmed_len,
            max_depth=max_depth,
            keep_bams=keep_bams,
            dryrun=dryrun,
            log=log,
        )

    if effective_jobs > 1 and len(sample_sets) > 1:
        with ThreadPoolExecutor(max_workers=effective_jobs) as executor:
            batch_result.sample_results.extend(executor.map(run_one, sample_sets))
    else:
        for samples in sample_sets:
            batch_result.sample_results.append(run_one(samples))

    if len(sample_sets) > 1:
        if dryrun:
            log("[DRYRUN] Skipping combined mapping report because per-sample reports are not written.")
        else:
            batch_result.combined_report = combine_mapping_reports(
                sample_labels,
                output_path,
                sample_results=batch_result.sample_results,
                log=log,
            )

    return batch_result


def _segment_has_in_memory_metrics(seg_result: SegmentResult) -> bool:
    return (
        getattr(seg_result, "mapped_reads", None) is not None
        and getattr(seg_result, "percentage_mapped", None) is not None
        and getattr(seg_result, "percent_non_n", None) is not None
        and getattr(seg_result, "mean_depth", None) is not None
    )


def _format_percentage(value: object) -> str:
    if isinstance(value, (int, float)):
        return f"{value:.2f}"
    return str(value)


def _read_report_csv_rows(report_path: Path) -> list[dict[str, object]]:
    with report_path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def combine_mapping_reports(
    sample_names: Sequence[str],
    output_dir: PathInput,
    *,
    sample_results: Sequence[AssemblyResult] | None = None,
    log: LogFn = print,
) -> Path | None:
    output_path = Path(output_dir)
    rows: list[dict[str, object]] = []
    pending_depths: list[tuple[dict[str, object], Path | None]] = []

    if sample_results is not None:
        use_sample_names = len(sample_names) == len(sample_results)
        for index, assembly_result in enumerate(sample_results):
            sample_basename = (
                sample_stem(sample_names[index])
                if use_sample_names
                else sample_stem(assembly_result.output_dir.name)
            )
            for seg_result in assembly_result.segment_results:
                segment = seg_result.segment.name
                if _segment_has_in_memory_metrics(seg_result):
                    rows.append(
                        {
                            "sample": sample_basename,
                            "mapped_reads": getattr(seg_result, "mapped_reads"),
                            "percentage_mapped": _format_percentage(getattr(seg_result, "percentage_mapped")),
                            "segment": segment,
                            "percent_non_N": round(float(getattr(seg_result, "percent_non_n")), 2),
                            "mean_depth": round(float(getattr(seg_result, "mean_depth")), 1),
                        }
                    )
                    continue

                if not seg_result.report_csv.exists():
                    log(f"Skipping missing report file: {seg_result.report_csv}")
                    continue

                seg_pct_non_n = getattr(seg_result, "percent_non_n", None)
                seg_mean_depth = getattr(seg_result, "mean_depth", None)
                seg_fastas = getattr(seg_result, "consensus_fastas", None) or ()

                for raw_row in _read_report_csv_rows(seg_result.report_csv):
                    row_sample = str(raw_row.get("sample", "")) or None
                    row: dict[str, object] = dict(raw_row)
                    row["sample"] = sample_basename
                    row["segment"] = segment

                    if seg_pct_non_n is not None:
                        row["percent_non_N"] = round(float(seg_pct_non_n), 2)
                    else:
                        fasta_path = next((Path(p) for p in seg_fastas if Path(p).exists()), None)
                        if fasta_path is None:
                            fasta_path = _find_consensus_fasta(seg_result.consensus_dir, sample_basename, row_sample)
                        row["percent_non_N"] = _percent_non_n(fasta_path)

                    if seg_mean_depth is not None:
                        row["mean_depth"] = round(float(seg_mean_depth), 1)
                    else:
                        depth_bam = _find_depth_bam(seg_result.mapping_dir, sample_basename, row_sample)
                        if depth_bam is None:
                            for candidate in seg_result.mapped_bams:
                                if Path(candidate).exists():
                                    depth_bam = Path(candidate)
                                    break
                        pending_depths.append((row, depth_bam))

                    rows.append(row)
    else:
        for sample in sample_names:
            sample_basename = sample_stem(sample)
            out_dir = output_path / sample_basename
            reports_dir = out_dir / "Reports"
            consensus_dir = out_dir / "Consensus"
            mapping_dir = out_dir / "Mapping"

            if not reports_dir.exists():
                log(f"Skipping missing report directory: {reports_dir}")
                continue

            for report_path in sorted(reports_dir.glob("*_mapping_report.csv")):
                segment = report_path.name.removesuffix("_mapping_report.csv")
                for raw_row in _read_report_csv_rows(report_path):
                    row_sample = str(raw_row.get("sample", "")) or None
                    row = dict(raw_row)
                    row["sample"] = sample_basename
                    row["segment"] = segment
                    fasta_path = _find_consensus_fasta(consensus_dir / segment, sample_basename, row_sample)
                    row["percent_non_N"] = _percent_non_n(fasta_path)
                    depth_bam = _find_depth_bam(mapping_dir / segment, sample_basename, row_sample)
                    pending_depths.append((row, depth_bam))
                    rows.append(row)

    if not rows:
        return None

    if pending_depths:
        unique_bams = list(dict.fromkeys(bam for _, bam in pending_depths if bam is not None))
        depth_by_bam: dict[Path, float] = {}
        if len(unique_bams) > 1:
            workers = min(len(unique_bams), os.cpu_count() or 1)
            with ThreadPoolExecutor(max_workers=workers) as executor:
                for bam, depth in zip(unique_bams, executor.map(_mean_depth, unique_bams)):
                    depth_by_bam[bam] = depth
        elif len(unique_bams) == 1:
            depth_by_bam[unique_bams[0]] = _mean_depth(unique_bams[0])

        for row, bam in pending_depths:
            row["mean_depth"] = depth_by_bam[bam] if bam is not None else 0.0

    fieldnames: list[str] = []
    seen_fields: set[str] = set()
    for row in rows:
        for key in row:
            if key not in seen_fields:
                fieldnames.append(key)
                seen_fields.add(key)
    for key in _CANONICAL_REPORT_FIELDS:
        if key not in seen_fields:
            fieldnames.append(key)
            seen_fields.add(key)

    out_csv = output_path / "combined_mapping_report.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    log(f"Combined mapping report written to {out_csv}")
    return out_csv


def _find_consensus_fasta(
    segment_consensus_dir: Path,
    sample_basename: str,
    report_sample: str | None = None,
) -> Path | None:
    if not segment_consensus_dir.exists():
        return None

    names: list[str] = []
    for raw_name in (report_sample, sample_basename):
        if not raw_name:
            continue
        clean = consensus_sample_name(raw_name)
        for candidate_name in (clean, raw_name):
            if candidate_name not in names:
                names.append(candidate_name)

    for name in names:
        candidate = segment_consensus_dir / f"{name}.fa"
        if candidate.exists():
            return candidate
    return None


def _percent_non_n(fasta_file: Path | None) -> float:
    return 0.0 if fasta_file is None else _fasta_percent_non_n(fasta_file)


def _find_depth_bam(
    segment_mapping_dir: Path,
    sample_basename: str,
    report_sample: str | None = None,
) -> Path | None:
    if not segment_mapping_dir.exists():
        return None

    names: list[str] = []
    for raw_name in (sample_basename, report_sample):
        if not raw_name:
            continue
        clean = consensus_sample_name(raw_name)
        for candidate_name in (raw_name, clean):
            if candidate_name not in names:
                names.append(candidate_name)

    candidates: list[Path] = []
    for name in names:
        candidates.append(segment_mapping_dir / f"{name}_trimmed_mapped.bam")
        candidates.append(segment_mapping_dir / f"{name}_mapped.bam")
    for name in names:
        candidates.extend(sorted(segment_mapping_dir.glob(f"{name}*_mapped.bam")))
    for name in names:
        candidates.extend(sorted(segment_mapping_dir.glob(f"{name}*_trimmed_sorted.bam")))

    seen: set[Path] = set()
    for candidate in candidates:
        if candidate in seen:
            continue
        seen.add(candidate)
        if candidate.exists():
            return candidate
    return None


def _mean_depth(bam_file: Path | None) -> float:
    if bam_file is None or not bam_file.exists():
        return 0.0

    total = 0
    count = 0
    with subprocess.Popen(
        ["samtools", "depth", "-a", str(bam_file)],
        stdout=subprocess.PIPE,
        bufsize=1 << 20,
    ) as process:
        assert process.stdout is not None
        for line in process.stdout:
            if not line:
                continue
            _, sep, depth_bytes = line.rpartition(b"\t")
            if sep:
                total += int(depth_bytes)
                count += 1
            else:
                parts = line.split()
                if len(parts) >= 3:
                    total += int(parts[2])
                    count += 1
        process.wait()
        if process.returncode != 0:
            raise subprocess.CalledProcessError(process.returncode, process.args)

    if count == 0:
        return 0.0
    return round(total / count, 1)
