"""Optional compiled C++17 native accelerator for SNVler."""

from __future__ import annotations

try:
    from ._core import count_fastq_fast, fastq_qc_and_trim, stream_assemble

    NATIVE_AVAILABLE: bool = True
except ImportError:
    NATIVE_AVAILABLE = False

    def _unavailable(*args, **kwargs):
        raise ImportError(
            "snvler._native._core compiled extension is not available. "
            "Build it with `python3 setup.py build_ext --inplace` or reinstall snvler."
        )

    stream_assemble = _unavailable
    fastq_qc_and_trim = _unavailable
    count_fastq_fast = _unavailable

__all__ = [
    "NATIVE_AVAILABLE",
    "stream_assemble",
    "fastq_qc_and_trim",
    "count_fastq_fast",
]
