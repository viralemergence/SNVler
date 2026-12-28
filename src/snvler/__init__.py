"""Public API for SNVler."""

from __future__ import annotations

from importlib import import_module
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .assembly import (
        AssemblyResult,
        Segment,
        SegmentResult,
        assemble_sample,
        build_segments,
        ensure_tools_available,
    )
    from .batch import BatchResult, assemble_batch
    from .primers import generate_bed_from_excel

_EXPORTS: dict[str, tuple[str, str]] = {
    "AssemblyResult": (".assembly", "AssemblyResult"),
    "Segment": (".assembly", "Segment"),
    "SegmentResult": (".assembly", "SegmentResult"),
    "assemble_sample": (".assembly", "assemble_sample"),
    "build_segments": (".assembly", "build_segments"),
    "ensure_tools_available": (".assembly", "ensure_tools_available"),
    "BatchResult": (".batch", "BatchResult"),
    "assemble_batch": (".batch", "assemble_batch"),
    "generate_bed_from_excel": (".primers", "generate_bed_from_excel"),
}

__all__ = [
    "AssemblyResult",
    "BatchResult",
    "Segment",
    "SegmentResult",
    "assemble_batch",
    "assemble_sample",
    "build_segments",
    "ensure_tools_available",
    "generate_bed_from_excel",
]

__version__ = "0.2.0"


def __getattr__(name: str) -> Any:
    target = _EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module_name, attr_name = target
    value = getattr(import_module(module_name, __name__), attr_name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))
