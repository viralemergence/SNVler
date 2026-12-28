from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

from .assembly import PathInput

_ACGT = frozenset("ACGT")
_COMPLEMENT_TABLE = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)
_IUPAC_MASK: dict[str, int] = {
    "A": 0b0001,
    "C": 0b0010,
    "G": 0b0100,
    "T": 0b1000,
    "U": 0b1000,
    "M": 0b0011,  # A, C
    "R": 0b0101,  # A, G
    "W": 0b1001,  # A, T
    "S": 0b0110,  # C, G
    "Y": 0b1010,  # C, T
    "K": 0b1100,  # G, T
    "V": 0b0111,  # A, C, G
    "H": 0b1011,  # A, C, T
    "D": 0b1101,  # A, G, T
    "B": 0b1110,  # C, G, T
    "N": 0b1111,  # A, C, G, T
}


def _reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def load_template(fasta_file: PathInput) -> tuple[str, str]:
    """Load the first target sequence from a FASTA or FASTA.GZ file."""
    path = Path(fasta_file)
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    record_id: str | None = None
    chunks: list[str] = []

    with opener(path, "rt") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                if record_id is not None:
                    break
                record_id = stripped[1:].split()[0]
            elif record_id is not None:
                chunks.append(stripped.upper())

    if record_id is None:
        raise ValueError(f"No FASTA record found in {fasta_file}")
    return record_id, "".join(chunks)


def find_binding_site(
    template_seq: str,
    primer_seq: str,
    *,
    max_mismatches: int = 2,
) -> int:
    """Return the 0-based primer binding start with IUPAC/mismatch tolerance, or -1 if absent."""
    template = template_seq.upper()
    primer = primer_seq.upper()
    plen = len(primer)
    tlen = len(template)

    if plen == 0 or plen > tlen or max_mismatches < 0:
        return -1

    primer_is_acgt = set(primer).issubset(_ACGT)
    template_is_acgt = set(template).issubset(_ACGT)

    if primer_is_acgt:
        exact_pos = template.find(primer)
        if exact_pos != -1:
            return exact_pos
        if max_mismatches == 0 and template_is_acgt:
            return -1

    # Fast exact-seed candidate filter when both sequences are unambiguous A/C/G/T:
    # any hit with <= k mismatches must match at least one of (k + 1) disjoint seeds.
    if primer_is_acgt and template_is_acgt and plen >= max_mismatches + 1:
        num_seeds = max_mismatches + 1
        max_start = tlen - plen
        candidates: set[int] = set()
        for seed_idx in range(num_seeds):
            s_start = (seed_idx * plen) // num_seeds
            s_end = ((seed_idx + 1) * plen) // num_seeds
            seed = primer[s_start:s_end]
            search_pos = template.find(seed, s_start)
            while search_pos != -1:
                cand = search_pos - s_start
                if cand > max_start:
                    break
                candidates.add(cand)
                search_pos = template.find(seed, search_pos + 1)

        best_pos = -1
        best_mm = max_mismatches + 1
        for cand in sorted(candidates):
            mm = 0
            for j in range(plen):
                if template[cand + j] != primer[j]:
                    mm += 1
                    if mm >= best_mm:
                        break
            else:
                best_mm = mm
                best_pos = cand
                if best_mm == 0:
                    return best_pos
        return best_pos

    # General IUPAC-aware mismatch scan (preferring fewest mismatches, then leftmost).
    t_masks = [_IUPAC_MASK.get(ch, 0) for ch in template]
    p_masks = [_IUPAC_MASK.get(ch, 0) for ch in primer]
    best_pos = -1
    best_mm = max_mismatches + 1
    limit = tlen - plen + 1
    for pos in range(limit):
        mm = 0
        for j in range(plen):
            if not (t_masks[pos + j] & p_masks[j]):
                mm += 1
                if mm >= best_mm:
                    break
        else:
            best_mm = mm
            best_pos = pos
            if best_mm == 0:
                return best_pos
    return best_pos


def write_bed_line(
    chrom: str,
    start: int,
    end: int,
    name: str,
    score: int,
    strand: str,
    out_handle,
) -> None:
    out_handle.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")


_REVERSE_TYPE_VALUES = frozenset({"R", "REV", "REVERSE", "RIGHT", "-", "MINUS"})
_PRIMER_DIR_SUFFIX_RE = re.compile(
    r"[_-](?:LEFT|RIGHT|FWD|REV|FORWARD|REVERSE|L|R|F)(?=(?:[_-](?:alt)?\d+)?$)",
    re.IGNORECASE,
)


def _normalize_primer_bed_name(primer_name: str, direction: str) -> str:
    base = _PRIMER_DIR_SUFFIX_RE.sub("", primer_name).strip("_-") or primer_name
    return f"{base}_{direction}"


def _read_primer_rows(table_path: Path) -> tuple[set[str], list[dict[str, object]]]:
    ext = table_path.suffix.lower()
    if ext in {".csv", ".tsv", ".txt"}:
        delimiter = "\t" if ext in {".tsv", ".txt"} else ","
        with table_path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            columns = set(reader.fieldnames or [])
            return columns, [dict(row) for row in reader]

    import pandas as pd

    frame = pd.read_excel(table_path)
    return set(frame.columns), frame.to_dict("records")


def generate_bed_from_excel(
    excel_file: PathInput,
    fasta_file: PathInput,
    bed_output: PathInput,
    *,
    max_mismatches: int = 2,
    segment: str | None = None,
) -> Path:
    """Generate an iVar-compatible 0-based half-open primer BED file from an Excel/CSV/TSV table."""
    columns, rows = _read_primer_rows(Path(excel_file))
    required_columns = {"Primer_Name", "Type", "Sequence"}
    missing = required_columns.difference(columns)
    if missing:
        raise ValueError(f"Primer table is missing columns: {', '.join(sorted(missing))}")

    if segment is not None:
        if "Segment" not in columns:
            raise ValueError("Primer table is missing column 'Segment' required for segment filtering.")
        target_segment = segment.strip().upper()
        rows = [
            row for row in rows
            if str(row.get("Segment", "")).strip().upper() == target_segment
        ]

    chrom, template_seq = load_template(fasta_file)
    output_path = Path(bed_output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w") as bed_out:
        for row in rows:
            primer_name = str(row["Primer_Name"]).strip()
            primer_type = str(row["Type"]).strip()
            primer_seq = str(row["Sequence"]).strip().upper()

            if primer_type.upper() in _REVERSE_TYPE_VALUES:
                query_seq = _reverse_complement(primer_seq)
                pos = find_binding_site(template_seq, query_seq, max_mismatches=max_mismatches)
                strand = "-"
                primer_name = _normalize_primer_bed_name(primer_name, "RIGHT")
            else:
                query_seq = primer_seq
                pos = find_binding_site(template_seq, query_seq, max_mismatches=max_mismatches)
                strand = "+"
                primer_name = _normalize_primer_bed_name(primer_name, "LEFT")

            if pos == -1:
                print(f"Primer {primer_name} ({primer_type}) not found in the template sequence.")
                continue

            start = pos
            end = pos + len(primer_seq)
            write_bed_line(chrom, start, end, primer_name, 60, strand, bed_out)
            print(f"Primer {primer_name} ({primer_type}) mapped at {start}-{end} on {strand} strand.")

    return output_path
