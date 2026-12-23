#!/usr/bin/env python3
"""
Validate, summarize, clean, and optionally split FASTA files before uploading
to PhageScope online analysis pipelines (https://phagescope.deepomics.org/analysis).

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Check a phage nucleotide FASTA before Genome Annotation or Host Assignment
  python3 check_fasta_for_upload.py my_phages.fasta

  # Clean headers/line endings, remove contigs < 1,000 bp, and write a clean file
  python3 check_fasta_for_upload.py raw.fasta --min-len 1000 --clean clean_phages.fasta

  # Split a >10 MB FASTA into upload-ready chunks (<= 9.5 MB each)
  python3 check_fasta_for_upload.py large_cohort.fasta --split-dir chunks/ --split-mb 9.5

  # Validate a protein FASTA for Foldseek Structure Search
  python3 check_fasta_for_upload.py proteins.faa --seq-type protein
"""
import argparse
import gzip
import re
import statistics
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DNA_STANDARD = set("ACGTUN")
DNA_IUPAC = set("ACGTUNRYSWKMBDHV")
PROTEIN_VALID = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")

DEFAULT_WEB_LIMIT_MB = 10.0


def open_maybe_gzip(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def parse_fasta(path: Path) -> Tuple[List[Tuple[str, str, str]], List[str]]:
    """Return list of (seq_id, full_header, seq_upper) and structural format errors."""
    records: List[Tuple[str, str, str]] = []
    errors: List[str] = []

    cur_header: Optional[str] = None
    cur_chunks: List[str] = []
    saw_any_nonempty = False

    with open_maybe_gzip(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            saw_any_nonempty = True
            if line.startswith(">"):
                if cur_header is not None:
                    seq_id = cur_header.split()[0] if cur_header.split() else ""
                    records.append((seq_id, cur_header, "".join(cur_chunks).upper()))
                cur_header = line[1:].strip()
                cur_chunks = []
                if not cur_header:
                    errors.append(f"Line {lineno}: empty FASTA header ('>' with no identifier).")
            else:
                if cur_header is None:
                    errors.append(
                        f"Line {lineno}: sequence data appeared before the first '>' header."
                    )
                    break
                cur_chunks.append(re.sub(r"\s+", "", line))

    if cur_header is not None:
        seq_id = cur_header.split()[0] if cur_header.split() else ""
        records.append((seq_id, cur_header, "".join(cur_chunks).upper()))

    if not saw_any_nonempty:
        errors.append("Input file is empty.")

    return records, errors


def sanitize_id(seq_id: str, index: int) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._:|/-]+", "_", seq_id).strip("_")
    return cleaned or f"seq_{index}"


def wrap_seq(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def write_fasta(path: Path, records: List[Tuple[str, str]], wrap: int = 80) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        for seq_id, seq in records:
            out.write(f">{seq_id}\n{wrap_seq(seq, wrap)}\n")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validate, summarize, clean, and split FASTA files for PhageScope uploads."
    )
    parser.add_argument("input", type=Path, help="Input FASTA file (.fasta, .fa, .fna, .faa, or .gz)")
    parser.add_argument(
        "--seq-type",
        choices=["dna", "protein"],
        default="dna",
        help="Sequence alphabet to validate (default: dna)",
    )
    parser.add_argument(
        "--max-mb",
        type=float,
        default=DEFAULT_WEB_LIMIT_MB,
        help="Target web upload size limit in MB (default: 10.0)",
    )
    parser.add_argument(
        "--min-len",
        type=int,
        default=0,
        help="Optional minimum sequence length filter when writing --clean or --split-dir",
    )
    parser.add_argument(
        "--clean",
        type=Path,
        default=None,
        help="Write cleaned, deduplicated, Unix-LF FASTA to this path",
    )
    parser.add_argument(
        "--split-dir",
        type=Path,
        default=None,
        help="Split cleaned sequences into chunks under --split-mb MB in this directory",
    )
    parser.add_argument(
        "--split-mb",
        type=float,
        default=9.5,
        help="Maximum size per split chunk in MB (default: 9.5)",
    )
    args = parser.parse_args()

    if not args.input.is_file():
        print(f"[ERROR] File not found: {args.input}", file=sys.stderr)
        return 2

    file_bytes = args.input.stat().st_size
    file_mb = file_bytes / (1024 * 1024)
    records, errors = parse_fasta(args.input)

    warnings: List[str] = []
    if file_mb > args.max_mb:
        warnings.append(
            f"File size is {file_mb:.2f} MB (exceeds the {args.max_mb:g} MB web upload limit). "
            "Use --split-dir to split into upload-ready chunks."
        )

    if str(args.input).endswith(".gz"):
        warnings.append(
            "Input is gzip-compressed (.gz). Decompress (or use --clean) before pasting/uploading FASTA."
        )

    id_counts: Dict[str, int] = {}
    empty_seqs = 0
    short_1kb = 0
    ambiguous_iupac = 0
    illegal_records = 0
    lengths: List[int] = []
    gc_bases = 0
    acgt_bases = 0
    n_bases = 0

    for seq_id, _hdr, seq in records:
        if seq_id:
            id_counts[seq_id] = id_counts.get(seq_id, 0) + 1
        if not seq:
            empty_seqs += 1
            continue
        lengths.append(len(seq))
        chars = set(seq)
        if args.seq_type == "dna":
            if len(seq) < 1000:
                short_1kb += 1
            if not chars.issubset(DNA_IUPAC):
                illegal_records += 1
            elif not chars.issubset(DNA_STANDARD):
                ambiguous_iupac += 1
            gc_bases += seq.count("G") + seq.count("C")
            acgt_bases += seq.count("A") + seq.count("C") + seq.count("G") + seq.count("T") + seq.count("U")
            n_bases += seq.count("N")
        else:
            if not chars.issubset(PROTEIN_VALID):
                illegal_records += 1

    dup_ids = [k for k, v in id_counts.items() if v > 1]
    if dup_ids:
        errors.append(
            f"Found {len(dup_ids)} duplicate sequence ID(s), e.g. {', '.join(dup_ids[:5])}."
        )
    if empty_seqs:
        errors.append(f"Found {empty_seqs} record(s) with empty sequence.")
    if illegal_records:
        errors.append(
            f"Found {illegal_records} sequence(s) with invalid characters for --seq-type {args.seq_type}."
        )
    if args.seq_type == "dna" and ambiguous_iupac:
        warnings.append(
            f"{ambiguous_iupac} sequence(s) contain degenerate IUPAC nucleotide codes (R/Y/S/W/K/M/B/D/H/V)."
        )
    if args.seq_type == "dna" and short_1kb:
        warnings.append(
            f"{short_1kb} contig(s) are shorter than 1,000 bp "
            "(online iPHoP fallback in Host Assignment only evaluates contigs >= 1,000 bp)."
        )

    total_len = sum(lengths)
    unit = "bp" if args.seq_type == "dna" else "aa"
    print(f"=== PhageScope Pre-Upload FASTA Check ({args.input.name}) ===")
    print(f"File size       : {file_mb:.2f} MB ({file_bytes:,} bytes)")
    print(f"Sequence type   : {args.seq_type}")
    print(f"Total records   : {len(records):,} (non-empty: {len(lengths):,})")
    if lengths:
        print(
            f"Length ({unit})     : total={total_len:,} | min={min(lengths):,} | "
            f"median={int(statistics.median(lengths)):,} | max={max(lengths):,}"
        )
    if args.seq_type == "dna" and total_len > 0:
        gc_pct = (100.0 * gc_bases / acgt_bases) if acgt_bases else 0.0
        n_pct = 100.0 * n_bases / total_len
        print(f"Composition     : GC={gc_pct:.2f}% | N={n_pct:.2f}%")

    if errors:
        print("\n[ERRORS — fix before uploading]")
        for e in errors:
            print(f"  - {e}")
    if warnings:
        print("\n[WARNINGS]")
        for w in warnings:
            print(f"  - {w}")
    if not errors and not warnings:
        print("\n[PASS] Ready for PhageScope online upload.")

    # Optional cleaning / splitting
    if args.clean or args.split_dir:
        cleaned: List[Tuple[str, str]] = []
        seen_ids: Dict[str, int] = {}
        dropped_short = 0
        for idx, (seq_id, _hdr, seq) in enumerate(records, 1):
            if not seq:
                continue
            if args.min_len and len(seq) < args.min_len:
                dropped_short += 1
                continue
            if args.seq_type == "dna":
                seq = re.sub(r"[^ACGTUNRYSWKMBDHV]", "N", seq)
            else:
                seq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWYBXZJUO*]", "X", seq)
            base_id = sanitize_id(seq_id, idx)
            count = seen_ids.get(base_id, 0) + 1
            seen_ids[base_id] = count
            final_id = base_id if count == 1 else f"{base_id}_dup{count}"
            cleaned.append((final_id, seq))

        if args.clean:
            write_fasta(args.clean, cleaned)
            out_mb = args.clean.stat().st_size / (1024 * 1024)
            print(
                f"\n[CLEAN] Wrote {len(cleaned):,} sequences ({out_mb:.2f} MB) -> {args.clean}"
                + (f" (dropped {dropped_short} < {args.min_len} {unit})" if dropped_short else "")
            )

        if args.split_dir:
            max_bytes = max(1, int(args.split_mb * 1024 * 1024))
            args.split_dir.mkdir(parents=True, exist_ok=True)
            chunk: List[Tuple[str, str]] = []
            chunk_bytes = 0
            written_parts = 0
            stem = args.input.name.split(".")[0]
            for sid, seq in cleaned:
                rec_bytes = len(sid) + 2 + len(seq) + (len(seq) // 80) + 2
                if chunk and chunk_bytes + rec_bytes > max_bytes:
                    written_parts += 1
                    out_p = args.split_dir / f"{stem}_part{written_parts:03d}.fasta"
                    write_fasta(out_p, chunk)
                    chunk = []
                    chunk_bytes = 0
                chunk.append((sid, seq))
                chunk_bytes += rec_bytes
            if chunk:
                written_parts += 1
                out_p = args.split_dir / f"{stem}_part{written_parts:03d}.fasta"
                write_fasta(out_p, chunk)
            print(
                f"\n[SPLIT] Wrote {written_parts} chunk file(s) (<= {args.split_mb:g} MB each) in {args.split_dir}"
            )

    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
