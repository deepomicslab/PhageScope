#!/usr/bin/env python3
"""
Stream, summarize, and optionally filter downloaded PhageScope metadata TSV tables
(works on all_phage_meta_data_v2.tsv, fetch_phages.py --out-tsv, screen_phage_safety.py,
or filter_host_provenance.py --out; handles .tsv and .tsv.gz in low memory).

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Summarize a downloaded metadata table in Markdown
  python3 summarize_phage_cohort.py catalog_sample.tsv --markdown --top 10

  # Filter a cohort to Complete/High-quality virulent phages >= 20 kb and print stats
  python3 summarize_phage_cohort.py all_phage_meta_data_v2.tsv \
      --completeness Complete,High-quality --lifestyle virulent --min-len 20000 \
      --out hq_virulent_20kb.tsv
"""
import argparse
import csv
import gzip
import statistics
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional

# Flexible column alias lookup across PhageScope TSV schemas
COL_ALIASES = {
    "accession": ["phage_accession", "Acession_ID", "Phage_ID", "accession", "phage_id"],
    "length": ["length", "Length", "genome_length"],
    "completeness": ["completeness", "Completeness", "checkv_quality"],
    "lifestyle": ["lifestyle", "Lifestyle"],
    "host": ["host", "Host", "Species"],
    "host_source": ["host_source", "Host_Source", "evidence_tier"],
    "taxonomy": ["taxonomy", "Taxonomy"],
    "dataset": ["source_database", "Phage_source", "dataset", "Data_Sets"],
}


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "r", encoding="utf-8", errors="replace", newline="")


def resolve_col(header: List[str], logical_name: str) -> Optional[int]:
    lower_map = {h.strip().lower(): i for i, h in enumerate(header)}
    for alias in COL_ALIASES[logical_name]:
        if alias.lower() in lower_map:
            return lower_map[alias.lower()]
    return None


def compute_n50(sorted_lengths: List[int]) -> int:
    if not sorted_lengths:
        return 0
    half = sum(sorted_lengths) / 2.0
    acc = 0
    for val in reversed(sorted_lengths):
        acc += val
        if acc >= half:
            return val
    return sorted_lengths[-1]


def print_counter(title: str, counter: Counter, total: int, top_n: int, markdown: bool) -> None:
    if not counter:
        return
    if markdown:
        print(f"\n### {title}\n")
        print("| Value | Count | Share |")
        print("| :--- | ---: | ---: |")
        for k, v in counter.most_common(top_n):
            pct = 100.0 * v / total if total else 0.0
            print(f"| {k} | {v:,} | {pct:.1f}% |")
    else:
        print(f"\n{title}:")
        for k, v in counter.most_common(top_n):
            pct = 100.0 * v / total if total else 0.0
            print(f"  - {k}: {v:,} ({pct:.1f}%)")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Summarize and optionally filter PhageScope metadata TSVs (streaming)."
    )
    parser.add_argument("input", type=Path, help="Input .tsv or .tsv.gz file")
    parser.add_argument("--top", type=int, default=10, help="Top N values per category (default: 10)")
    parser.add_argument("--markdown", action="store_true", help="Format summary output as Markdown tables")
    parser.add_argument("--completeness", default="", help="Filter completeness (comma-separated, e.g. Complete,High-quality)")
    parser.add_argument("--lifestyle", default="", help="Filter lifestyle (comma-separated, e.g. virulent)")
    parser.add_argument("--min-len", type=int, default=0, help="Filter minimum genome length (bp)")
    parser.add_argument("--max-len", type=int, default=0, help="Filter maximum genome length (bp)")
    parser.add_argument("--out", type=Path, default=None, help="Optional filtered output TSV path")
    args = parser.parse_args()

    if not args.input.is_file():
        print(f"[ERROR] File not found: {args.input}", file=sys.stderr)
        return 2

    comp_filter = {c.strip().lower() for c in args.completeness.split(",") if c.strip()}
    life_filter = {l.strip().lower() for l in args.lifestyle.split(",") if l.strip()}

    total_rows = 0
    kept_rows = 0
    lengths: List[int] = []
    c_comp: Counter = Counter()
    c_life: Counter = Counter()
    c_host: Counter = Counter()
    c_hsrc: Counter = Counter()
    c_tax: Counter = Counter()
    c_ds: Counter = Counter()

    out_fh = None
    out_writer = None

    with open_text(args.input) as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            print("[ERROR] Input TSV is empty.", file=sys.stderr)
            return 1

        idx = {k: resolve_col(header, k) for k in COL_ALIASES}

        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            out_fh = open(args.out, "w", encoding="utf-8", newline="")
            out_writer = csv.writer(out_fh, delimiter="\t", lineterminator="\n")
            out_writer.writerow(header)

        for row in reader:
            total_rows += 1
            if not row:
                continue

            def cell(key: str) -> str:
                ci = idx[key]
                if ci is None or ci >= len(row):
                    return ""
                return row[ci].strip()

            comp = cell("completeness")
            life = cell("lifestyle")
            length_val: Optional[int] = None
            raw_len = cell("length")
            if raw_len:
                try:
                    length_val = int(float(raw_len))
                except ValueError:
                    length_val = None

            if comp_filter and comp.lower() not in comp_filter:
                continue
            if life_filter and life.lower() not in life_filter:
                continue
            if args.min_len and (length_val is None or length_val < args.min_len):
                continue
            if args.max_len and (length_val is None or length_val > args.max_len):
                continue

            kept_rows += 1
            if out_writer is not None:
                out_writer.writerow(row)
            if length_val is not None:
                lengths.append(length_val)
            if idx["completeness"] is not None:
                c_comp[comp or "(missing)"] += 1
            if idx["lifestyle"] is not None:
                c_life[life or "(missing)"] += 1
            if idx["host"] is not None:
                h = cell("host")
                c_host[h if h and h != "-" else "(unassigned)"] += 1
            if idx["host_source"] is not None:
                hs = cell("host_source")
                c_hsrc[hs if hs and hs != "-" else "(unassigned)"] += 1
            if idx["taxonomy"] is not None:
                tx = cell("taxonomy")
                c_tax[tx if tx and tx != "-" else "(unassigned)"] += 1
            if idx["dataset"] is not None:
                ds = cell("dataset")
                c_ds[ds or "(missing)"] += 1

    if out_fh is not None:
        out_fh.close()

    header_title = f"PhageScope Cohort Summary ({args.input.name})"
    if args.markdown:
        print(f"## {header_title}\n")
        print(f"- **Total rows scanned:** {total_rows:,}")
        print(f"- **Rows after filters:** {kept_rows:,}")
    else:
        print(f"=== {header_title} ===")
        print(f"Total rows scanned : {total_rows:,}")
        print(f"Rows after filters : {kept_rows:,}")

    if lengths:
        lengths.sort()
        n = len(lengths)
        q1 = lengths[n // 4]
        med = int(statistics.median(lengths))
        q3 = lengths[(3 * n) // 4]
        n50 = compute_n50(lengths)
        line = (
            f"min={lengths[0]:,} | Q1={q1:,} | median={med:,} | Q3={q3:,} | "
            f"max={lengths[-1]:,} | N50={n50:,} bp"
        )
        if args.markdown:
            print(f"- **Genome length:** {line}")
        else:
            print(f"Genome length      : {line}")

    print_counter("CheckV Completeness", c_comp, kept_rows, args.top, args.markdown)
    print_counter("Lifestyle", c_life, kept_rows, args.top, args.markdown)
    print_counter("Host Evidence Source", c_hsrc, kept_rows, args.top, args.markdown)
    print_counter(f"Top {args.top} Hosts", c_host, kept_rows, args.top, args.markdown)
    print_counter(f"Top {args.top} Taxa", c_tax, kept_rows, args.top, args.markdown)
    print_counter(f"Top {args.top} Source Datasets", c_ds, kept_rows, args.top, args.markdown)

    if args.out:
        print(f"\nSaved {kept_rows:,} filtered row(s) -> {args.out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
