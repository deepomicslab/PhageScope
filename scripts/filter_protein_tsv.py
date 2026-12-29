#!/usr/bin/env python3
"""
Stream, filter, and summarize PhageScope's standardized 20-column annotated protein
metadata TSV files (all_phage_annotated_protein_meta_data_v2.tsv, 17.41 GB / 71.97M rows,
or any per-dataset *_annotated_protein_meta_data_v2.tsv / .tsv.gz file).

Parses columns strictly by header name (csv.DictReader) so scripts stay safe across the
19-column -> 20-column schema update that added Protein_subcategory at column 10.
Also supports sampling the first N megabytes directly over HTTP (--sample-url) without
downloading the full 17.41 GB archive first.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Quick smoke test on a 2 MB remote slice of the live 20-column bulk protein TSV
  python3 filter_protein_tsv.py --sample-url --sample-mb 2 --summary

  # Filter a local downloaded protein TSV for Anti-CRISPR proteins and export a subtable
  python3 filter_protein_tsv.py all_phage_annotated_protein_meta_data_v2.tsv \
      --subcategory "Anti-CRISPR" --out anticrispr_proteins.tsv --summary

  # Extract lysis proteins (Endolysin / Holin / Spanin) matching a product keyword
  python3 filter_protein_tsv.py RefSeq_annotated_protein_meta_data_v2.tsv \
      --classification "lysis" --product-regex "endolysin|holin" \
      --out refseq_lysis.tsv --markdown
"""
import argparse
import csv
import gzip
import io
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

DEFAULT_ALL_PROTEIN_URL = (
    "https://phageapi.deepomics.org/files/Download/Annotated_protein_meta_data_v2/"
    "all_phage_annotated_protein_meta_data_v2.tsv"
)
USER_AGENT = "PhageScope-Scripts/1.1 (https://github.com/deepomicslab/PhageScope)"

EXPECTED_20_COLUMNS = [
    "Phage_ID",
    "Protein_source",
    "Function_prediction_source",
    "Start",
    "Stop",
    "Strand",
    "Protein_ID",
    "Product",
    "Protein_classification",
    "Protein_subcategory",
    "Molecular_weight",
    "Aromaticity",
    "Instability_index",
    "Isoelectric_point",
    "Helix_fraction",
    "Turn_fraction",
    "Sheet_fraction",
    "Reduced_coefficient",
    "Oxidized_coefficient",
    "Phage_source",
]


def validate_http_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or not parsed.netloc:
        raise ValueError(f"Only http:// and https:// URLs are permitted: {url!r}")
    return url


def fetch_http_prefix(url: str, max_bytes: int, timeout: int = 60, retries: int = 3) -> str:
    """Download the first max_bytes of a remote TSV via HTTP Range and trim any partial trailing line."""
    validate_http_url(url)
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(
            url,
            headers={
                "User-Agent": USER_AGENT,
                "Range": f"bytes=0-{max(1024, max_bytes) - 1}",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read(max_bytes)
                text = raw.decode("utf-8", errors="replace")
                # Drop trailing incomplete line from Range truncation
                last_nl = text.rfind("\n")
                return text[: last_nl + 1] if last_nl != -1 else text
        except urllib.error.HTTPError as exc:
            if exc.code == 429 or 500 <= exc.code < 600:
                wait = float(exc.headers.get("Retry-After") or (attempt * 2))
                time.sleep(min(max(wait, 1.0), 65.0))
                last_err = exc
                continue
            raise
        except urllib.error.URLError as exc:
            time.sleep(attempt * 1.5)
            last_err = exc
    raise RuntimeError(f"HTTP Range request failed after {retries} attempts: {url} ({last_err})")


def open_text_stream(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "r", encoding="utf-8", errors="replace", newline="")


def parse_csv_set(raw: str) -> set:
    return {item.strip().lower() for item in raw.split(",") if item.strip()}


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


def stream_rows(
    fh,
    class_filter: set,
    subcat_filter: set,
    phage_filter: set,
    source_filter: set,
    product_re: Optional[re.Pattern],
    limit: int,
    out_path: Optional[Path],
) -> Tuple[List[str], int, int, Counter, Counter, Counter, Counter]:
    reader = csv.DictReader(fh, delimiter="\t")
    if not reader.fieldnames:
        raise ValueError("Input TSV has no header row.")
    fieldnames = [h.strip() for h in reader.fieldnames]
    reader.fieldnames = fieldnames

    out_fh = None
    out_writer = None
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_fh = open(out_path, "w", encoding="utf-8", newline="")
        out_writer = csv.DictWriter(
            out_fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        out_writer.writeheader()

    scanned = 0
    matched = 0
    c_class: Counter = Counter()
    c_subcat: Counter = Counter()
    c_source: Counter = Counter()
    c_product: Counter = Counter()

    try:
        for row in reader:
            scanned += 1
            if not row:
                continue

            p_class = (row.get("Protein_classification") or "").strip()
            p_subcat = (row.get("Protein_subcategory") or "").strip()
            p_phage = (row.get("Phage_ID") or "").strip()
            p_source = (row.get("Phage_source") or row.get("Protein_source") or "").strip()
            p_prod = (row.get("Product") or "").strip()

            if class_filter and p_class.lower() not in class_filter:
                continue
            if subcat_filter and p_subcat.lower() not in subcat_filter:
                continue
            if phage_filter and p_phage.lower() not in phage_filter:
                continue
            if source_filter and p_source.lower() not in source_filter:
                continue
            if product_re is not None and not product_re.search(p_prod):
                continue

            matched += 1
            if out_writer is not None:
                out_writer.writerow(row)
            c_class[p_class or "(unannotated)"] += 1
            c_subcat[p_subcat or "(none)"] += 1
            c_source[p_source or "(missing)"] += 1
            c_product[p_prod or "(missing)"] += 1

            if limit > 0 and matched >= limit:
                break
    finally:
        if out_fh is not None:
            out_fh.close()

    return fieldnames, scanned, matched, c_class, c_subcat, c_source, c_product


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Header-safe streaming filter & summary for PhageScope 20-column protein TSVs."
    )
    parser.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=None,
        help="Path to local protein .tsv or .tsv.gz file (omit when using --sample-url)",
    )
    parser.add_argument(
        "--sample-url",
        nargs="?",
        const=DEFAULT_ALL_PROTEIN_URL,
        default=None,
        help=(
            "Fetch a remote HTTP Range prefix instead of reading a local file "
            "(defaults to all_phage_annotated_protein_meta_data_v2.tsv)"
        ),
    )
    parser.add_argument(
        "--sample-mb",
        type=float,
        default=2.0,
        help="Megabytes to fetch with --sample-url (default: 2.0, capped at 20.0 MB)",
    )
    parser.add_argument(
        "--classification",
        default="",
        help="Comma-separated PHROG Level-1 Protein_classification filter (e.g. 'lysis,tail')",
    )
    parser.add_argument(
        "--subcategory",
        default="",
        help="Comma-separated PHROG Level-2 Protein_subcategory filter (e.g. 'Anti-CRISPR,Endolysin')",
    )
    parser.add_argument(
        "--phage-id",
        default="",
        help="Comma-separated Phage_ID filter (e.g. 'NC_001609.1,J02448.1')",
    )
    parser.add_argument(
        "--source",
        default="",
        help="Comma-separated Phage_source filter (e.g. 'RefSeq,TemPhD')",
    )
    parser.add_argument(
        "--product-regex",
        default="",
        help="Case-insensitive regex matched against the Product column",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=0,
        help="Stop after writing/counting N matching rows (0 = scan all rows)",
    )
    parser.add_argument("--out", type=Path, default=None, help="Optional output TSV path for matched rows")
    parser.add_argument("--summary", action="store_true", help="Print category/subcategory/product counts")
    parser.add_argument("--markdown", action="store_true", help="Format summary output as Markdown tables")
    parser.add_argument("--top", type=int, default=12, help="Top N values per summary table (default: 12)")
    args = parser.parse_args()

    if args.input is None and not args.sample_url:
        parser.print_help()
        return 0
    if args.input is not None and args.sample_url:
        print("[ERROR] Pass either a local input file OR --sample-url, not both.", file=sys.stderr)
        return 2

    product_re = None
    if args.product_regex:
        try:
            product_re = re.compile(args.product_regex, re.IGNORECASE)
        except re.error as exc:
            print(f"[ERROR] Invalid --product-regex: {exc}", file=sys.stderr)
            return 2

    class_filter = parse_csv_set(args.classification)
    subcat_filter = parse_csv_set(args.subcategory)
    phage_filter = parse_csv_set(args.phage_id)
    source_filter = parse_csv_set(args.source)

    if args.sample_url:
        sample_mb = max(0.1, min(args.sample_mb, 20.0))
        max_bytes = int(sample_mb * 1024 * 1024)
        try:
            text = fetch_http_prefix(args.sample_url, max_bytes=max_bytes)
        except Exception as exc:
            print(f"[ERROR] Failed to sample remote TSV: {exc}", file=sys.stderr)
            return 1
        label = f"Remote sample ({sample_mb:.1f} MB prefix of {Path(urllib.parse.urlparse(args.sample_url).path).name})"
        fh = io.StringIO(text, newline="")
    else:
        if not args.input.is_file():
            print(f"[ERROR] File not found: {args.input}", file=sys.stderr)
            return 2
        label = args.input.name
        fh = open_text_stream(args.input)

    with fh:
        fieldnames, scanned, matched, c_class, c_subcat, c_source, c_product = stream_rows(
            fh=fh,
            class_filter=class_filter,
            subcat_filter=subcat_filter,
            phage_filter=phage_filter,
            source_filter=source_filter,
            product_re=product_re,
            limit=max(0, args.limit),
            out_path=args.out,
        )

    has_subcat = "Protein_subcategory" in fieldnames
    schema_note = (
        f"{len(fieldnames)} columns (v2.2 schema with Protein_subcategory at col "
        f"{fieldnames.index('Protein_subcategory') + 1})"
        if has_subcat
        else f"{len(fieldnames)} columns (legacy schema without Protein_subcategory)"
    )

    if args.markdown:
        print(f"## PhageScope Protein TSV Report ({label})\n")
        print(f"- **Detected schema:** {schema_note}")
        print(f"- **Rows scanned:** {scanned:,}")
        print(f"- **Rows matched:** {matched:,}")
    else:
        print(f"=== PhageScope Protein TSV Report ({label}) ===")
        print(f"Detected schema : {schema_note}")
        print(f"Rows scanned    : {scanned:,}")
        print(f"Rows matched    : {matched:,}")

    if args.summary or args.markdown or args.out is None:
        print_counter("PHROG Level-1 Classification", c_class, matched, args.top, args.markdown)
        if has_subcat:
            print_counter("PHROG Level-2 Subcategory", c_subcat, matched, args.top, args.markdown)
        print_counter("Source Dataset", c_source, matched, args.top, args.markdown)
        print_counter(f"Top {args.top} Products", c_product, matched, args.top, args.markdown)

    if args.out is not None:
        print(f"\nSaved {matched:,} matched row(s) -> {args.out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
