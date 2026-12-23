#!/usr/bin/env python3
"""
Download and filter the PhageScope v2.2 Direct-Evidence Host Annotation Provenance
archive (~30 MB) by bacterial/archaeal host taxon, taxonomic rank, and evidence scope.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Download the archive once and list phages infecting Klebsiella pneumoniae with direct evidence only
  python3 filter_host_provenance.py --download --taxon "Klebsiella pneumoniae" --direct-only --out kp_direct.tsv

  # Filter an already downloaded archive for experimental isolates targeting Pseudomonas (genus)
  python3 filter_host_provenance.py --archive phagescope-host-provenance-2026-12-18.tar.gz \
      --rank Genus --taxon Pseudomonas --isolates-only --out pseudo_isolates.tsv --accids-out pseudo_accids.txt
"""
import argparse
import csv
import gzip
import io
import sys
import tarfile
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Iterator, List

DEFAULT_ARCHIVE_URL = (
    "https://phagescope.deepomics.org/public-downloads/host-provenance/"
    "phagescope-host-provenance-2026-12-18.tar.gz"
)
DEFAULT_ARCHIVE_NAME = "phagescope-host-provenance-2026-12-18.tar.gz"
USER_AGENT = "PhageScope-Scripts/1.0 (https://github.com/deepomicslab/PhageScope)"

VALID_RANKS = ["Any", "Species", "Genus", "Family", "Order", "Class", "Phylum"]


def validate_http_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or not parsed.netloc:
        raise ValueError(f"Only http:// and https:// URLs are permitted: {url!r}")
    return url


def download_archive(url: str, dest: Path) -> None:
    validate_http_url(url)
    print(f"Downloading {url} -> {dest} ...")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    dest.parent.mkdir(parents=True, exist_ok=True)
    total = 0
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as fh:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
            total += len(chunk)
    print(f"Downloaded {total / (1024 * 1024):.2f} MB -> {dest}")


def iter_provenance_rows(archive_path: Path) -> Iterator[List[str]]:
    """Yield TSV rows (header first) from either .tar.gz, .tsv.gz, or plain .tsv."""
    name = str(archive_path)
    if name.endswith(".tar.gz") or name.endswith(".tgz"):
        with tarfile.open(archive_path, "r:gz") as tf:
            target = next(
                (m for m in tf.getmembers() if m.isfile() and m.name.endswith(".tsv.gz")),
                None,
            )
            if target is None:
                raise FileNotFoundError(f"No .tsv.gz found inside {archive_path}")
            fobj = tf.extractfile(target)
            assert fobj is not None
            with gzip.GzipFile(fileobj=fobj) as gz:
                wrapper = io.TextIOWrapper(gz, encoding="utf-8", newline="")
                for row in csv.reader(wrapper, delimiter="\t"):
                    yield row
    elif name.endswith(".gz"):
        with gzip.open(archive_path, "rt", encoding="utf-8", newline="") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                yield row
    else:
        with open(archive_path, "r", encoding="utf-8", newline="") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                yield row


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Filter PhageScope v2.2 Direct-Evidence Host Annotation Provenance records."
    )
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path(DEFAULT_ARCHIVE_NAME),
        help="Path to downloaded .tar.gz, .tsv.gz, or .tsv provenance file",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download the official v2.2 host provenance archive if --archive does not exist",
    )
    parser.add_argument("--archive-url", default=DEFAULT_ARCHIVE_URL, help="Provenance archive URL")
    parser.add_argument("--taxon", required=True, help="Host taxon substring or exact name (case-insensitive)")
    parser.add_argument(
        "--rank",
        type=lambda s: s.strip().capitalize(),
        choices=VALID_RANKS,
        default="Any",
        help="Taxonomic rank column to match (case-insensitive; default: Any)",
    )
    parser.add_argument("--exact", action="store_true", help="Require exact case-insensitive match")
    parser.add_argument(
        "--direct-only",
        action="store_true",
        help="Keep only evidence directly on the accession (evidence_scope == direct_on_accession)",
    )
    parser.add_argument(
        "--isolates-only",
        action="store_true",
        help="Keep only curated experimental isolate records (host_source == 'Isolate (Experimental)')",
    )
    parser.add_argument("--dataset", default="", help="Optional source_database filter (e.g. RefSeq, TemPhD)")
    parser.add_argument("--out", type=Path, help="Output filtered TSV file")
    parser.add_argument("--accids-out", type=Path, help="Optional output file listing matched phage_accession IDs")
    args = parser.parse_args()

    if not args.archive.is_file():
        if args.download:
            try:
                download_archive(args.archive_url, args.archive)
            except ValueError as exc:
                print(f"[ERROR] {exc}", file=sys.stderr)
                return 2
        else:
            print(
                f"[ERROR] Archive not found: {args.archive}. Pass --download to fetch it (~30 MB).",
                file=sys.stderr,
            )
            return 2

    needle = args.taxon.strip().lower()
    ds_filter = args.dataset.strip().lower()

    rows_iter = iter_provenance_rows(args.archive)
    header = next(rows_iter)
    col = {name: i for i, name in enumerate(header)}

    rank_cols = (
        [col[args.rank]]
        if args.rank != "Any"
        else [col[c] for c in ("host", "Species", "Genus", "Family", "Order", "Class", "Phylum") if c in col]
    )
    idx_scope = col["evidence_scope"]
    idx_source = col["host_source"]
    idx_dataset = col["source_database"]
    idx_acc = col["phage_accession"]

    matched_rows: List[List[str]] = []
    by_source: Counter = Counter()
    by_scope: Counter = Counter()
    total_scanned = 0

    for row in rows_iter:
        total_scanned += 1
        if args.direct_only and row[idx_scope] != "direct_on_accession":
            continue
        if args.isolates_only and row[idx_source] != "Isolate (Experimental)":
            continue
        if ds_filter and row[idx_dataset].lower() != ds_filter:
            continue

        hit = False
        for cidx in rank_cols:
            val = row[cidx].lower()
            if val == "-" or not val:
                continue
            if (val == needle) if args.exact else (needle in val):
                hit = True
                break
        if hit:
            matched_rows.append(row)
            by_source[row[idx_source]] += 1
            by_scope[row[idx_scope]] += 1

    print(
        f"Scanned {total_scanned:,} core phage records -> matched {len(matched_rows):,} "
        f"(taxon='{args.taxon}', rank={args.rank}, direct_only={args.direct_only}, isolates_only={args.isolates_only})"
    )
    if by_source:
        print("Breakdown by host_source:")
        for k, v in by_source.most_common():
            print(f"  - {k}: {v:,}")

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(matched_rows)
        print(f"Saved filtered TSV -> {args.out}")

    if args.accids_out:
        args.accids_out.parent.mkdir(parents=True, exist_ok=True)
        accids = list(dict.fromkeys(r[idx_acc] for r in matched_rows))
        args.accids_out.write_text("\n".join(accids) + ("\n" if accids else ""), encoding="utf-8")
        print(f"Saved {len(accids):,} unique accession IDs -> {args.accids_out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
