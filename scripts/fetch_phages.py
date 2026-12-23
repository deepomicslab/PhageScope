#!/usr/bin/env python3
"""
Query phage metadata, vOTU summaries, and download FASTA / GFF3 / GenBank files
from the public PhageScope read-only REST API (no login or API key required).

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Inspect metadata and download FASTA + GFF3 for Enterobacteria phage P4
  python3 fetch_phages.py --accid NC_001609.1 --download fasta,gff --out-dir out_phages

  # Batch-fetch from a text file of accessions (one per line)
  python3 fetch_phages.py --accid-file accessions.txt --download fasta --out-dir out_phages

  # Inspect a species-level MIUViG vOTU
  python3 fetch_phages.py --votuid vOTU_0000001

  # Export paginated catalog metadata (first 2 pages, 50 rows/page) to TSV
  python3 fetch_phages.py --catalog-pages 2 --pagesize 50 --out-tsv catalog_sample.tsv
"""
import argparse
import csv
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional

DEFAULT_BASE = "https://phagescope.deepomics.org/api"
USER_AGENT = "PhageScope-Scripts/1.0 (https://github.com/deepomicslab/PhageScope)"
MIN_DELAY_SEC = 0.1


def validate_http_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or not parsed.netloc:
        raise ValueError(f"Only http:// and https:// URLs are permitted: {url!r}")
    return url


def http_get(url: str, timeout: int = 30, retries: int = 3) -> bytes:
    validate_http_url(url)
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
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
    raise RuntimeError(f"Request failed after {retries} attempts: {url} ({last_err})")


def get_json(base: str, endpoint: str, params: Optional[Dict[str, Any]] = None) -> Any:
    url = base.rstrip("/") + endpoint
    if params:
        url += "?" + urllib.parse.urlencode(params)
    return json.loads(http_get(url).decode("utf-8"))


def safe_filename(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_") or "phage"


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fetch phage metadata, sequences, annotations, and vOTU details via PhageScope API."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument("--accid", help="Single phage accession ID (e.g. NC_001609.1)")
    parser.add_argument("--accid-file", type=Path, help="File with one phage accession ID per line")
    parser.add_argument("--votuid", help="Species-level MIUViG vOTU ID (e.g. vOTU_0000001)")
    parser.add_argument(
        "--download",
        default="",
        help="Comma-separated formats to download for fetched phages: fasta,gff,gbk",
    )
    parser.add_argument("--out-dir", type=Path, default=Path("phagescope_out"), help="Output directory")
    parser.add_argument("--catalog-pages", type=int, default=0, help="Fetch N catalog pages from /api/phage/")
    parser.add_argument("--pagesize", type=int, default=50, help="Catalog page size (max 500, default 50)")
    parser.add_argument("--out-tsv", type=Path, help="Optional TSV file to save fetched metadata rows")
    parser.add_argument("--delay", type=float, default=0.15, help="Polite delay between requests in seconds (min 0.1)")
    args = parser.parse_args()

    try:
        validate_http_url(args.base_url)
    except ValueError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2
    delay = max(args.delay, MIN_DELAY_SEC)

    formats = [f.strip().lower() for f in args.download.split(",") if f.strip()]
    valid_formats = {"fasta": ("/phage/fasta/", ".fasta"), "gff": ("/phage/gff/", ".gff3"), "gbk": ("/phage/gbk/", ".gbk")}
    for fmt in formats:
        if fmt not in valid_formats:
            print(f"[ERROR] Unsupported --download format '{fmt}'. Use fasta, gff, or gbk.", file=sys.stderr)
            return 2

    if args.votuid:
        detail = get_json(args.base_url, "/votu/detail/", {"votuid": args.votuid})
        print(json.dumps(detail, indent=2, ensure_ascii=False))
        return 0

    accids: List[str] = []
    if args.accid:
        accids.append(args.accid.strip())
    if args.accid_file:
        for line in args.accid_file.read_text(encoding="utf-8").splitlines():
            tok = line.strip()
            if tok and not tok.startswith("#"):
                accids.append(tok)

    rows: List[Dict[str, Any]] = []

    if accids:
        if formats:
            args.out_dir.mkdir(parents=True, exist_ok=True)
        for idx, acc in enumerate(accids, 1):
            try:
                rec = get_json(args.base_url, "/phage/detail", {"accid": acc})
            except urllib.error.HTTPError as exc:
                print(f"[WARN] {acc}: HTTP {exc.code}", file=sys.stderr)
                continue
            rows.append(rec)
            pid = rec.get("id")
            print(
                f"[{idx}/{len(accids)}] {rec.get('Acession_ID', acc)} | id={pid} | "
                f"len={rec.get('length')} bp | host={rec.get('host')} ({rec.get('host_source')}) | "
                f"lifestyle={rec.get('lifestyle')} | completeness={rec.get('completeness')}"
            )
            if formats and pid is not None:
                stem = safe_filename(str(rec.get("Acession_ID") or acc))
                for fmt in formats:
                    ep, ext = valid_formats[fmt]
                    url = f"{args.base_url.rstrip('/')}{ep}?phageid={pid}"
                    blob = http_get(url, timeout=60)
                    out_file = args.out_dir / f"{stem}{ext}"
                    out_file.write_bytes(blob)
                    print(f"    saved {out_file} ({len(blob):,} bytes)")
            if idx < len(accids):
                time.sleep(delay)

    elif args.catalog_pages > 0:
        psize = max(1, min(args.pagesize, 500))
        for page in range(1, args.catalog_pages + 1):
            data = get_json(args.base_url, "/phage/", {"page": page, "pagesize": psize})
            batch = data.get("results") or []
            rows.extend(batch)
            print(f"Fetched catalog page {page}/{args.catalog_pages} ({len(batch)} rows; total={data.get('count')})")
            if not data.get("next"):
                break
            time.sleep(delay)
    else:
        parser.print_help()
        return 0

    if args.out_tsv and rows:
        args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
        keys: List[str] = []
        for r in rows:
            for k in r.keys():
                if k not in keys:
                    keys.append(k)
        with open(args.out_tsv, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(
                fh, fieldnames=keys, delimiter="\t", extrasaction="ignore", lineterminator="\n"
            )
            writer.writeheader()
            for r in rows:
                flat = {k: (json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v) for k, v in r.items()}
                writer.writerow(flat)
        print(f"Saved {len(rows)} metadata row(s) -> {args.out_tsv}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
