#!/usr/bin/env python3
"""
Browse PhageScope species-level MIUViG vOTUs (95% ANI / 85% AF) and export full
member genome tables and accession lists via the public read-only REST API.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Browse top 20 largest vOTUs and save a summary TSV
  python3 fetch_votu_members.py --browse-pages 1 --pagesize 20 --out-tsv top_votus.tsv

  # Export all members of vOTU_0000001 (filtered to Complete/High-quality) + accession list
  python3 fetch_votu_members.py --votuid vOTU_0000001 --quality Complete,High-quality \
      --out-tsv vOTU_0000001_hq.tsv --accids-out vOTU_0000001_hq_accids.txt

  # Export only representative genomes from the top 100 vOTUs
  python3 fetch_votu_members.py --browse-pages 2 --pagesize 50 --accids-out top100_reps.txt
"""
import argparse
import csv
import json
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


def get_json(base: str, endpoint: str, params: Dict[str, Any], timeout: int = 30, retries: int = 3) -> Any:
    url = validate_http_url(f"{base.rstrip('/')}{endpoint}?{urllib.parse.urlencode(params)}")
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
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


def write_tsv(path: Path, rows: List[Dict[str, Any]], fieldnames: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Browse PhageScope MIUViG vOTUs and export member tables / accession lists."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument("--votuid", action="append", default=[], help="Target vOTU ID (repeatable, e.g. vOTU_0000001)")
    parser.add_argument("--votuid-file", type=Path, help="File with one vOTU ID per line")
    parser.add_argument("--browse-pages", type=int, default=0, help="Browse N pages of /api/votu/ (ordered by size)")
    parser.add_argument("--pagesize", type=int, default=100, help="Rows per API page (max 500, default 100)")
    parser.add_argument("--max-pages", type=int, default=0, help="Optional max member pages per vOTU (0 = all pages)")
    parser.add_argument(
        "--quality",
        default="",
        help="Optional comma-separated CheckV quality filter (e.g. Complete,High-quality)",
    )
    parser.add_argument("--representatives-only", action="store_true", help="Keep only vOTU representative genomes")
    parser.add_argument("--out-tsv", type=Path, help="Output TSV path")
    parser.add_argument("--accids-out", type=Path, help="Optional output file of unique phage accession IDs")
    parser.add_argument("--delay", type=float, default=0.15, help="Polite delay between paginated requests in seconds (min 0.1)")
    args = parser.parse_args()

    try:
        validate_http_url(args.base_url)
    except ValueError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2
    delay = max(args.delay, MIN_DELAY_SEC)

    psize = max(1, min(args.pagesize, 500))
    qual_filter = {q.strip().lower() for q in args.quality.split(",") if q.strip()}

    votus: List[str] = [v.strip() for v in args.votuid if v.strip()]
    if args.votuid_file:
        for line in args.votuid_file.read_text(encoding="utf-8").splitlines():
            tok = line.strip()
            if tok and not tok.startswith("#"):
                votus.append(tok)
    votus = list(dict.fromkeys(votus))

    # Mode 1: Export member genomes of one or more specific vOTUs
    if votus:
        all_rows: List[Dict[str, Any]] = []
        for vid in votus:
            page = 1
            fetched_for_vid = 0
            while True:
                data = get_json(args.base_url, "/votu/members/", {"votuid": vid, "page": page, "pagesize": psize})
                batch = data.get("results") or []
                total = int(data.get("count") or 0)
                for m in batch:
                    if args.representatives_only and not m.get("is_representative"):
                        continue
                    if qual_filter and str(m.get("checkv_quality") or "").lower() not in qual_filter:
                        continue
                    all_rows.append(
                        {
                            "votu_id": vid,
                            "phage_id": m.get("phage_id", ""),
                            "accession": m.get("accession", ""),
                            "dataset": m.get("dataset", ""),
                            "length": m.get("length", ""),
                            "checkv_quality": m.get("checkv_quality", ""),
                            "is_representative": str(bool(m.get("is_representative"))).lower(),
                            "cluster": m.get("cluster", ""),
                            "subcluster": m.get("subcluster", ""),
                        }
                    )
                fetched_for_vid += len(batch)
                if not batch or fetched_for_vid >= total:
                    break
                if args.max_pages and page >= args.max_pages:
                    print(f"[{vid}] Reached --max-pages={args.max_pages} ({fetched_for_vid}/{total} scanned)")
                    break
                page += 1
                time.sleep(delay)
            print(f"[{vid}] Scanned {fetched_for_vid:,} member(s); cumulative kept={len(all_rows):,}")

        fields = [
            "votu_id", "phage_id", "accession", "dataset", "length",
            "checkv_quality", "is_representative", "cluster", "subcluster",
        ]
        if args.out_tsv:
            write_tsv(args.out_tsv, all_rows, fields)
            print(f"Saved {len(all_rows):,} member row(s) -> {args.out_tsv}")
        if args.accids_out:
            args.accids_out.parent.mkdir(parents=True, exist_ok=True)
            accids = list(dict.fromkeys(r["accession"] for r in all_rows if r["accession"]))
            args.accids_out.write_text("\n".join(accids) + ("\n" if accids else ""), encoding="utf-8")
            print(f"Saved {len(accids):,} unique accession IDs -> {args.accids_out}")
        return 0

    # Mode 2: Browse top vOTUs catalog
    if args.browse_pages > 0:
        votu_rows: List[Dict[str, Any]] = []
        for page in range(1, args.browse_pages + 1):
            data = get_json(args.base_url, "/votu/", {"page": page, "pagesize": psize})
            if page == 1:
                print(
                    f"PhageScope vOTU release={data.get('release')} | "
                    f"total_votus={data.get('n_votus'):,} | total_core_genomes={data.get('n_genomes'):,}"
                )
            batch = data.get("results") or []
            for item in batch:
                rep = item.get("representative") or {}
                if qual_filter and str(rep.get("checkv_quality") or "").lower() not in qual_filter:
                    continue
                votu_rows.append(
                    {
                        "votu_id": item.get("votu_id", ""),
                        "member_count": item.get("member_count", ""),
                        "average_length": item.get("average_length", ""),
                        "rep_phage_id": rep.get("phage_id", ""),
                        "rep_accession": rep.get("accession", ""),
                        "rep_dataset": rep.get("dataset", ""),
                        "rep_length": rep.get("length", ""),
                        "rep_checkv_quality": rep.get("checkv_quality", ""),
                        "datasets": ",".join(item.get("datasets") or []),
                    }
                )
            print(f"Fetched vOTU page {page}/{args.browse_pages} ({len(batch)} rows)")
            if not batch:
                break
            if page < args.browse_pages:
                time.sleep(delay)

        fields = [
            "votu_id", "member_count", "average_length", "rep_phage_id",
            "rep_accession", "rep_dataset", "rep_length", "rep_checkv_quality", "datasets",
        ]
        if args.out_tsv:
            write_tsv(args.out_tsv, votu_rows, fields)
            print(f"Saved {len(votu_rows):,} vOTU summary row(s) -> {args.out_tsv}")
        if args.accids_out:
            args.accids_out.parent.mkdir(parents=True, exist_ok=True)
            accids = list(dict.fromkeys(r["rep_accession"] for r in votu_rows if r["rep_accession"]))
            args.accids_out.write_text("\n".join(accids) + ("\n" if accids else ""), encoding="utf-8")
            print(f"Saved {len(accids):,} representative accession IDs -> {args.accids_out}")
        return 0

    parser.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
