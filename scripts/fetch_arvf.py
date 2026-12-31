#!/usr/bin/env python3
"""
Query and export PhageScope ARVF v2 catalogs via the public read-only REST API:
  - AMR & Stress Resistance Genes (/api/phage_antimicrobial_resistance_gene/)
    6,017 curated hits (Clinical AMR, Biocide, Stress; AMRFinderPlus + CARD + ResFinder + Guard v3)
  - Virulence Factors (/api/phage_virulent_factor/)
    63,728 curated hits across 14 VFDB categories (AMRFinderPlus + VFDB setA/setB + Guard v3)

Supports live facet inspection (--facets), server-side filtered 27-column TSV streaming
downloads (--export-tsv), paginated JSON/TSV queries (--out-tsv / --out-json), and
unique phage accession export (--accids-out) for downstream scripts.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Inspect AMR & Stress Resistance facet counts (element types, drug classes, confidence tiers)
  python3 fetch_arvf.py --type amr --facets

  # Stream all High-confidence Clinical AMR hits as a 27-column TSV in one request
  python3 fetch_arvf.py --type amr --element-type "Clinical AMR" --confidence High \
      --export-tsv clinical_amr_high.tsv

  # Export all Shiga toxin (stx) Virulence Factor hits as a 27-column TSV
  python3 fetch_arvf.py --type vf --search stx --export-tsv vf_stx.tsv

  # Fetch top 100 beta-lactam resistance records ordered by identity and export unique carrier phage IDs
  python3 fetch_arvf.py --type amr --drug-class "Beta-lactam" --ordering -identity \
      --pagesize 100 --max-pages 1 --out-tsv betalactam_top100.tsv --accids-out betalactam_phages.txt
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
USER_AGENT = "PhageScope-Scripts/1.2 (https://github.com/deepomicslab/PhageScope)"
MIN_DELAY_SEC = 0.15
MAX_PAGESIZE = 500
MAX_UNAUTH_PAGE = 500

ENDPOINTS = {
    "amr": "/phage_antimicrobial_resistance_gene/",
    "vf": "/phage_virulent_factor/",
}


def validate_http_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or not parsed.netloc:
        raise ValueError(f"Only http:// and https:// URLs are permitted: {url!r}")
    return url


def http_open(url: str, timeout: int = 60, retries: int = 3):
    validate_http_url(url)
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            return urllib.request.urlopen(req, timeout=timeout)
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
    with http_open(url) as resp:
        return json.loads(resp.read().decode("utf-8"))


def write_rows_tsv(rows: List[Dict[str, Any]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        out_path.write_text("", encoding="utf-8")
        return
    fieldnames: List[str] = []
    seen = set()
    for row in rows:
        if isinstance(row, dict):
            for k in row.keys():
                if k not in seen:
                    seen.add(k)
                    fieldnames.append(k)
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for row in rows:
            if not isinstance(row, dict):
                continue
            w.writerow({k: ("" if v is None else v) for k, v in row.items()})


def print_facets(kind: str, data: Dict[str, Any], top_n: int = 15) -> None:
    label = "AMR & Stress Resistance Genes" if kind == "amr" else "Virulence Factors"
    print(f"PhageScope ARVF v2 — {label}")
    print(
        f"  Total entries    : {int(data.get('total') or 0):,}\n"
        f"  Distinct phages  : {int(data.get('distinct_phages') or 0):,}\n"
        f"  Distinct genes   : {int(data.get('distinct_genes') or 0):,}"
    )

    sections = (
        [
            ("Element Types", "element_types"),
            ("Confidence Tiers", "confidence_tiers"),
            ("Top Drug Classes", "drug_classes"),
            ("Resistance Mechanisms", "mechanisms"),
            ("Top Datasets", "datasets"),
        ]
        if kind == "amr"
        else [
            ("Confidence Tiers", "confidence_tiers"),
            ("VF Categories", "vf_categories"),
            ("Top Datasets", "datasets"),
        ]
    )
    for title, key in sections:
        items = data.get(key) or []
        if not items:
            continue
        print(f"\n{title}:")
        for item in items[:top_n]:
            print(f"  {str(item.get('value') or '—'):<42s} {int(item.get('count') or 0):>8,}")
        if len(items) > top_n:
            print(f"  ... ({len(items) - top_n} more)")


def build_filter_params(args: argparse.Namespace) -> Dict[str, Any]:
    params: Dict[str, Any] = {}
    if args.search.strip():
        params["search"] = args.search.strip()
    if args.confidence.strip():
        params["confidence_tier"] = args.confidence.strip()
    if args.dataset.strip():
        params["dataset"] = args.dataset.strip()
    if args.lifestyle.strip():
        params["lifestyle"] = args.lifestyle.strip()
    if args.consensus_min is not None and args.consensus_min > 0:
        params["consensus_min"] = str(args.consensus_min)
    if args.ordering.strip():
        params["ordering"] = args.ordering.strip()

    if args.type == "amr":
        if args.element_type.strip():
            params["element_type"] = args.element_type.strip()
        if args.drug_class.strip():
            params["drug_class"] = args.drug_class.strip()
        if args.mechanism.strip():
            params["mechanism"] = args.mechanism.strip()
    else:
        if args.vf_category.strip():
            params["vf_category"] = args.vf_category.strip()
    return params


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Query and export PhageScope ARVF v2 AMR & Stress Resistance or Virulence Factor catalogs."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument(
        "--type",
        choices=("amr", "vf"),
        required=True,
        help="Catalog to query: 'amr' (AMR & Stress Resistance) or 'vf' (Virulence Factors)",
    )
    parser.add_argument("--facets", action="store_true", help="Print live facet summary counts and exit")
    parser.add_argument("--search", default="", help="Substring search (gene, product, phage ID, protein ID, etc.)")
    parser.add_argument(
        "--element-type",
        default="",
        help="[AMR only] Comma-separated element types: 'Clinical AMR', 'Biocide', 'Stress'",
    )
    parser.add_argument("--drug-class", default="", help="[AMR only] Comma-separated drug classes (e.g. Beta-lactam)")
    parser.add_argument("--mechanism", default="", help="[AMR only] Comma-separated resistance mechanisms")
    parser.add_argument("--vf-category", default="", help="[VF only] Comma-separated VFDB categories (e.g. Exotoxin)")
    parser.add_argument("--confidence", default="", help="Comma-separated confidence tiers: High, Moderate")
    parser.add_argument("--dataset", default="", help="Comma-separated source datasets (e.g. RefSeq,IMG_VR)")
    parser.add_argument("--lifestyle", default="", help="Comma-separated phage lifestyles: virulent, temperate")
    parser.add_argument("--consensus-min", type=int, default=0, help="Minimum supporting database count (e.g. 2 or 3)")
    parser.add_argument(
        "--ordering",
        default="",
        help="Sort field (e.g. -identity, gene_symbol, -consensus_count, -qcov)",
    )
    parser.add_argument(
        "--export-tsv",
        type=Path,
        help="Stream all matching rows as a 27-column TSV directly from the server /export/ endpoint",
    )
    parser.add_argument("--out-tsv", type=Path, help="Save paginated query rows as TSV")
    parser.add_argument("--out-json", type=Path, help="Save paginated query rows as JSON")
    parser.add_argument("--accids-out", type=Path, help="Save unique carrier Phage_Acession_ID values (one per line)")
    parser.add_argument("--pagesize", type=int, default=100, help=f"Rows per page (max {MAX_PAGESIZE}, default 100)")
    parser.add_argument("--max-pages", type=int, default=10, help="Maximum pages to fetch in paginated mode (default 10)")
    parser.add_argument("--delay", type=float, default=0.2, help="Polite delay between pages in seconds (min 0.15)")
    args = parser.parse_args()

    try:
        validate_http_url(args.base_url)
    except ValueError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2

    endpoint = ENDPOINTS[args.type]
    if args.facets:
        data = get_json(args.base_url, endpoint + "facets/")
        print_facets(args.type, data)
        return 0

    params = build_filter_params(args)

    if args.export_tsv:
        url = args.base_url.rstrip("/") + endpoint + "export/"
        if params:
            url += "?" + urllib.parse.urlencode(params)
        args.export_tsv.parent.mkdir(parents=True, exist_ok=True)
        row_count = 0
        accids: List[str] = []
        seen_acc = set()
        with http_open(url, timeout=180) as resp, open(args.export_tsv, "wb") as out_fh:
            while True:
                chunk = resp.read(1 << 18)
                if not chunk:
                    break
                out_fh.write(chunk)
        with open(args.export_tsv, "r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                row_count += 1
                acc = (row.get("Phage_ID") or row.get("Phage_Acession_ID") or "").strip()
                if acc and acc not in seen_acc:
                    seen_acc.add(acc)
                    accids.append(acc)
        print(
            f"Exported {row_count:,} {args.type.upper()} row(s) ({len(accids):,} unique phages) -> "
            f"{args.export_tsv} ({args.export_tsv.stat().st_size:,} bytes)"
        )
        if args.accids_out:
            args.accids_out.parent.mkdir(parents=True, exist_ok=True)
            args.accids_out.write_text("\n".join(accids) + ("\n" if accids else ""), encoding="utf-8")
            print(f"Saved {len(accids):,} unique phage accession IDs -> {args.accids_out}")
        return 0

    pagesize = max(1, min(args.pagesize, MAX_PAGESIZE))
    max_pages = max(1, min(args.max_pages, MAX_UNAUTH_PAGE))
    delay = max(args.delay, MIN_DELAY_SEC)

    rows: List[Dict[str, Any]] = []
    total_count = 0
    for page in range(1, max_pages + 1):
        page_params = dict(params)
        page_params["page"] = page
        page_params["pagesize"] = pagesize
        payload = get_json(args.base_url, endpoint, page_params)
        total_count = int(payload.get("count") or 0)
        batch = payload.get("results") or []
        if not batch:
            break
        rows.extend(batch)
        if not payload.get("next") or len(rows) >= total_count:
            break
        if page < max_pages:
            time.sleep(delay)

    if len(rows) < total_count:
        print(
            f"[INFO] Fetched {len(rows):,} of {total_count:,} matching {args.type.upper()} rows "
            f"(capped at --max-pages={max_pages}; use --export-tsv to stream all matching rows in one request).",
            file=sys.stderr,
        )
    else:
        print(f"Fetched {len(rows):,} of {total_count:,} matching {args.type.upper()} row(s).")

    if args.out_tsv:
        write_rows_tsv(rows, args.out_tsv)
        print(f"Saved TSV -> {args.out_tsv}")
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps({"count": total_count, "results": rows}, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Saved JSON -> {args.out_json}")
    if args.accids_out:
        accids = list(dict.fromkeys(str(r.get("Phage_Acession_ID") or "").strip() for r in rows if r.get("Phage_Acession_ID")))
        args.accids_out.parent.mkdir(parents=True, exist_ok=True)
        args.accids_out.write_text("\n".join(accids) + ("\n" if accids else ""), encoding="utf-8")
        print(f"Saved {len(accids):,} unique phage accession IDs -> {args.accids_out}")

    if not any([args.out_tsv, args.out_json, args.accids_out]):
        for r in rows[:10]:
            if args.type == "amr":
                print(
                    f"  {r.get('gene_symbol') or '—':<16s} | {r.get('element_type') or '—':<12s} | "
                    f"{r.get('confidence_tier') or '—':<8s} | {r.get('identity')}% | {r.get('drug_class') or '—'} | "
                    f"{r.get('Phage_Acession_ID')}"
                )
            else:
                print(
                    f"  {r.get('gene_symbol') or '—':<16s} | {r.get('vf_category') or '—':<24s} | "
                    f"{r.get('confidence_tier') or '—':<8s} | {r.get('identity')}% | {r.get('vf_name') or '—'} | "
                    f"{r.get('Phage_Acession_ID')}"
                )
        if len(rows) > 10:
            print(f"  ... ({len(rows) - 10:,} more; pass --out-tsv or --out-json to save all fetched rows)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
