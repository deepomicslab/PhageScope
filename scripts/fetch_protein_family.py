#!/usr/bin/env python3
"""
Fetch PhageScope protein family metadata, member tables (TSV), sampled FAMSA/FastTree
trees (JSON + Newick), gene-neighborhood synteny (JSON), and paginated 3D structure
.tar archives via the public read-only REST API.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Show global protein family statistics across 12.61M PhageScope families
  python3 fetch_protein_family.py --stats

  # Browse top 20 protein families in a functional class (e.g. lysis, tail, packaging)
  python3 fetch_protein_family.py --browse-class lysis --pagesize 20 --out-dir out_pf

  # Fetch summary, members TSV, Newick tree, and synteny for family PF_3958225
  python3 fetch_protein_family.py --family-id PF_3958225 --members --tree --synteny --out-dir out_pf

  # Download paginated bulk 3D structure .tar archives for a protein family (cap at 2 pages)
  python3 fetch_protein_family.py --family-id PF_3958225 --structures --max-structure-pages 2 --out-dir out_pf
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
from typing import Any, Dict, Optional

DEFAULT_BASE = "https://phagescope.deepomics.org/api"
USER_AGENT = "PhageScope-Scripts/1.0 (https://github.com/deepomicslab/PhageScope)"


def http_get_response(url: str, timeout: int = 60, retries: int = 3):
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            return urllib.request.urlopen(req, timeout=timeout)
        except urllib.error.HTTPError as exc:
            if exc.code == 429 or 500 <= exc.code < 600:
                wait = float(exc.headers.get("Retry-After") or (attempt * 2))
                time.sleep(min(wait, 15.0))
                last_err = exc
                continue
            raise
        except urllib.error.URLError as exc:
            time.sleep(attempt * 1.5)
            last_err = exc
    raise RuntimeError(f"Request failed after {retries} attempts: {url} ({last_err})")


def get_json(base: str, endpoint: str, params: Dict[str, Any]) -> Any:
    url = f"{base.rstrip('/')}{endpoint}?{urllib.parse.urlencode(params)}"
    with http_get_response(url) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fetch PhageScope protein family metadata, members, tree, synteny, and 3D .tar archives."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument("--stats", action="store_true", help="Print global protein family catalog statistics")
    parser.add_argument(
        "--browse-class",
        default="",
        help="Browse top protein families by dominant functional class (e.g. lysis, tail, packaging)",
    )
    parser.add_argument("--pagesize", type=int, default=20, help="Page size for --browse-class (max 200, default 20)")
    parser.add_argument("--family-id", default="", help="Protein family ID (e.g. PF_3958225)")
    parser.add_argument("--out-dir", type=Path, default=Path("protein_family_out"), help="Output directory")
    parser.add_argument("--members", action="store_true", help="Download full members.tsv table")
    parser.add_argument("--tree", action="store_true", help="Download sampled tree JSON and .nwk file")
    parser.add_argument("--synteny", action="store_true", help="Download gene-neighborhood synteny JSON")
    parser.add_argument(
        "--structures",
        action="store_true",
        help="Download paginated bulk 3D structure .tar archive(s) via X-Structure-Bulk-Next-After",
    )
    parser.add_argument(
        "--max-structure-pages",
        type=int,
        default=0,
        help="Optional cap on number of .tar archive pages to download (0 = all pages)",
    )
    parser.add_argument(
        "--after",
        default=None,
        help="Optional resume cursor (X-Structure-Bulk-Next-After) for paginated --structures downloads",
    )
    args = parser.parse_args()

    if args.stats:
        stats = get_json(args.base_url, "/protein_families/stats/", {})
        print(json.dumps(stats, indent=2, ensure_ascii=False))
        if not args.family_id and not args.browse_class:
            return 0

    if args.browse_class:
        psize = max(1, min(args.pagesize, 200))
        data = get_json(
            args.base_url,
            "/protein_families/",
            {"dominant_class": args.browse_class.strip(), "page": 1, "pagesize": psize},
        )
        results = data.get("results") or []
        print(
            f"Functional class '{args.browse_class}': total={data.get('count', 0):,} families "
            f"(showing top {len(results)})"
        )
        args.out_dir.mkdir(parents=True, exist_ok=True)
        out_tsv = args.out_dir / f"families_{args.browse_class.strip().replace(' ', '_')}.tsv"
        fields = [
            "family_id", "consensus_product", "dominant_class",
            "member_count", "db_member_count", "subfamily_count", "representative_protein_id",
        ]
        with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            for r in results:
                w.writerow(r)
                print(
                    f"  {r.get('family_id')} | members={r.get('member_count')} | "
                    f"subfamilies={r.get('subfamily_count')} | {r.get('consensus_product')}"
                )
        print(f"Saved browse table -> {out_tsv}")
        if not args.family_id:
            return 0

    fid = args.family_id.strip()
    if not fid:
        parser.print_help()
        return 0
    args.out_dir.mkdir(parents=True, exist_ok=True)

    detail = get_json(args.base_url, "/protein_family/detail", {"family_id": fid})
    detail_path = args.out_dir / f"{fid}_detail.json"
    detail_path.write_text(json.dumps(detail, indent=2, ensure_ascii=False), encoding="utf-8")
    print(
        f"Family {fid}: consensus='{detail.get('consensus_product')}' | "
        f"members={detail.get('member_count')} (core={detail.get('db_member_count')}) | "
        f"subfamilies={detail.get('subfamily_count')} | saved -> {detail_path}"
    )

    if args.members:
        url = f"{args.base_url.rstrip('/')}/protein_family/members.tsv?{urllib.parse.urlencode({'family_id': fid})}"
        out_tsv = args.out_dir / f"{fid}_members.tsv"
        with http_get_response(url, timeout=120) as resp, open(out_tsv, "wb") as fh:
            while True:
                chunk = resp.read(1 << 18)
                if not chunk:
                    break
                fh.write(chunk)
        print(f"Saved members TSV -> {out_tsv} ({out_tsv.stat().st_size:,} bytes)")

    if args.tree:
        tree = get_json(args.base_url, "/protein_family/tree", {"family_id": fid})
        tree_json = args.out_dir / f"{fid}_tree.json"
        tree_json.write_text(json.dumps(tree, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Saved tree JSON -> {tree_json} (n_sequences={tree.get('n_sequences')}, method={tree.get('method')})")
        if tree.get("newick"):
            nwk_path = args.out_dir / f"{fid}_tree.nwk"
            nwk_path.write_text(str(tree["newick"]).strip() + "\n", encoding="utf-8")
            print(f"Saved Newick tree -> {nwk_path}")

    if args.synteny:
        syn = get_json(args.base_url, "/protein_family/synteny", {"family_id": fid})
        syn_path = args.out_dir / f"{fid}_synteny.json"
        syn_path.write_text(json.dumps(syn, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Saved synteny JSON -> {syn_path} (phages={len(syn.get('phages') or [])})")

    if args.structures:
        cursor: Optional[str] = args.after
        page = 1
        while True:
            params: Dict[str, Any] = {"family_id": fid}
            if cursor:
                params["after"] = cursor
            url = f"{args.base_url.rstrip('/')}/protein/structure/bulk/download/?{urllib.parse.urlencode(params)}"
            try:
                resp = http_get_response(url, timeout=180)
            except urllib.error.HTTPError as exc:
                if exc.code == 404:
                    print(f"[INFO] No downloadable 3D structures found for {fid} (HTTP 404).")
                    break
                raise
            with resp:
                out_tar = args.out_dir / f"{fid}_structures_part{page:03d}.tar"
                with open(out_tar, "wb") as fh:
                    while True:
                        chunk = resp.read(1 << 20)
                        if not chunk:
                            break
                        fh.write(chunk)
                next_cursor = resp.headers.get("X-Structure-Bulk-Next-After")
            print(
                f"Saved 3D archive part {page} -> {out_tar} ({out_tar.stat().st_size:,} bytes; "
                f"next_cursor={next_cursor or 'DONE'})"
            )
            if not next_cursor:
                break
            if args.max_structure_pages and page >= args.max_structure_pages:
                print(
                    f"Stopped at --max-structure-pages={args.max_structure_pages}; "
                    f"resume with --after '{next_cursor}'"
                )
                break
            cursor = next_cursor
            page += 1
            time.sleep(0.2)

    return 0


if __name__ == "__main__":
    sys.exit(main())
