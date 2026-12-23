#!/usr/bin/env python3
"""
Check 3D protein structure availability in batch (<=200 IDs/request) and download
best primary PDB / mmCIF models from PhageScope's 9-source structural layer.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Check availability for a list of protein IDs and save a summary TSV
  python3 fetch_protein_structure.py --id-file protein_ids.txt --report availability.tsv

  # Check and download all available 3D coordinate files (.pdb / .cif)
  python3 fetch_protein_structure.py --id-file protein_ids.txt --download --out-dir structures/

  # Download one specific protein ID directly
  python3 fetch_protein_structure.py --protein-id "3300013102.a:Ga0157371_10012247_7" --download --out-dir structures/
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
BATCH_MAX = 200
MIN_DELAY_SEC = 0.1


def validate_http_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or not parsed.netloc:
        raise ValueError(f"Only http:// and https:// URLs are permitted: {url!r}")
    return url


def http_open(url: str, timeout: int = 45, retries: int = 3):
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


def extract_filename(content_disposition: Optional[str], fallback_id: str, fmt: str) -> str:
    if content_disposition:
        m = re.search(r'filename="?([^";]+)"?', content_disposition)
        if m:
            raw_name = Path(m.group(1)).name
            cleaned = re.sub(r'[<>:"/\\|?*]+', "_", raw_name).strip("_")
            if cleaned:
                return cleaned
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", fallback_id).strip("_") or "structure"
    ext = "cif" if "cif" in (fmt or "").lower() else "pdb"
    return f"{safe}.{ext}"


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Batch-check 3D structure availability and download best PDB/mmCIF models from PhageScope."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument("--protein-id", action="append", default=[], help="Protein ID (repeatable)")
    parser.add_argument("--id-file", type=Path, help="File with one protein_id per line (or TSV; column 1 used)")
    parser.add_argument("--report", type=Path, help="Optional TSV path to save availability summary")
    parser.add_argument("--download", action="store_true", help="Download available PDB/mmCIF coordinate files")
    parser.add_argument("--out-dir", type=Path, default=Path("phagescope_structures"), help="Download directory")
    parser.add_argument("--delay", type=float, default=0.15, help="Polite delay between requests in seconds (min 0.1)")
    args = parser.parse_args()

    try:
        validate_http_url(args.base_url)
    except ValueError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2
    delay = max(args.delay, MIN_DELAY_SEC)

    protein_ids: List[str] = [p.strip() for p in args.protein_id if p.strip()]
    if args.id_file:
        for i, line in enumerate(args.id_file.read_text(encoding="utf-8").splitlines()):
            raw = line.strip()
            if not raw or raw.startswith("#"):
                continue
            tok = raw.split("\t")[0].strip()
            if i == 0 and tok.lower() in ("protein_id", "proteinid", "id"):
                continue
            if tok:
                protein_ids.append(tok)

    # Deduplicate preserving order
    protein_ids = list(dict.fromkeys(protein_ids))
    if not protein_ids:
        parser.print_help()
        return 0

    results: Dict[str, Dict[str, Any]] = {}
    for start in range(0, len(protein_ids), BATCH_MAX):
        chunk = protein_ids[start : start + BATCH_MAX]
        q = urllib.parse.urlencode({"protein_ids": ",".join(chunk)})
        url = f"{args.base_url.rstrip('/')}/protein/structure/best/available_batch/?{q}"
        with http_open(url) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        items = data.get("items") or {}
        for pid in chunk:
            info = items.get(pid)
            results[pid] = info if isinstance(info, dict) else {}
        if start + BATCH_MAX < len(protein_ids):
            time.sleep(delay)

    available = [pid for pid in protein_ids if results.get(pid)]
    print(f"Checked {len(protein_ids)} protein ID(s): {len(available)} with downloadable 3D structures.")

    for pid in available[:20]:
        info = results[pid]
        print(
            f"  [OK] {pid} | source={info.get('source')} | badge={info.get('badge')} | "
            f"format={info.get('file_format')}"
        )
    if len(available) > 20:
        print(f"  ... and {len(available) - 20} more (use --report to export full table).")

    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        with open(args.report, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["protein_id", "available", "source", "badge", "confidence_label", "file_format"])
            for pid in protein_ids:
                info = results.get(pid) or {}
                w.writerow([
                    pid,
                    "true" if info else "false",
                    info.get("source", ""),
                    info.get("badge", ""),
                    info.get("confidence_label", ""),
                    info.get("file_format", ""),
                ])
        print(f"Saved availability report -> {args.report}")

    if args.download and available:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        for idx, pid in enumerate(available, 1):
            info = results[pid]
            q = urllib.parse.urlencode({"protein_id": pid})
            url = f"{args.base_url.rstrip('/')}/protein/structure/best/download/?{q}"
            with http_open(url, timeout=60) as resp:
                fname = extract_filename(resp.headers.get("Content-Disposition"), pid, info.get("file_format", ""))
                blob = resp.read()
            out_path = args.out_dir / fname
            out_path.write_bytes(blob)
            print(f"[{idx}/{len(available)}] Saved {out_path} ({len(blob):,} bytes)")
            if idx < len(available):
                time.sleep(delay)

    return 0


if __name__ == "__main__":
    sys.exit(main())
