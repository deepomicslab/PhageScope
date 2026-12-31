#!/usr/bin/env python3
"""
Fetch status, structured JSON/TSV results, and output files for a PhageScope online
analysis task—supporting both public Demo tasks and private tasks authenticated via
the per-task Access Code (<TASK_ID>-<TOKEN>) / X-Task-Token header.

Security note: tokens are always sent in the HTTP 'X-Task-Token' header (never placed
in query strings or printed to stdout). You can also supply the token via the
PHAGESCOPE_TASK_TOKEN environment variable so it does not appear in shell history.

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Inspect a public Demo task (Annotation v3 demo, no token required)
  python3 fetch_task_result.py --task-id 48682 --phages --proteins --out-dir demo_48682

  # Fetch ARVF v2 results (AMR & Stress Resistance + Virulence Factor TSVs & JSON) from Demo 204
  python3 fetch_task_result.py --task-id 204 --module arvf --out-dir demo_204

  # Fetch a private task using its Workspace Access Code (<TASK_ID>-<TOKEN>)
  python3 fetch_task_result.py --access-code "12345-YOUR_16_CHAR_TOKEN" \
      --phages --proteins --evidence --out-dir task_12345

  # Poll until a running private task finishes, using token from environment variable
  export PHAGESCOPE_TASK_TOKEN="YOUR_16_CHAR_TOKEN"
  python3 fetch_task_result.py --task-id 12345 --wait --module arvf,host --out-dir task_12345

  # Download a raw result file (under output/result/, or pass an explicit output/... path)
  python3 fetch_task_result.py --task-id 48682 --download-file protein.tsv --out-dir demo_48682
  python3 fetch_task_result.py --task-id 204 --download-file output/rawdata/arvf/arvf_summary.json --out-dir demo_204
"""
import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

DEFAULT_BASE = "https://phagescope.deepomics.org/api"
USER_AGENT = "PhageScope-Scripts/1.2 (https://github.com/deepomicslab/PhageScope)"
VALID_MODULES = {
    "lifestyle",
    "lifestyle_evidence",
    "lifestyle_phatyp",
    "lifestyle_graphage",
    "host",
    "transmembrane",
    "cluster",
    "trna",
    "alignment",
    "anticrispr",
    "crispr",
    "arvf",
    "terminator",
    "taxonomic",
    "structure_search",
    "structure_search_foldseek",
}


def validate_http_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in ("https", "http") or not parsed.netloc:
        raise ValueError(f"Only http:// and https:// URLs are permitted: {url!r}")
    return url


def parse_access_code(code: str) -> Tuple[str, str]:
    """Split a Workspace Access Code '<TASK_ID>-<TOKEN>' into (task_id, token)."""
    raw = code.strip()
    if "-" not in raw:
        raise ValueError("Access Code must look like '<TASK_ID>-<TOKEN>' (e.g. '12345-AbCdEf1234567890').")
    task_id, token = raw.split("-", 1)
    task_id = task_id.strip()
    token = token.strip()
    if not task_id.isdigit() or not token:
        raise ValueError("Access Code must start with a numeric task ID followed by '-' and a non-empty token.")
    return task_id, token


def safe_filename(text: str, fallback: str = "output") -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("._") or fallback


def build_headers(token: str, user_id: str) -> Dict[str, str]:
    headers = {"User-Agent": USER_AGENT}
    if token:
        headers["X-Task-Token"] = token
    if user_id:
        headers["X-User-Id"] = user_id
    return headers


def describe_http_error(exc: urllib.error.HTTPError) -> str:
    body = ""
    try:
        body = exc.read().decode("utf-8", errors="replace").strip()
    except Exception:
        body = ""
    parsed_code = ""
    parsed_detail = ""
    if body:
        try:
            obj = json.loads(body)
            if isinstance(obj, dict):
                parsed_code = str(obj.get("code") or "")
                parsed_detail = str(obj.get("detail") or "")
        except json.JSONDecodeError:
            parsed_detail = body[:240]

    if exc.code == 403 or parsed_code == "TASK_ACCESS_DENIED":
        return (
            "HTTP 403 TASK_ACCESS_DENIED — This task is private. Copy its Access Code "
            "(<TASK_ID>-<TOKEN>) from Workspace and pass --access-code (or set PHAGESCOPE_TASK_TOKEN)."
        )
    if exc.code == 410 or parsed_code in ("RESULT_ARCHIVED", "RESULT_UNAVAILABLE"):
        return (
            f"HTTP 410 {parsed_code or 'GONE'} — "
            f"{parsed_detail or 'Historical task outputs have been archived or are no longer available online.'}"
        )
    if exc.code == 409 and parsed_code in ("RESULT_NOT_READY", "RESULT_FAILED"):
        return f"HTTP 409 {parsed_code} — {parsed_detail or 'Task results are not ready.'}"
    if exc.code == 404 and parsed_code == "MODULE_NOT_EXECUTED":
        return f"HTTP 404 MODULE_NOT_EXECUTED — {parsed_detail or 'That module was not run in this task.'}"
    detail_suffix = f" ({parsed_code}: {parsed_detail})" if (parsed_code or parsed_detail) else ""
    return f"HTTP {exc.code}{detail_suffix}"


def http_get_response(url: str, headers: Dict[str, str], timeout: int = 60, retries: int = 3):
    validate_http_url(url)
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers=headers)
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


def get_json(base: str, endpoint: str, params: Dict[str, Any], headers: Dict[str, str]) -> Any:
    query = urllib.parse.urlencode(params)
    url = f"{base.rstrip('/')}{endpoint}?{query}" if query else f"{base.rstrip('/')}{endpoint}"
    with http_get_response(url, headers=headers) as resp:
        return json.loads(resp.read().decode("utf-8"))


def write_rows_tsv(rows: List[Dict[str, Any]], out_path: Path) -> None:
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
            flat = {
                k: json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else ("" if v is None else v)
                for k, v in row.items()
            }
            w.writerow(flat)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Inspect and download results from a PhageScope online analysis task (public or private)."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument("--task-id", default="", help="Numeric PhageScope Task ID (e.g. 48682 or 204)")
    parser.add_argument(
        "--access-code",
        default="",
        help="Workspace Access Code '<TASK_ID>-<TOKEN>' (sets both task ID and X-Task-Token header)",
    )
    parser.add_argument(
        "--token",
        default="",
        help="Per-task access token (falls back to PHAGESCOPE_TASK_TOKEN env var; sent via X-Task-Token header)",
    )
    parser.add_argument(
        "--user-id",
        default="",
        help="Optional submitting session userId (sent via X-User-Id header)",
    )
    parser.add_argument("--wait", action="store_true", help="Poll task detail until status reaches Success or Failed")
    parser.add_argument(
        "--poll-interval",
        type=float,
        default=15.0,
        help="Seconds between --wait polls (minimum 5.0, default 15.0)",
    )
    parser.add_argument(
        "--max-wait-min",
        type=float,
        default=30.0,
        help="Maximum minutes to wait with --wait (default: 30.0)",
    )
    parser.add_argument("--phages", action="store_true", help="Fetch /tasks/result/phage/ as JSON and TSV")
    parser.add_argument("--proteins", action="store_true", help="Fetch /tasks/result/proteins/ as JSON and TSV")
    parser.add_argument("--phage-id", default="", help="Optional phage accession filter for --proteins / --evidence")
    parser.add_argument(
        "--evidence",
        action="store_true",
        help="Fetch Annotation v3 structured evidence (/tasks/result/annotation/evidence/)",
    )
    parser.add_argument("--quality", action="store_true", help="Fetch CheckV quality summary (/tasks/result/quality/)")
    parser.add_argument(
        "--module",
        default="",
        help="Comma-separated module results to fetch via /tasks/result/modules/ (e.g. arvf,host,lifestyle,trna)",
    )
    parser.add_argument(
        "--download-file",
        default="",
        help=(
            "Raw file to download via /tasks/result/download/<uploadpath>/<path>/. "
            "Shorthand filenames (e.g. protein.tsv, phage.tsv, phage.gff3) resolve under output/result/; "
            "explicit paths starting with output/ (e.g. output/rawdata/arvf/arvf_summary.json) are used directly."
        ),
    )
    parser.add_argument("--out-dir", type=Path, default=Path("task_result_out"), help="Output directory")
    args = parser.parse_args()

    try:
        validate_http_url(args.base_url)
    except ValueError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2

    task_id = args.task_id.strip()
    token = args.token.strip() or os.environ.get("PHAGESCOPE_TASK_TOKEN", "").strip()
    user_id = args.user_id.strip()

    if args.access_code.strip():
        try:
            parsed_id, parsed_tok = parse_access_code(args.access_code)
        except ValueError as exc:
            print(f"[ERROR] {exc}", file=sys.stderr)
            return 2
        if task_id and task_id != parsed_id:
            print("[ERROR] --task-id does not match the task ID inside --access-code.", file=sys.stderr)
            return 2
        task_id = parsed_id
        token = parsed_tok

    if not task_id:
        parser.print_help()
        return 0
    if not task_id.isdigit():
        print(f"[ERROR] --task-id must be numeric, got: {task_id!r}", file=sys.stderr)
        return 2

    headers = build_headers(token=token, user_id=user_id)

    # 1. Fetch task detail (optionally polling until done)
    deadline = time.monotonic() + max(1.0, args.max_wait_min) * 60.0
    poll_interval = max(5.0, args.poll_interval)
    detail_payload: Dict[str, Any] = {}
    while True:
        try:
            detail_payload = get_json(args.base_url, "/tasks/detail/", {"taskid": task_id}, headers=headers)
        except urllib.error.HTTPError as exc:
            print(f"[ERROR] {describe_http_error(exc)}", file=sys.stderr)
            return 1
        info = detail_payload.get("results") or {}
        status = str(info.get("status") or "")
        phase = str(info.get("phase") or "")
        msg = str(info.get("status_message") or "")
        if not args.wait or status in ("Success", "Failed") or phase in ("done", "failed"):
            break
        if time.monotonic() >= deadline:
            print(f"[ERROR] Timed out waiting for task {task_id} (last status={status}, phase={phase}).", file=sys.stderr)
            return 1
        print(f"[WAIT] Task {task_id}: status={status} phase={phase} ({msg}); sleeping {poll_interval:.0f}s...")
        time.sleep(poll_interval)

    info = detail_payload.get("results") or {}
    # Never write raw access_token back to disk in exported metadata
    safe_info = {k: v for k, v in info.items() if k != "access_token"}
    avail = info.get("result_availability")
    avail_str = f" | availability={avail}" if avail else ""
    print(f"Task {info.get('id', task_id)} | {info.get('analysis_type')} | status={info.get('status')} (phase={info.get('phase')}){avail_str}")
    print(f"  Name       : {info.get('name')}")
    print(f"  Modules    : {info.get('modulelist')}")
    print(f"  Created at : {info.get('created_at')}")
    print(f"  Message    : {info.get('status_message')}")

    wants_output = any([args.phages, args.proteins, args.evidence, args.quality, args.module, args.download_file])
    if not wants_output:
        return 0

    args.out_dir.mkdir(parents=True, exist_ok=True)
    detail_file = args.out_dir / f"task_{task_id}_detail.json"
    detail_file.write_text(json.dumps(safe_info, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved task metadata -> {detail_file}")

    if args.phages:
        try:
            payload = get_json(args.base_url, "/tasks/result/phage/", {"taskid": task_id}, headers=headers)
            rows = payload.get("results") or []
            jpath = args.out_dir / f"task_{task_id}_phages.json"
            tpath = args.out_dir / f"task_{task_id}_phages.tsv"
            jpath.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
            write_rows_tsv(rows, tpath)
            print(f"Saved {len(rows):,} phage row(s) -> {tpath} & {jpath}")
        except urllib.error.HTTPError as exc:
            print(f"[WARN] /tasks/result/phage/: {describe_http_error(exc)}", file=sys.stderr)

    if args.proteins:
        params: Dict[str, Any] = {"taskid": task_id}
        if args.phage_id.strip():
            params["phageid"] = args.phage_id.strip()
        try:
            payload = get_json(args.base_url, "/tasks/result/proteins/", params, headers=headers)
            rows = payload.get("results") or []
            jpath = args.out_dir / f"task_{task_id}_proteins.json"
            tpath = args.out_dir / f"task_{task_id}_proteins.tsv"
            jpath.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
            write_rows_tsv(rows, tpath)
            print(f"Saved {len(rows):,} protein row(s) -> {tpath} & {jpath}")
        except urllib.error.HTTPError as exc:
            print(f"[WARN] /tasks/result/proteins/: {describe_http_error(exc)}", file=sys.stderr)

    if args.evidence:
        params = {"taskid": task_id}
        if args.phage_id.strip():
            params["phageid"] = args.phage_id.strip()
        try:
            payload = get_json(args.base_url, "/tasks/result/annotation/evidence/", params, headers=headers)
            epath = args.out_dir / f"task_{task_id}_annotation_evidence.json"
            epath.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
            print(f"Saved annotation v3 evidence (available={payload.get('available')}) -> {epath}")
        except urllib.error.HTTPError as exc:
            print(f"[WARN] /tasks/result/annotation/evidence/: {describe_http_error(exc)}", file=sys.stderr)

    if args.quality:
        try:
            payload = get_json(args.base_url, "/tasks/result/quality/", {"taskid": task_id}, headers=headers)
            qpath = args.out_dir / f"task_{task_id}_quality.json"
            qpath.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
            print(f"Saved CheckV quality summary -> {qpath}")
        except urllib.error.HTTPError as exc:
            print(f"[WARN] /tasks/result/quality/: {describe_http_error(exc)}", file=sys.stderr)

    if args.module.strip():
        for mod in [m.strip().lower() for m in args.module.split(",") if m.strip()]:
            if mod not in VALID_MODULES:
                print(f"[WARN] Unknown module '{mod}'; expected one of: {', '.join(sorted(VALID_MODULES))}", file=sys.stderr)
                continue
            try:
                payload = get_json(
                    args.base_url,
                    "/tasks/result/modules/",
                    {"taskid": task_id, "module": mod},
                    headers=headers,
                )
                mpath = args.out_dir / f"task_{task_id}_module_{safe_filename(mod)}.json"
                mpath.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
                if mod == "arvf" and isinstance(payload.get("results"), dict):
                    arvf_res = payload["results"]
                    schema_ver = arvf_res.get("schema_version") or "v1"
                    arg_rows = arvf_res.get("arvg_arg") or []
                    vf_rows = arvf_res.get("arvg_vfr") or []
                    arg_path = args.out_dir / f"task_{task_id}_arvf_amr.tsv"
                    vf_path = args.out_dir / f"task_{task_id}_arvf_vf.tsv"
                    write_rows_tsv(arg_rows, arg_path)
                    write_rows_tsv(vf_rows, vf_path)
                    print(
                        f"Saved module 'arvf' (schema={schema_ver}: {len(arg_rows):,} AMR/Stress, {len(vf_rows):,} VF) -> "
                        f"{mpath}, {arg_path}, {vf_path}"
                    )
                else:
                    print(f"Saved module '{mod}' -> {mpath}")
            except urllib.error.HTTPError as exc:
                print(f"[WARN] /tasks/result/modules/?module={mod}: {describe_http_error(exc)}", file=sys.stderr)

    if args.download_file.strip():
        uploadpath = str(info.get("uploadpath") or "").strip().strip("/")
        rel_file = args.download_file.strip().lstrip("/")
        if not uploadpath:
            print("[ERROR] Task detail did not return uploadpath; cannot build raw download URL.", file=sys.stderr)
            return 1
        if ".." in Path(rel_file).parts:
            print(f"[ERROR] Invalid --download-file path: {rel_file!r}", file=sys.stderr)
            return 2
        if rel_file.startswith("output/"):
            rel_path = rel_file
        else:
            rel_path = f"output/result/{rel_file}"
        dl_url = f"{args.base_url.rstrip('/')}/tasks/result/download/{uploadpath}/{rel_path.rstrip('/')}/"
        out_file = args.out_dir / f"task_{task_id}_{safe_filename(Path(rel_file).name)}"
        try:
            with http_get_response(dl_url, headers=headers, timeout=120) as resp, open(out_file, "wb") as fh:
                while True:
                    chunk = resp.read(1 << 18)
                    if not chunk:
                        break
                    fh.write(chunk)
            print(f"Downloaded raw result file -> {out_file} ({out_file.stat().st_size:,} bytes)")
        except urllib.error.HTTPError as exc:
            print(f"[WARN] Raw file download '{rel_file}': {describe_http_error(exc)}", file=sys.stderr)

    return 0


if __name__ == "__main__":
    sys.exit(main())
