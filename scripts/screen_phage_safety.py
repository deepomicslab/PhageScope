#!/usr/bin/env python3
"""
Screen a list of PhageScope phages for therapeutic / biosafety suitability via the
public read-only REST API: lifestyle (virulent vs temperate), CheckV completeness,
host evidence source, ARVF v2 virulence factors (VFDB + AMRFinderPlus + Guard v3)
and AMR & stress resistance genes (AMRFinderPlus + CARD + ResFinder + Guard v3),
anti-CRISPR proteins, CRISPR arrays, tRNAs, and transcription terminators.

Pairs directly with filter_host_provenance.py (--accids-out), fetch_arvf.py,
and fetch_phages.py.
Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Screen specific phage accessions
  python3 screen_phage_safety.py --accid NC_002486.1 --accid NC_014036.1 --out safety_matrix.tsv

  # Screen candidate phages exported by filter_host_provenance.py
  python3 screen_phage_safety.py --accid-file kp_isolates_accids.txt \
      --out kp_safety.tsv --safe-accids-out kp_strict_lytic_safe.txt

  # Exclude only Clinical AMR (allow Biocide/Stress resistance entries) when flagging safe phages
  python3 screen_phage_safety.py --accid-file kp_isolates_accids.txt \
      --allow-nonclinical-amr --out kp_safety.tsv --safe-accids-out kp_clinical_safe.txt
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
HIGH_QUALITY_TIERS = {"complete", "high-quality"}
DEFAULT_MAX_PHAGES = 100
MIN_DELAY_SEC = 0.2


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


def summarize_hits(items: List[Dict[str, Any]], key_candidates: List[str]) -> str:
    labels: List[str] = []
    for item in items:
        if not isinstance(item, dict):
            continue
        for k in key_candidates:
            v = item.get(k)
            if v:
                labels.append(str(v))
                break
    return ";".join(dict.fromkeys(labels))


def summarize_amr_genes(items: List[Dict[str, Any]]) -> str:
    labels: List[str] = []
    for item in items:
        if not isinstance(item, dict):
            continue
        sym = item.get("gene_symbol") or item.get("Aligned_Protein_in_CARD") or item.get("Protein_id")
        if not sym:
            continue
        details = [
            str(x).replace("; ", "/").replace(";", "/")
            for x in (item.get("element_type"), item.get("drug_class"), item.get("confidence_tier"))
            if x
        ]
        labels.append(f"{sym} ({', '.join(details)})" if details else str(sym))
    return "; ".join(dict.fromkeys(labels))


def summarize_vf_genes(items: List[Dict[str, Any]]) -> str:
    labels: List[str] = []
    for item in items:
        if not isinstance(item, dict):
            continue
        sym = item.get("gene_symbol") or item.get("Aligned_Protein_in_VFDB") or item.get("Protein_id")
        if not sym:
            continue
        details = [str(x) for x in (item.get("vf_category"), item.get("confidence_tier")) if x]
        labels.append(f"{sym} ({', '.join(details)})" if details else str(sym))
    return "; ".join(dict.fromkeys(labels))


def count_by_field(items: List[Dict[str, Any]], field: str, target: str) -> int:
    target_l = target.lower()
    return sum(1 for item in items if isinstance(item, dict) and str(item.get(field) or "").strip().lower() == target_l)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build a biosafety & lifestyle screening TSV for candidate phages via PhageScope API (ARVF v2)."
    )
    parser.add_argument("--base-url", default=DEFAULT_BASE, help="PhageScope API base URL")
    parser.add_argument("--accid", action="append", default=[], help="Phage accession ID (repeatable)")
    parser.add_argument("--accid-file", type=Path, help="File with one accession ID per line")
    parser.add_argument(
        "--max-phages",
        type=int,
        default=DEFAULT_MAX_PHAGES,
        help=f"Maximum phages to screen per run (default: {DEFAULT_MAX_PHAGES}; each phage issues 6 API calls)",
    )
    parser.add_argument("--out", type=Path, required=True, help="Output safety screening TSV")
    parser.add_argument(
        "--safe-accids-out",
        type=Path,
        help=(
            "Optional text file listing accession IDs passing strict_lytic_safe "
            "(virulent + 0 VF + 0 AMR/Biocide/Stress + Complete/High-quality; "
            "or 0 Clinical AMR when --allow-nonclinical-amr is set)"
        ),
    )
    parser.add_argument(
        "--allow-nonclinical-amr",
        action="store_true",
        help="Allow Biocide/Stress resistance entries when evaluating strict_lytic_safe (still requires 0 Clinical AMR and 0 VF)",
    )
    parser.add_argument("--delay", type=float, default=0.25, help="Polite delay between phages in seconds (min 0.2)")
    args = parser.parse_args()

    try:
        validate_http_url(args.base_url)
    except ValueError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2
    delay = max(args.delay, MIN_DELAY_SEC)

    accids: List[str] = [a.strip() for a in args.accid if a.strip()]
    if args.accid_file:
        for line in args.accid_file.read_text(encoding="utf-8").splitlines():
            tok = line.strip()
            if tok and not tok.startswith("#"):
                accids.append(tok.split("\t")[0].strip())
    accids = list(dict.fromkeys(accids))
    max_phages = max(1, args.max_phages) if args.max_phages > 0 else DEFAULT_MAX_PHAGES
    if len(accids) > max_phages:
        print(
            f"[INFO] Input list has {len(accids):,} accessions; capping this run at --max-phages={max_phages} "
            "to respect public API rate limits (pass a higher --max-phages explicitly or run in batches).",
            file=sys.stderr,
        )
        accids = accids[:max_phages]

    if not accids:
        print("[ERROR] Provide at least one --accid or --accid-file.", file=sys.stderr)
        return 2

    rows: List[Dict[str, Any]] = []
    safe_accids: List[str] = []

    for idx, acc in enumerate(accids, 1):
        try:
            detail = get_json(args.base_url, "/phage/detail", {"accid": acc})
        except urllib.error.HTTPError as exc:
            print(f"[{idx}/{len(accids)}] [WARN] {acc}: HTTP {exc.code}", file=sys.stderr)
            continue

        pid = detail.get("id")
        if pid is None:
            continue

        arvf = get_json(args.base_url, "/phage/arvf/", {"phageid": pid})
        vf_list = (arvf.get("vf") or []) if isinstance(arvf, dict) else []
        ar_list = (arvf.get("ar") or []) if isinstance(arvf, dict) else []

        acr_list = get_json(args.base_url, "/phage/anticrispr/", {"phageid": pid})
        crispr_list = get_json(args.base_url, "/phage/crispr/", {"phageid": pid})
        trna_list = get_json(args.base_url, "/phage/trnas/", {"phageid": pid})
        term_list = get_json(args.base_url, "/phage/terminator/", {"phageid": pid})

        clinical_amr_count = count_by_field(ar_list, "element_type", "Clinical AMR")
        biocide_count = count_by_field(ar_list, "element_type", "Biocide")
        stress_count = count_by_field(ar_list, "element_type", "Stress")
        amr_high_count = count_by_field(ar_list, "confidence_tier", "High")
        vf_high_count = count_by_field(vf_list, "confidence_tier", "High")

        lifestyle = str(detail.get("lifestyle") or "")
        completeness = str(detail.get("completeness") or "")
        amr_pass = (clinical_amr_count == 0) if args.allow_nonclinical_amr else (len(ar_list) == 0)
        is_safe = (
            lifestyle.lower() == "virulent"
            and len(vf_list) == 0
            and amr_pass
            and completeness.lower() in HIGH_QUALITY_TIERS
        )
        canonical_acc = str(detail.get("Acession_ID") or acc)
        if is_safe:
            safe_accids.append(canonical_acc)

        row = {
            "accession": canonical_acc,
            "phage_id": pid,
            "length": detail.get("length", ""),
            "gc_content": detail.get("gc_content", ""),
            "completeness": completeness,
            "lifestyle": lifestyle,
            "taxonomy": detail.get("taxonomy") or "",
            "host": detail.get("host") or "",
            "host_source": detail.get("host_source") or "",
            "vf_count": len(vf_list),
            "amr_count": len(ar_list),
            "anticrispr_count": len(acr_list) if isinstance(acr_list, list) else 0,
            "crispr_count": len(crispr_list) if isinstance(crispr_list, list) else 0,
            "trna_count": len(trna_list) if isinstance(trna_list, list) else 0,
            "terminator_count": len(term_list) if isinstance(term_list, list) else 0,
            "strict_lytic_safe": "true" if is_safe else "false",
            "vf_hits": summarize_hits(vf_list, ["Aligned_Protein_in_VFDB", "Protein_id"]),
            "amr_hits": summarize_hits(ar_list, ["Aligned_Protein_in_CARD", "aro_accession", "Protein_id"]),
            "clinical_amr_count": clinical_amr_count,
            "biocide_count": biocide_count,
            "stress_count": stress_count,
            "amr_high_count": amr_high_count,
            "vf_high_count": vf_high_count,
            "vf_genes": summarize_vf_genes(vf_list),
            "amr_genes": summarize_amr_genes(ar_list),
        }
        rows.append(row)
        flag = "SAFE" if is_safe else "FLAG"
        print(
            f"[{idx}/{len(accids)}] [{flag}] {canonical_acc} | {lifestyle or 'unknown'} | {completeness or 'unknown'} | "
            f"VF={len(vf_list)} AMR={len(ar_list)} (Clinical={clinical_amr_count}, Biocide={biocide_count}, Stress={stress_count}) "
            f"Acr={row['anticrispr_count']} tRNA={row['trna_count']} | host={row['host']} ({row['host_source']})"
        )
        if idx < len(accids):
            time.sleep(delay)

    fieldnames = [
        "accession", "phage_id", "length", "gc_content", "completeness", "lifestyle",
        "taxonomy", "host", "host_source", "vf_count", "amr_count", "anticrispr_count",
        "crispr_count", "trna_count", "terminator_count", "strict_lytic_safe", "vf_hits", "amr_hits",
        "clinical_amr_count", "biocide_count", "stress_count", "amr_high_count", "vf_high_count",
        "vf_genes", "amr_genes",
    ]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    amr_rule = "0 Clinical AMR" if args.allow_nonclinical_amr else "0 AMR/Biocide/Stress"
    print(
        f"\nScreened {len(rows):,} phage(s): {len(safe_accids):,} passed strict_lytic_safe "
        f"(virulent + 0 VF + {amr_rule} + Complete/High-quality). Saved -> {args.out}"
    )

    if args.safe_accids_out:
        args.safe_accids_out.parent.mkdir(parents=True, exist_ok=True)
        args.safe_accids_out.write_text(
            "\n".join(safe_accids) + ("\n" if safe_accids else ""),
            encoding="utf-8",
        )
        print(f"Saved {len(safe_accids):,} strict_lytic_safe accession IDs -> {args.safe_accids_out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
