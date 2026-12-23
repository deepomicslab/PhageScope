#!/usr/bin/env python3
"""
Validate, inspect, and optionally clean 3D protein structure files (.pdb / .cif / .mmcif)
before uploading to PhageScope's online Foldseek Structure Search
(https://phagescope.deepomics.org/analysis).

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Inspect chains, CA residue counts, HETATM/waters, and pLDDT/B-factor distribution
  python3 check_structure_for_foldseek.py my_protein.pdb

  # Inspect an mmCIF / AlphaFold / Boltz / ESMFold model
  python3 check_structure_for_foldseek.py my_model.cif

  # Clean a multi-model or multi-chain PDB to Model 1, Chain A, protein ATOM records only
  python3 check_structure_for_foldseek.py complex.pdb --clean chainA_clean.pdb --chain A --model 1 --strip-hetatm
"""
import argparse
import gzip
import shlex
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DEFAULT_WEB_LIMIT_MB = 10.0
WATER_RESNAMES = {"HOH", "WAT", "DOD", "H2O"}


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def detect_format(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if name.endswith(".cif") or name.endswith(".mmcif"):
        return "mmcif"
    if name.endswith(".pdb") or name.endswith(".ent"):
        return "pdb"
    with open_text(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("data_") or s.startswith("_atom_site."):
                return "mmcif"
            if s.startswith(("HEADER", "TITLE", "MODEL", "ATOM  ", "HETATM", "REMARK")):
                return "pdb"
    return "unknown"


def parse_pdb(path: Path) -> Dict:
    models = 0
    in_model = False
    first_model_done = False
    atom_count = 0
    hetatm_count = 0
    water_count = 0
    chain_ca: Dict[str, int] = defaultdict(int)
    chain_residues: Dict[str, set] = defaultdict(set)
    ca_bfactors: List[float] = []

    with open_text(path) as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec == "MODEL":
                models += 1
                in_model = True
            elif rec == "ENDMDL":
                if in_model:
                    first_model_done = True
                    in_model = False
            elif rec == "ATOM":
                atom_count += 1
                if first_model_done:
                    continue
                atom_name = line[12:16].strip()
                chain = (line[21:22].strip() or "_") if len(line) > 21 else "_"
                resseq = line[22:27].strip() if len(line) >= 27 else ""
                chain_residues[chain].add(resseq)
                if atom_name == "CA":
                    chain_ca[chain] += 1
                    if len(line) >= 66:
                        try:
                            ca_bfactors.append(float(line[60:66].strip()))
                        except ValueError:
                            pass
            elif rec == "HETATM":
                hetatm_count += 1
                resname = line[17:20].strip().upper() if len(line) >= 20 else ""
                if resname in WATER_RESNAMES:
                    water_count += 1

    return {
        "format": "pdb",
        "models": max(models, 1) if (atom_count or hetatm_count) else 0,
        "atom_count": atom_count,
        "hetatm_count": hetatm_count,
        "water_count": water_count,
        "chain_ca": dict(chain_ca),
        "chain_residues": {k: len(v) for k, v in chain_residues.items()},
        "ca_bfactors": ca_bfactors,
    }


def parse_mmcif(path: Path) -> Dict:
    columns: List[str] = []
    in_atom_loop = False
    atom_count = 0
    hetatm_count = 0
    water_count = 0
    models_seen = set()
    chain_ca: Dict[str, int] = defaultdict(int)
    chain_residues: Dict[str, set] = defaultdict(set)
    ca_bfactors: List[float] = []

    with open_text(path) as fh:
        lines = iter(fh)
        for raw in lines:
            s = raw.strip()
            if not s or s.startswith("#"):
                if in_atom_loop and columns:
                    in_atom_loop = False
                continue
            if s == "loop_":
                columns = []
                in_atom_loop = False
                continue
            if s.startswith("_atom_site."):
                columns.append(s.split()[0])
                in_atom_loop = True
                continue
            if in_atom_loop and s.startswith("_"):
                in_atom_loop = False
                continue
            if in_atom_loop and columns:
                if s.startswith("data_") or s == "loop_":
                    in_atom_loop = False
                    continue
                try:
                    tokens = shlex.split(s)
                except ValueError:
                    tokens = s.split()
                if len(tokens) < len(columns):
                    continue
                col = {name: i for i, name in enumerate(columns)}
                group = tokens[col["_atom_site.group_PDB"]] if "_atom_site.group_PDB" in col else "ATOM"
                model_num = tokens[col["_atom_site.pdbx_PDB_model_num"]] if "_atom_site.pdbx_PDB_model_num" in col else "1"
                models_seen.add(model_num)
                if group == "ATOM":
                    atom_count += 1
                    if model_num != "1" and "1" in models_seen:
                        continue
                    atom_name = (
                        tokens[col["_atom_site.label_atom_id"]]
                        if "_atom_site.label_atom_id" in col
                        else tokens[col.get("_atom_site.auth_atom_id", 0)]
                    )
                    chain_idx = col.get("_atom_site.auth_asym_id", col.get("_atom_site.label_asym_id"))
                    chain = tokens[chain_idx] if chain_idx is not None else "_"
                    seq_idx = col.get("_atom_site.auth_seq_id", col.get("_atom_site.label_seq_id"))
                    resseq = tokens[seq_idx] if seq_idx is not None else ""
                    chain_residues[chain].add(resseq)
                    if atom_name == "CA":
                        chain_ca[chain] += 1
                        b_idx = col.get("_atom_site.B_iso_or_equiv")
                        if b_idx is not None:
                            try:
                                ca_bfactors.append(float(tokens[b_idx]))
                            except ValueError:
                                pass
                elif group == "HETATM":
                    hetatm_count += 1
                    comp_idx = col.get("_atom_site.label_comp_id", col.get("_atom_site.auth_comp_id"))
                    resname = tokens[comp_idx].upper() if comp_idx is not None else ""
                    if resname in WATER_RESNAMES:
                        water_count += 1

    return {
        "format": "mmcif",
        "models": len(models_seen) if models_seen else (1 if (atom_count or hetatm_count) else 0),
        "atom_count": atom_count,
        "hetatm_count": hetatm_count,
        "water_count": water_count,
        "chain_ca": dict(chain_ca),
        "chain_residues": {k: len(v) for k, v in chain_residues.items()},
        "ca_bfactors": ca_bfactors,
    }


def clean_pdb(
    src: Path,
    dest: Path,
    target_chain: Optional[str],
    target_model: int,
    strip_hetatm: bool,
) -> Tuple[int, int]:
    """Write a cleaned single-model PDB file. Returns (atoms_written, ca_written)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    current_model = 0
    has_models = False
    atoms_written = 0
    ca_written = 0

    with open_text(src) as inp, open(dest, "w", encoding="utf-8", newline="\n") as out:
        for line in inp:
            rec = line[:6].strip()
            if rec == "MODEL":
                has_models = True
                parts = line.split()
                try:
                    current_model = int(parts[1])
                except (IndexError, ValueError):
                    current_model += 1
                continue
            if rec == "ENDMDL":
                if has_models and current_model == target_model:
                    break
                continue
            if has_models and current_model != target_model:
                continue
            if rec in ("HEADER", "TITLE", "COMPND", "REMARK", "CRYST1"):
                out.write(line.rstrip("\r\n") + "\n")
                continue
            if rec == "ATOM":
                chain = (line[21:22].strip() or "_") if len(line) > 21 else "_"
                if target_chain and chain != target_chain:
                    continue
                out.write(line.rstrip("\r\n") + "\n")
                atoms_written += 1
                if line[12:16].strip() == "CA":
                    ca_written += 1
            elif rec == "HETATM" and not strip_hetatm:
                chain = (line[21:22].strip() or "_") if len(line) > 21 else "_"
                if target_chain and chain != target_chain:
                    continue
                resname = line[17:20].strip().upper() if len(line) >= 20 else ""
                if resname in WATER_RESNAMES:
                    continue
                out.write(line.rstrip("\r\n") + "\n")
            elif rec == "TER":
                chain = (line[21:22].strip() or "_") if len(line) > 21 else "_"
                if not target_chain or chain == target_chain:
                    out.write("TER\n")
        out.write("END\n")
    return atoms_written, ca_written


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validate and optionally clean .pdb / .cif 3D structures for PhageScope Foldseek upload."
    )
    parser.add_argument("input", type=Path, help="Input structure file (.pdb, .cif, .mmcif, or .gz)")
    parser.add_argument("--max-mb", type=float, default=DEFAULT_WEB_LIMIT_MB, help="Target web upload size limit in MB (default: 10)")
    parser.add_argument("--clean", type=Path, default=None, help="Write cleaned PDB file (PDB input only)")
    parser.add_argument("--chain", default=None, help="Keep only this chain ID when using --clean (e.g. A)")
    parser.add_argument("--model", type=int, default=1, help="Model number to extract when using --clean (default: 1)")
    parser.add_argument("--strip-hetatm", action="store_true", help="Drop all HETATM/ligand records when using --clean")
    args = parser.parse_args()

    if not args.input.is_file():
        print(f"[ERROR] File not found: {args.input}", file=sys.stderr)
        return 2

    file_bytes = args.input.stat().st_size
    file_mb = file_bytes / (1024 * 1024)
    fmt = detect_format(args.input)

    if fmt == "pdb":
        info = parse_pdb(args.input)
    elif fmt == "mmcif":
        info = parse_mmcif(args.input)
    else:
        print(f"[ERROR] Could not recognize PDB or mmCIF structure records in {args.input}", file=sys.stderr)
        return 1

    errors: List[str] = []
    warnings: List[str] = []

    total_ca = sum(info["chain_ca"].values())
    if info["atom_count"] == 0:
        errors.append("No protein ATOM coordinate records found.")
    if total_ca == 0:
        errors.append("No C-alpha (CA) backbone atoms found; Foldseek requires protein CA coordinates.")
    elif total_ca < 15:
        warnings.append(f"Only {total_ca} CA residue(s) found; very short peptides rarely yield Foldseek hits.")

    if file_mb > args.max_mb:
        warnings.append(
            f"File size is {file_mb:.2f} MB (exceeds {args.max_mb:g} MB). "
            "Extract a single chain/model with --clean --chain A --strip-hetatm to reduce size."
        )
    if str(args.input).endswith(".gz"):
        warnings.append("Input is gzip-compressed (.gz). Decompress before uploading to the web form.")
    if info["models"] > 1:
        warnings.append(f"Structure contains {info['models']} models (e.g. NMR ensemble); consider extracting --model 1.")
    if len(info["chain_ca"]) > 1:
        warnings.append(
            f"Structure contains {len(info['chain_ca'])} protein chains ({', '.join(sorted(info['chain_ca']))}). "
            "For single-domain searches, extracting one target chain avoids mixed hits."
        )
    if info["water_count"] > 0:
        warnings.append(f"Contains {info['water_count']:,} solvent/water HETATM records (removable via --strip-hetatm).")

    print(f"=== PhageScope 3D Structure Check ({args.input.name}) ===")
    print(f"Format          : {info['format'].upper()}")
    print(f"File size       : {file_mb:.2f} MB ({file_bytes:,} bytes)")
    print(f"Models          : {info['models']}")
    print(f"ATOM / HETATM   : {info['atom_count']:,} ATOM | {info['hetatm_count']:,} HETATM ({info['water_count']:,} water)")
    if info["chain_ca"]:
        chain_summary = ", ".join(f"{c}:{n} CA" for c, n in sorted(info["chain_ca"].items()))
        print(f"Chains (model 1): {chain_summary} (total={total_ca:,} CA)")

    bf = info["ca_bfactors"]
    if bf:
        mn, med, mx = min(bf), statistics.median(bf), max(bf)
        mean_b = statistics.mean(bf)
        print(f"B-factor/pLDDT  : mean={mean_b:.2f} | median={med:.2f} | range=[{mn:.2f}, {mx:.2f}]")
        # Heuristic note for predicted structures storing pLDDT in [0, 100] or [0, 1]
        if 0.0 <= mn and mx <= 100.0 and mean_b > 35.0:
            ge70 = sum(1 for v in bf if v >= 70.0) * 100.0 / len(bf)
            ge90 = sum(1 for v in bf if v >= 90.0) * 100.0 / len(bf)
            print(f"  (if pLDDT 0-100): >=70: {ge70:.1f}% | >=90: {ge90:.1f}%")
        elif 0.0 <= mn and mx <= 1.0:
            ge70 = sum(1 for v in bf if v >= 0.70) * 100.0 / len(bf)
            ge90 = sum(1 for v in bf if v >= 0.90) * 100.0 / len(bf)
            print(f"  (if pLDDT 0-1)  : >=0.70: {ge70:.1f}% | >=0.90: {ge90:.1f}%")

    if errors:
        print("\n[ERRORS — fix before uploading]")
        for e in errors:
            print(f"  - {e}")
    if warnings:
        print("\n[WARNINGS]")
        for w in warnings:
            print(f"  - {w}")
    if not errors and not warnings:
        print("\n[PASS] Ready for PhageScope Foldseek Structure Search.")

    if args.clean:
        if fmt != "pdb":
            print("\n[ERROR] --clean currently supports PDB inputs only.", file=sys.stderr)
            return 2
        atoms_w, ca_w = clean_pdb(args.input, args.clean, args.chain, args.model, args.strip_hetatm)
        out_mb = args.clean.stat().st_size / (1024 * 1024)
        print(
            f"\n[CLEAN] Wrote {atoms_w:,} ATOM records ({ca_w:,} CA, {out_mb:.2f} MB) -> {args.clean}"
        )

    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
