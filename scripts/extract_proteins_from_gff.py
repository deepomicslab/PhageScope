#!/usr/bin/env python3
"""
Extract translated protein sequences (.faa), CDS nucleotide sequences (.ffn), and a
flat gene annotation table (.tsv) offline from PhageScope .fasta + .gff3 files.

Uses NCBI Genetic Code Table 11 (Bacterial, Archaeal and Plant Plastid / Phage),
honors GFF3 strand (+/-) and phase (0/1/2), and supports product keyword filtering
(e.g. endolysin, tail fiber, terminase, integrase).

Standard library only (Python 3.8+, no external dependencies).

Examples:
  # Extract proteins (.faa) and gene table (.tsv) for a single phage
  python3 extract_proteins_from_gff.py --fasta NC_001609.1.fasta --gff NC_001609.1.gff3 \
      --out-faa NC_001609.1.faa --out-tsv NC_001609.1_genes.tsv

  # Batch-extract endolysins and tail proteins across a directory downloaded by fetch_phages.py
  python3 extract_proteins_from_gff.py --in-dir out_phages/ \
      --product-filter "lysin|holin|tail|terminase" --out-faa targets.faa --out-tsv targets.tsv
"""
import argparse
import csv
import gzip
import re
import sys
import urllib.parse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVNacgturyswkmbdhvn", "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")

# NCBI Translation Table 11 (Bacterial / Archaeal / Phage)
CODON_TABLE_11: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
ALT_START_CODONS_11 = {"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"}


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def load_fasta(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur_id: Optional[str] = None
    chunks: List[str] = []
    with open_text(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(chunks).upper()
                cur_id = s[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(s)
    if cur_id is not None:
        seqs[cur_id] = "".join(chunks).upper()
    return seqs


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def translate_table11(nt: str, phase: int = 0) -> str:
    seq = nt[phase:].replace("U", "T")
    aa: List[str] = []
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i : i + 3]
        if i == 0 and phase == 0 and codon in ALT_START_CODONS_11:
            aa.append("M")
        else:
            aa.append(CODON_TABLE_11.get(codon, "X"))
    if aa and aa[-1] == "*":
        aa.pop()
    return "".join(aa)


def parse_gff_attrs(attr_str: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for part in attr_str.split(";"):
        if "=" not in part:
            continue
        k, v = part.split("=", 1)
        attrs[k.strip()] = urllib.parse.unquote(v.strip())
    return attrs


def wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def process_pair(
    fasta_path: Path,
    gff_path: Path,
    product_re: Optional[re.Pattern],
    min_aa: int,
) -> List[Dict]:
    seqs = load_fasta(fasta_path)
    default_seq_id = next(iter(seqs.keys()), None)
    results: List[Dict] = []

    with open_text(gff_path) as fh:
        cds_idx = 0
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s == "##FASTA":
                break
            parts = s.split("\t")
            if len(parts) < 9:
                continue
            seqid, source, ftype, start_s, end_s, _score, strand, phase_s, attr_s = parts[:9]
            if ftype.upper() != "CDS":
                continue

            attrs = parse_gff_attrs(attr_s)
            product = attrs.get("product") or attrs.get("Note") or "unknown"
            if product_re and not product_re.search(product):
                continue

            genome = seqs.get(seqid)
            if genome is None and len(seqs) == 1 and default_seq_id is not None:
                genome = seqs[default_seq_id]
            if genome is None:
                continue

            start = max(1, int(start_s))
            end = min(len(genome), int(end_s))
            phase = int(phase_s) if phase_s in ("0", "1", "2") else 0
            cds_nt = genome[start - 1 : end]
            if strand == "-":
                cds_nt = revcomp(cds_nt)

            aa = translate_table11(cds_nt, phase=phase)
            if min_aa and len(aa) < min_aa:
                continue

            cds_idx += 1
            prot_id = attrs.get("protein_id") or attrs.get("ID") or f"{seqid}_CDS{cds_idx}"
            results.append(
                {
                    "phage_accession": seqid,
                    "protein_id": prot_id,
                    "source": source,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "length_nt": len(cds_nt),
                    "length_aa": len(aa),
                    "product": product,
                    "locus_tag": attrs.get("locus_tag", ""),
                    "nt_seq": cds_nt,
                    "aa_seq": aa,
                }
            )
    return results


def discover_pairs(in_dir: Path) -> List[Tuple[Path, Path]]:
    pairs: List[Tuple[Path, Path]] = []
    for gff in sorted(list(in_dir.glob("*.gff3")) + list(in_dir.glob("*.gff"))):
        stem = gff.stem
        for ext in (".fasta", ".fa", ".fna"):
            cand = gff.with_name(stem + ext)
            if cand.is_file():
                pairs.append((cand, gff))
                break
    return pairs


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Extract proteins (.faa), CDS (.ffn), and flat gene tables (.tsv) from PhageScope FASTA + GFF3."
    )
    parser.add_argument("--fasta", type=Path, help="Single phage nucleotide FASTA file")
    parser.add_argument("--gff", type=Path, help="Matching PhageScope GFF3 file")
    parser.add_argument("--in-dir", type=Path, help="Directory with matching <id>.fasta and <id>.gff3 pairs")
    parser.add_argument(
        "--product-filter",
        default="",
        help="Optional case-insensitive regex on GFF3 product field (e.g. 'lysin|holin|tail')",
    )
    parser.add_argument("--min-aa", type=int, default=0, help="Optional minimum protein length (aa)")
    parser.add_argument("--out-faa", type=Path, help="Output translated protein FASTA (.faa)")
    parser.add_argument("--out-ffn", type=Path, help="Output CDS nucleotide FASTA (.ffn)")
    parser.add_argument("--out-tsv", type=Path, help="Output flat gene annotation table (.tsv)")
    args = parser.parse_args()

    pairs: List[Tuple[Path, Path]] = []
    if args.fasta and args.gff:
        pairs.append((args.fasta, args.gff))
    elif args.in_dir:
        pairs = discover_pairs(args.in_dir)
    else:
        parser.print_help()
        return 0

    if not pairs:
        print("[ERROR] No matching FASTA + GFF3 pairs found.", file=sys.stderr)
        return 2

    product_re = re.compile(args.product_filter, re.IGNORECASE) if args.product_filter else None
    all_genes: List[Dict] = []
    for fa, gff in pairs:
        all_genes.extend(process_pair(fa, gff, product_re, args.min_aa))

    print(f"Processed {len(pairs)} genome pair(s) -> extracted {len(all_genes):,} CDS record(s).")

    if args.out_faa:
        args.out_faa.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out_faa, "w", encoding="utf-8", newline="\n") as fh:
            for g in all_genes:
                fh.write(
                    f">{g['protein_id']} [{g['phage_accession']}:{g['start']}..{g['end']}({g['strand']})] "
                    f"{g['product']}\n{wrap(g['aa_seq'])}\n"
                )
        print(f"Saved protein FASTA -> {args.out_faa}")

    if args.out_ffn:
        args.out_ffn.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out_ffn, "w", encoding="utf-8", newline="\n") as fh:
            for g in all_genes:
                fh.write(
                    f">{g['protein_id']} [{g['phage_accession']}:{g['start']}..{g['end']}({g['strand']})] "
                    f"{g['product']}\n{wrap(g['nt_seq'])}\n"
                )
        print(f"Saved CDS FASTA     -> {args.out_ffn}")

    if args.out_tsv:
        args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
        fields = [
            "phage_accession", "protein_id", "source", "start", "end",
            "strand", "length_nt", "length_aa", "product", "locus_tag",
        ]
        with open(args.out_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            w.writerows(all_genes)
        print(f"Saved gene table    -> {args.out_tsv}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
