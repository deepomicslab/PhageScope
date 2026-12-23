# PhageScope Helper Scripts

Zero-dependency Python 3 (3.8+) command-line utilities for validating web uploads, querying public PhageScope v2.2 read-only REST APIs, screening therapeutic phage candidates, and processing downloaded genomes, annotations, and 3D structures locally.

No registration, API key, or third-party `pip` packages are required.

---

## Script Directory

### 1. Pre-Upload Validation & Cleaning
| Script | Purpose |
| :--- | :--- |
| [`check_fasta_for_upload.py`](check_fasta_for_upload.py) | Validate DNA/protein FASTA syntax, alphabet, duplicate IDs, contig lengths (`< 1,000 bp` iPHoP note), and 10 MB upload limits; optionally clean headers/line endings and split into `<= 9.5 MB` chunks. |
| [`check_structure_for_foldseek.py`](check_structure_for_foldseek.py) | Validate `.pdb` / `.cif` (mmCIF) files before online Foldseek Structure Search: inspect models, chains, `CA` residue counts, water/HETATM bloat, and B-factor/pLDDT distribution; optionally extract a single clean chain/model PDB. |

### 2. Public API Data Fetching
| Script | Purpose |
| :--- | :--- |
| [`fetch_phages.py`](fetch_phages.py) | Query phage metadata and vOTU details via `/api/phage/` & `/api/votu/detail/`, export metadata TSVs, and batch-download `.fasta`, `.gff3`, and `.gbk` files. |
| [`fetch_votu_members.py`](fetch_votu_members.py) | Browse 607,395 species-level MIUViG vOTUs (`/api/votu/`) and export member genome tables and accession lists (`/api/votu/members/`) with optional CheckV quality and representative filters. |
| [`fetch_protein_family.py`](fetch_protein_family.py) | Inspect global protein family stats (`--stats`), browse families by functional class (`--browse-class lysis`), and download family `members.tsv`, FAMSA/FastTree trees (`.json` & `.nwk`), synteny JSON, and paginated 3D `.tar` archives (`--after` resume). |
| [`fetch_protein_structure.py`](fetch_protein_structure.py) | Batch-check 3D structure availability across PhageScope's 9 structural sources (`<= 200` IDs/request) and download best primary `.pdb`/`.cif` models. |

### 3. Host Screening, Biosafety & Offline Downstream Utilities
| Script | Purpose |
| :--- | :--- |
| [`filter_host_provenance.py`](filter_host_provenance.py) | Download and filter the v2.2 Direct-Evidence Host Annotation Provenance archive (`~30 MB`, 1.35M core phages) by prokaryotic taxon, taxonomic rank, dataset, `--direct-only`, and `--isolates-only`. |
| [`screen_phage_safety.py`](screen_phage_safety.py) | Build a biosafety & therapeutic suitability matrix TSV (lifestyle, CheckV completeness, VFDB virulence factors, CARD AMR genes, anti-CRISPRs, CRISPR arrays, tRNAs, terminators) and export `strict_lytic_safe` accession lists. |
| [`extract_proteins_from_gff.py`](extract_proteins_from_gff.py) | Convert downloaded PhageScope `.fasta` + `.gff3` pairs offline into translated protein FASTA (`.faa`, Table 11), CDS FASTA (`.ffn`), and flat gene tables (`.tsv`), with optional `--product-filter` regex. |
| [`summarize_phage_cohort.py`](summarize_phage_cohort.py) | Stream-summarize and optionally filter any PhageScope metadata TSV (including multi-million-row `all_phage_meta_data_v2.tsv`): CheckV completeness, lifestyle, length quartiles/N50, top hosts, host sources, and taxonomy in text or Markdown. |

---

## End-to-End Cookbook: Therapeutic Phage Screening & Lysin Extraction

The scripts compose cleanly through plain TSV and accession-list files:

```bash
# Step 1: Download the 30 MB v2.2 host provenance archive and extract experimental isolates targeting Klebsiella pneumoniae
python3 scripts/filter_host_provenance.py \
  --download --taxon "Klebsiella pneumoniae" --isolates-only \
  --out kp_isolates.tsv --accids-out kp_isolates_accids.txt

# Step 2: Screen candidate phages for virulent lifestyle + zero VFDB/CARD hits + Complete/High-quality genomes
python3 scripts/screen_phage_safety.py \
  --accid-file kp_isolates_accids.txt --max-phages 25 \
  --out kp_safety_matrix.tsv --safe-accids-out kp_safe_accids.txt

# Step 3: Download FASTA + GFF3 for the safe candidates and extract candidate endolysins/holins offline
python3 scripts/fetch_phages.py \
  --accid-file kp_safe_accids.txt --download fasta,gff --out-dir kp_genomes/

python3 scripts/extract_proteins_from_gff.py \
  --in-dir kp_genomes/ --product-filter "lysin|holin|tail" \
  --out-faa kp_targets.faa --out-tsv kp_targets.tsv

# Step 4: Summarize the screened cohort in Markdown
python3 scripts/summarize_phage_cohort.py kp_safety_matrix.tsv --markdown
```

---

## Quick Examples for Other Workflows

### Validate FASTA & 3D Structures Before Web Upload
```bash
# Check a phage FASTA and split into <= 9.5 MB chunks for web upload
python3 scripts/check_fasta_for_upload.py large_virome.fasta \
  --min-len 1000 --split-dir upload_chunks/ --split-mb 9.5

# Inspect a 3D model and clean Chain A / Model 1 for Foldseek Structure Search
python3 scripts/check_structure_for_foldseek.py my_model.pdb \
  --clean my_model_chainA.pdb --chain A --model 1 --strip-hetatm
```

### Explore Protein Families & Bulk 3D Structures
```bash
# Discover top lysis protein families
python3 scripts/fetch_protein_family.py --browse-class lysis --pagesize 20 --out-dir out_pf

# Export members, tree, synteny, and first 3D .tar page for a family
python3 scripts/fetch_protein_family.py \
  --family-id PF_3958225 --members --tree --synteny --structures --max-structure-pages 1 --out-dir out_pf

# Batch-check and download best 3D models for specific protein IDs
python3 scripts/fetch_protein_structure.py \
  --protein-id "3300013102.a:Ga0157371_10012247_7" --download --out-dir out_3d
```

### Browse & Export Species-Level MIUViG vOTUs
```bash
# Export Complete/High-quality members of vOTU_0000001
python3 scripts/fetch_votu_members.py \
  --votuid vOTU_0000001 --quality Complete,High-quality \
  --out-tsv vOTU_0000001_hq.tsv --accids-out vOTU_0000001_hq_accids.txt
```

---

## Fair Use & Rate Limits

- All networked scripts are single-threaded, enforce polite inter-request delays, honor `HTTP 429` / `Retry-After` responses, and apply safe default batch caps (`screen_phage_safety.py`: `--max-phages 100`; `fetch_protein_family.py --structures`: `--max-structure-pages 1`, ~1,000 structures per page).
- For database-wide analyses across hundreds of thousands of phages, download the bulk archives from the [Download](https://phagescope.deepomics.org/download) page (or use `filter_host_provenance.py` / `summarize_phage_cohort.py` offline) instead of iterating over the entire database via per-record API calls.

---

## Documentation

- [REST API and Bulk Downloads Guide](https://phagescope.deepomics.org/tutorial/guide-api-and-downloads)
- [Data Downloads & Schemas](https://phagescope.deepomics.org/tutorial/database-download)
- [Web Platform](https://phagescope.deepomics.org)
