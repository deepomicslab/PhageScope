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
| [`fetch_protein_family.py`](fetch_protein_family.py) | Inspect global protein family stats (`--stats`), browse families by PHROG Level-1 class and Level-2 subcategory (`--browse-class`, `--browse-subcategory`, `pagesize <= 500`), and download family `members.tsv`, FAMSA/FastTree trees (`.json` & `.nwk`), synteny JSON, and paginated 3D `.tar` archives (`--after` resume). |
| [`fetch_protein_structure.py`](fetch_protein_structure.py) | Batch-check 3D structure availability across PhageScope's 9 structural sources (`<= 200` IDs/request) and download best primary `.pdb`/`.cif` models. |
| [`fetch_arvf.py`](fetch_arvf.py) | Inspect ARVF v2 facets (`--facets`), query AMR & Stress Resistance (`6,017` hits) and Virulence Factor (`63,728` hits) catalogs with multi-field filters, stream 27-column TSVs (`--export-tsv`), and export unique carrier phage accessions (`--accids-out`). |
| [`fetch_task_result.py`](fetch_task_result.py) | Poll and download online PhageScope analysis task results (`/api/tasks/detail/`, `/phages/`, `/proteins/`, Annotation v3 `/evidence/`, `/modules/` incl. automatic ARVF v2 AMR/VF TSV export, and raw result files) for both public Demo tasks and private tasks authenticated via Workspace Access Code (`X-Task-Token` header). |

### 3. Host Screening, Biosafety & Offline Downstream Utilities
| Script | Purpose |
| :--- | :--- |
| [`filter_host_provenance.py`](filter_host_provenance.py) | Download and filter the v2.2 Direct-Evidence Host Annotation Provenance archive (`~30 MB`, 1.35M core phages) by prokaryotic taxon, taxonomic rank, dataset, `--direct-only`, and `--isolates-only`. |
| [`screen_phage_safety.py`](screen_phage_safety.py) | Build an ARVF v2 biosafety & therapeutic suitability matrix TSV (lifestyle, CheckV completeness, Clinical AMR / Biocide / Stress breakdown, VFDB virulence factor categories, confidence tiers, anti-CRISPRs, CRISPR arrays, tRNAs, terminators) and export `strict_lytic_safe` accession lists (with optional `--allow-nonclinical-amr`). |
| [`extract_proteins_from_gff.py`](extract_proteins_from_gff.py) | Convert downloaded PhageScope `.fasta` + `.gff3` pairs offline into translated protein FASTA (`.faa`, Table 11), CDS FASTA (`.ffn`), and flat gene tables (`.tsv`), with optional `--product-filter` regex. |
| [`summarize_phage_cohort.py`](summarize_phage_cohort.py) | Stream-summarize and optionally filter any PhageScope metadata TSV (including multi-million-row `all_phage_meta_data_v2.tsv`): CheckV completeness, lifestyle, length quartiles/N50, top hosts, host sources, and taxonomy in text or Markdown. |
| [`filter_protein_tsv.py`](filter_protein_tsv.py) | Header-safe streaming filter and summary utility for the 20-column PhageScope annotated protein TSV (`all_phage_annotated_protein_meta_data_v2.tsv`, `17.41 GB` / `71.97M` rows, with `Protein_subcategory` at col 10); supports local `.tsv`/`.tsv.gz` files and remote HTTP Range sampling (`--sample-url`). |

---

## End-to-End Cookbook: Therapeutic Phage Screening & Lysin Extraction

The scripts compose cleanly through plain TSV and accession-list files:

```bash
# Step 1: Download the 30 MB v2.2 host provenance archive and extract experimental isolates targeting Klebsiella pneumoniae
python3 scripts/filter_host_provenance.py \
  --download --taxon "Klebsiella pneumoniae" --isolates-only \
  --out kp_isolates.tsv --accids-out kp_isolates_accids.txt

# Step 2: Screen candidate phages for virulent lifestyle + zero ARVF v2 VF/AMR hits + Complete/High-quality genomes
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

### Explore Protein Families, 20-Column Protein TSVs & Bulk 3D Structures
```bash
# Discover top Anti-CRISPR protein families via PHROG Level-1 + Level-2 filters
python3 scripts/fetch_protein_family.py \
  --browse-class "moron, auxiliary metabolic gene and host takeover" \
  --browse-subcategory "Anti-CRISPR" --pagesize 20 --out-dir out_pf

# Export members, tree, synteny, and first 3D .tar page for a family
python3 scripts/fetch_protein_family.py \
  --family-id PF_7780712 --members --tree --synteny --structures --max-structure-pages 1 --out-dir out_pf

# Batch-check and download best 3D models for specific protein IDs
python3 scripts/fetch_protein_structure.py \
  --protein-id "3300013102.a:Ga0157371_10012247_7" --download --out-dir out_3d

# Smoke-test header-safe streaming on a 2 MB remote slice of the 20-column bulk protein TSV
python3 scripts/filter_protein_tsv.py --sample-url --sample-mb 2 --summary
```

### Query & Export ARVF v2 AMR / Stress Resistance & Virulence Factor Catalogs
```bash
# Inspect live AMR & Stress Resistance facets (Clinical AMR, Biocide, Stress, drug classes)
python3 scripts/fetch_arvf.py --type amr --facets

# Stream all High-confidence Clinical AMR hits as a 27-column TSV in one request
python3 scripts/fetch_arvf.py --type amr --element-type "Clinical AMR" --confidence High \
  --export-tsv clinical_amr_high.tsv --accids-out clinical_amr_phages.txt

# Export all Shiga toxin (stx) virulence factor entries as a 27-column TSV
python3 scripts/fetch_arvf.py --type vf --search stx --export-tsv vf_stx.tsv
```

### Fetch Online Analysis Task Results (Public Demo & Private `X-Task-Token`)
```bash
# Inspect and export results for a public Demo task (Annotation v3 demo 48682)
python3 scripts/fetch_task_result.py \
  --task-id 48682 --phages --proteins --evidence --out-dir demo_48682

# Export ARVF v2 online screening results (JSON + AMR/VF TSVs) from public Demo 204
python3 scripts/fetch_task_result.py \
  --task-id 204 --module arvf --out-dir demo_204

# Fetch a private task using its Workspace Access Code (<TASK_ID>-<TOKEN>)
# Tokens are sent via the X-Task-Token HTTP header (or set PHAGESCOPE_TASK_TOKEN env var)
python3 scripts/fetch_task_result.py \
  --access-code "12345-<YOUR_16_CHAR_TOKEN>" --phages --proteins --out-dir task_12345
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

- [API & Bulk Data Changelog](../API_CHANGELOG.md)
- [REST API and Bulk Downloads Guide](https://phagescope.deepomics.org/tutorial/guide-api-and-downloads)
- [Data Downloads & Schemas](https://phagescope.deepomics.org/tutorial/database-download)
- [Web Platform](https://phagescope.deepomics.org)
