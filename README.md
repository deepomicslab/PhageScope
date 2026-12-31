<p align="center">
  <a href="https://phagescope.deepomics.org/">
    <img src="https://phagescope.deepomics.org/og-card.png" alt="PhageScope v2.2 — Global Bacteriophage Genome, Host & 3D Protein Structure Database" width="820" />
  </a>
</p>

<p align="center">
  <a href="https://phagescope.deepomics.org/"><img src="https://img.shields.io/badge/Web_Platform-phagescope.deepomics.org-1c5fa8?style=flat-square" alt="Web Platform" /></a>
  <a href="https://phagescope.deepomics.org/tutorial"><img src="https://img.shields.io/badge/Documentation-User_Guides_%26_API-243b6b?style=flat-square" alt="Documentation" /></a>
  <a href="https://doi.org/10.1093/nar/gkag1226"><img src="https://img.shields.io/badge/NAR_2026-10.1093%2Fnar%2Fgkag1226-0d6859?style=flat-square" alt="NAR 2026" /></a>
  <a href="https://doi.org/10.1093/nar/gkad979"><img src="https://img.shields.io/badge/NAR_2024-10.1093%2Fnar%2Fgkad979-0d6859?style=flat-square" alt="NAR 2024" /></a>
  <a href="https://doi.org/10.5281/zenodo.25555734"><img src="https://img.shields.io/badge/Zenodo_Dataset-10.5281%2Fzenodo.25555734-1c5fa8?style=flat-square" alt="Zenodo Dataset DOI" /></a>
  <a href="https://creativecommons.org/licenses/by/4.0/"><img src="https://img.shields.io/badge/License-CC_BY_4.0-475569?style=flat-square" alt="CC BY 4.0" /></a>
</p>

# PhageScope (v2.2)

**PhageScope** ([https://phagescope.deepomics.org](https://phagescope.deepomics.org)) is an open-access bacteriophage database, automated online analysis platform, and interactive visualization suite developed by the **DeepOmics Lab**, City University of Hong Kong. No login or API key is required for browsing, online pipelines, bulk downloads, or REST API queries.

- **Web Platform:** [https://phagescope.deepomics.org](https://phagescope.deepomics.org)
- **Documentation & Workflow Guides:** [https://phagescope.deepomics.org/tutorial](https://phagescope.deepomics.org/tutorial)
- **API & Bulk Data Changelog:** [`API_CHANGELOG.md`](API_CHANGELOG.md)
- **Helper Scripts (`scripts/`):** [`scripts/README.md`](scripts/README.md)
- **News & Updates:** [https://phagescope.deepomics.org/news](https://phagescope.deepomics.org/news)
- **Publications & Citations (250+ citing studies):** [https://phagescope.deepomics.org/publications](https://phagescope.deepomics.org/publications)

---

## Database Scale (v2.2)

| Layer | Coverage in PhageScope v2.2 | Standards & Resources |
| :--- | :--- | :--- |
| **Phage Genomes** | **2,576,926** phage records (**1,350,637** uniformly annotated core genomes + **1,226,289** mapped sequences) | **26** source collections across **12** ecological niches (incl. DeepOmics Lab **TemPhD**, RefSeq, GenBank, PhagesDB, IMG/VR, MetaVR, GPD, MGV, GOV2, CHVD, UHGV, etc.) |
| **Species-Level vOTUs & Taxonomy** | **607,395** MIUViG vOTUs (**152,402** multi-member); **67.1%** taxonomically classified | **ICTV MSL41.v1** (realm to species); **CheckV** completeness tiers |
| **Direct-Evidence Host Atlas** | **910,323** resolved core phages (**67.4%**) across **80** phyla, **2,421** genera, **6,811** species | Curated isolates, excised/aligned prophages, 4.49M CRISPR spacers, 2.06M host tRNAs, 95% ANI vOTU consensus; formal 6-rank **NCBI Taxonomy** |
| **Proteins & Protein Families** | **131,511,404** indexed proteins (**71,973,306** core); **12,610,425** families & **15,570,596** subfamilies | **PHROG 10 categories / 59 subcategories** (20-column bulk TSV, `17.41 GB`), two-stage MMseqs2 clustering, **FAMSA + FastTree (LG+CAT)** trees, and gene-neighborhood synteny |
| **3D Protein Structures** | **31.2 million** 3D protein structure models directly covering **6.67M** core proteins (**58.3M+** clustered members) | **9** sources (**RCSB PDB**, **METAVR** AF3, **VAD** AF2, **BFVD v3**, **PhaRBP**, **Viro3D**, **ESMFold**, **GMPS**, **Phold**); embedded **Mol\*** viewer |
| **Functional & Safety Elements** | **8.48M** terminators · **5.88M** transmembrane · **1.25M** tRNA/tmRNA · **436.7K** anti-CRISPR · **96.9K** CRISPR arrays · **63,728** virulence factors · **6,017** AMR & stress resistance genes (`2,203` Clinical AMR, `1,904` Biocide, `1,910` Stress) | TransTermHP, TMHMM, ARAGORN, tRNAscan-SE, Anti-CRISPRdb, AcRanker, CRISPRCasFinder, **ARVF v2** (AMRFinderPlus, CARD, ResFinder, VFDB) |

<p align="center">
  <img src="https://phagescope.deepomics.org/tutorial-assets/Figures/overview.jpg" alt="PhageScope platform overview" width="800" />
</p>

---

## Automated Online Analysis & Interactive Visualization

Run full pipelines or individual modules directly in the browser without installation:

- **Metagenomic Assembly & Contig QC:** **PALACE** paired-end phage assembly (SRA / `fastq.gz` URL / upload), **viralVerify** contig classification, and **CheckV** completeness scoring.
- **ORF Prediction & Two-Tier Protein Functional Annotation:** **Prodigal-gv** (automatic alternative genetic code detection) paired with **Swiss-Prot**, **PHROG v4**, **Phold**, **VOGdb**, **Pfam-A**, and **ProstT5 + Foldseek** 3D homology into **10 PHROG categories / 59 subcategories**, with an interactive circular **Summary** ring and in-browser **Boltz-2** 3D superpositions for 3D-annotated hits.
- **Host, Taxonomy & Lifestyle (with Cross-Validation):**
  - **Host Assignment (v2.2):** Direct biological evidence matching + **iPHoP (v1.4.2)** fallback (`≥ 1 kb`, GTDB r226, score ≥ 90), with optional **CHERRY** cross-validation, interactive Phage–Host Sankey diagrams, and zoomable **Genome Evidence Maps**.
  - **Taxonomy & Lifestyle:** **ICTV MSL41.v1** classification via **taxMyPhage + geNomad + VITAP** (optional **PhaGCN** and legacy **HMM/VOG**) and lifestyle prediction via **Graphage** (optional **PhaTYP**).
- **Safety & Cargo Screening (ARVF v2):** Multi-database screening for AMR & stress resistance genes (**Clinical AMR**, **Biocide**, **Stress**) and virulence factors via **AMRFinderPlus v4.2.22 + CARD v4.0.2 + ResFinder + VFDB 2026** with phage-intrinsic filtering (**Guard v3**), 12 kb operon context, and interactive Resistome/Virulome Landscape, Circos Chord, and Genomic Locus views.
- **3D Structural Homology Search:**
  - **Foldseek Structure Search:** Search `.pdb`/`.cif` structures or protein FASTA sequences (via **ProstT5** 3Di) against **2,160,765** non-singleton PhageScope protein families.
  - **TM-Vec / DeepBLAST:** Nucleotide FASTA remote structural similarity search against Swiss-Prot.
- **Comparative Genomics & Publication Figures:** MMseqs2 genome clustering, linear/circular BLASTP alignments, Alfpy comparative trees, circular/linear ORF maps, and embedded **Mol\*** 3D viewers with direct **SVG / PNG / PDB / mmCIF / GFF3 / FASTA** export.

---

## Helper Scripts (`scripts/`)

Zero-dependency Python 3 (3.8+) command-line utilities for validating web uploads, querying the public REST API, screening therapeutic candidates, and processing downloaded genomes and structures offline. See [`scripts/README.md`](scripts/README.md) for full examples and an end-to-end therapeutic screening workflow.

| Category | Script | What It Does |
| :--- | :--- | :--- |
| **Pre-Upload QC** | [`scripts/check_fasta_for_upload.py`](scripts/check_fasta_for_upload.py) | Validate DNA/protein FASTA syntax, duplicate IDs, lengths (`< 1 kb` iPHoP check), and 10 MB limit; clean and split into `<= 9.5 MB` upload chunks. |
| **Pre-Upload QC** | [`scripts/check_structure_for_foldseek.py`](scripts/check_structure_for_foldseek.py) | Validate `.pdb`/`.cif` chains, `CA` atoms, waters/HETATM, and pLDDT/B-factors; extract clean single-chain/model PDBs for Foldseek search. |
| **Public API** | [`scripts/fetch_phages.py`](scripts/fetch_phages.py) | Fetch phage metadata, vOTU details, catalog pages, and batch-download `.fasta`, `.gff3`, and `.gbk` files. |
| **Public API** | [`scripts/fetch_votu_members.py`](scripts/fetch_votu_members.py) | Browse 607,395 MIUViG vOTUs and export member genome tables and accession lists by CheckV quality. |
| **Public API** | [`scripts/fetch_protein_family.py`](scripts/fetch_protein_family.py) | Browse families by PHROG Level-1 class & Level-2 subcategory (`--browse-class`, `--browse-subcategory`) and export `members.tsv`, FAMSA/FastTree trees (`.nwk`), synteny JSON, and paginated 3D `.tar` bundles. |
| **Public API** | [`scripts/fetch_protein_structure.py`](scripts/fetch_protein_structure.py) | Batch-check 9-source 3D structure availability (`<= 200` IDs/request) and download best `.pdb`/`.cif` models. |
| **Public API** | [`scripts/fetch_arvf.py`](scripts/fetch_arvf.py) | Inspect ARVF v2 facets (`--facets`), filter AMR & stress resistance (`6,017`) or virulence factor (`63,728`) catalogs, and stream 27-column TSVs (`--export-tsv`). |
| **Online Tasks** | [`scripts/fetch_task_result.py`](scripts/fetch_task_result.py) | Poll and download results for public Demo tasks (incl. ARVF v2 TSV export on Demo `204`) or private online tasks authenticated via Workspace Access Code (`X-Task-Token` header). |
| **Host & Safety** | [`scripts/filter_host_provenance.py`](scripts/filter_host_provenance.py) | Download and filter the 30 MB v2.2 Direct-Evidence Host Provenance archive (`1.35M` phages) by taxon, rank, dataset, `--direct-only`, and `--isolates-only`. |
| **Host & Safety** | [`scripts/screen_phage_safety.py`](scripts/screen_phage_safety.py) | Build an ARVF v2 biosafety matrix TSV (lifestyle, CheckV, Clinical AMR / Biocide / Stress breakdown, VFDB categories, anti-CRISPR, CRISPR, tRNAs) and export `strict_lytic_safe` candidates. |
| **Offline Tools** | [`scripts/extract_proteins_from_gff.py`](scripts/extract_proteins_from_gff.py) | Convert PhageScope `.fasta` + `.gff3` pairs offline into Table 11 `.faa` proteins, `.ffn` CDS, and gene TSVs with `--product-filter`. |
| **Offline Tools** | [`scripts/summarize_phage_cohort.py`](scripts/summarize_phage_cohort.py) | Stream-summarize and filter any PhageScope metadata TSV (CheckV, lifestyle, length quartiles/N50, top hosts & taxa) in text or Markdown. |
| **Offline Tools** | [`scripts/filter_protein_tsv.py`](scripts/filter_protein_tsv.py) | Header-safe streaming filter & summary for the **20-column** annotated protein TSV (`17.41 GB`, `71.97M` rows, with `Protein_subcategory` at col 10), including remote HTTP Range sampling. |

---

## Programmatic Access & Bulk Downloads (CC BY 4.0)

All datasets, annotations, host provenance tables, and 3D structure bundles are openly accessible without authentication via the [Download](https://phagescope.deepomics.org/download) page or the public read-only REST API (`https://phagescope.deepomics.org/api`):

```bash
# 1. Fetch JSON metadata for Enterobacteria phage P4 (NC_001609.1)
curl -s "https://phagescope.deepomics.org/api/phage/detail?accid=NC_001609.1" | python3 -m json.tool | head -n 25

# 2. Download nucleotide FASTA and GFF3 annotation
curl -s "https://phagescope.deepomics.org/api/phage/fasta/?phageid=20" -o phage_20.fasta
curl -s "https://phagescope.deepomics.org/api/phage/gff/?phageid=20"   -o phage_20.gff3

# 3. Download the v2.2 Direct-Evidence Host Annotation Provenance archive (30 MB)
curl -LO https://phagescope.deepomics.org/public-downloads/host-provenance/phagescope-host-provenance-2026-12-18.tar.gz

# 4. Browse Anti-CRISPR protein families (PHROG two-tier filter) & download members/3D archive
curl -s "https://phagescope.deepomics.org/api/protein_families/?dominant_class=moron,%20auxiliary%20metabolic%20gene%20and%20host%20takeover&dominant_subcategory=Anti-CRISPR&page=1&pagesize=5" | python3 -m json.tool | head -n 30
curl -s "https://phagescope.deepomics.org/api/protein_family/members.tsv?family_id=PF_7780712" -o PF_7780712_members.tsv
curl -s "https://phagescope.deepomics.org/api/protein/structure/bulk/download/?family_id=PF_7780712" -o PF_7780712_3d.tar

# 5. Fetch a private online analysis task using its Workspace Access Code token (X-Task-Token header)
curl -H "X-Task-Token: <YOUR_16_CHAR_TOKEN>" \
  "https://phagescope.deepomics.org/api/tasks/detail/?taskid=<TASK_ID>"

# 6. Query ARVF v2 AMR & Stress Resistance facets and export filtered 27-column TSVs
curl -s "https://phagescope.deepomics.org/api/phage_antimicrobial_resistance_gene/facets/" | python3 -m json.tool | head -n 25
curl -s "https://phagescope.deepomics.org/api/phage_antimicrobial_resistance_gene/export/?element_type=Clinical%20AMR&confidence_tier=High" -o clinical_amr_high.tsv

# 7. Stream the 20-column merged annotated protein TSV (17.41 GB, 71.97M rows; parse by header name)
curl -LO https://phageapi.deepomics.org/files/Download/Annotated_protein_meta_data_v2/all_phage_annotated_protein_meta_data_v2.tsv
```

A permanent versioned snapshot of the core PhageScope v2.2 metadata, direct-evidence host provenance, and functional element tables is archived on Zenodo ([doi:10.5281/zenodo.25555734](https://doi.org/10.5281/zenodo.25555734)). See [`API_CHANGELOG.md`](API_CHANGELOG.md) for schema migrations (ARVF v2 27-column TSVs, `19 -> 20` protein columns, `X-Task-Token` auth, `pagesize <= 500`) and [REST API and Bulk Downloads](https://phagescope.deepomics.org/tutorial/guide-api-and-downloads) for full API documentation.

---

## Citation

If you use PhageScope in your research, please cite:

- **PhageScope 2.0:** Wang Y, Yang S, Wang R, Wang X, Li S. *PhageScope 2.0: a million-scale resource for integrated exploration of phage genomic, functional, and structural diversity.* **Nucleic Acids Research**, 2026, gkag1226. https://doi.org/10.1093/nar/gkag1226
- **PhageScope 1.0:** Wang RH, Yang S, Liu Z, Zhang Y, Wang X, Xu Z, Wang J, Li SC. *PhageScope: a well-annotated bacteriophage database with automatic analyses and visualizations.* **Nucleic Acids Research**, 2024, 52(D1):D756–D761. https://doi.org/10.1093/nar/gkad979

```bibtex
@article{Wang2026PhageScope2,
  title   = {{PhageScope} 2.0: a million-scale resource for integrated exploration of phage genomic, functional, and structural diversity},
  author  = {Wang, Yichun and Yang, Shuo and Wang, Ruohan and Wang, Xueying and Li, Shuaicheng},
  journal = {Nucleic Acids Research},
  eid     = {gkag1226},
  year    = {2026},
  doi     = {10.1093/nar/gkag1226}
}

@article{Wang2024PhageScope,
  title   = {{PhageScope}: a well-annotated bacteriophage database with automatic analyses and visualizations},
  author  = {Wang, Ruo Han and Yang, Shuo and Liu, Zhixuan and Zhang, Yuanzheng and Wang, Xueying and Xu, Zixin and Wang, Jianping and Li, Shuai Cheng},
  journal = {Nucleic Acids Research},
  volume  = {52},
  number  = {D1},
  pages   = {D756--D761},
  year    = {2024},
  doi     = {10.1093/nar/gkad979}
}
```

## Contact & Issues

- **Bug Reports & Feature Requests:** [GitHub Issues](https://github.com/deepomicslab/PhageScope/issues)
- **Principal Investigator:** Prof. Shuai Cheng Li (`shuaicli@cityu.edu.hk`)
- **Platform Contact:** Shuo Yang (`syang58-c@my.cityu.edu.hk`)
