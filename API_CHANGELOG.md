# PhageScope API & Bulk Data Changelog

This changelog tracks changes to the public PhageScope REST API (`https://phagescope.deepomics.org/api`), bulk download schemas (`https://phagescope.deepomics.org/download`), and online task access authentication so script and pipeline maintainers can upgrade cleanly.

For runnable zero-dependency Python examples covering every feature below, see [`scripts/`](scripts/README.md).

---

## 2026-12-29 — Submission Idempotency & Missing-Module Status Hardening

- **Content-Bound Idempotency (`POST /analyze/*`)**: Requests supplying `X-Idempotency-Key` are now bound to the full request content hash (including uploaded FASTA/FASTQ payload bytes). Reusing an existing key with a different payload returns `HTTP 409` (`IDEMPOTENCY_KEY_CONFLICT`) rather than silently returning an unrelated task.
- **Active PALACE Deduplication**: Submitting a duplicate in-flight PALACE job now returns `HTTP 409` (`DUPLICATE_SUBMISSION`) with `data.taskid` pointing to the active task.
- **Explicit `404` for Unexecuted Modules and Missing Files**: Querying task result endpoints (`/api/tasks/result/proteins/`, `/quality/`, `/phage/crisprs/`, `/phage/arvgs/`, `/modules/`) for a module that was not selected in the job now returns `HTTP 404` (`MODULE_NOT_EXECUTED`) instead of `HTTP 503`. Missing output files on `/api/tasks/result/download/` return `HTTP 404` instead of `HTTP 500`.
- **Phage ID Validation Cap**: `/analyze/inputcheck/` now matches `/analyze/pipline/` at up to `200` Phage IDs per request and returns explicit `missing_ids` when unknown IDs are supplied.

---

## 2026-12-27 — Private Task Access Security (`X-Task-Token`) & Rate-Limit Controls

### Breaking Change for Scripts Fetching Private Online Tasks
Newly submitted online analysis tasks (`POST /analyze/*`) are now private to the submitting browser session / caller and return a 16-character URL-safe `data.access_token` at submission time (displayed in the web UI as **Access Code** `<TASK_ID>-<TOKEN>`).

- **Required Authentication for Private Task Endpoints** (`/api/tasks/detail/`, `/api/tasks/detail/log/`, `/api/tasks/result/...`, `/api/tasks/result/download/<path>/`):
  - **Recommended:** Send the token in the `X-Task-Token: <token>` HTTP header (avoids exposing tokens in URLs or shell logs).
  - **Alternatives:** Pass `?token=<token>` as a query parameter, or send the submitting session ID in `X-User-Id` / `userId` cookie.
  - Unauthorized requests return `HTTP 403` with `{"code": "TASK_ACCESS_DENIED", ...}`.
  - Jobs still running return `HTTP 409` (`RESULT_NOT_READY`); failed jobs return `HTTP 409` (`RESULT_FAILED`).
- **Unchanged Public Endpoints:**
  - All database catalog endpoints (`/api/phage/`, `/api/votu/`, `/api/hosts/`, `/api/protein_families/`, `/api/protein/structure/...`) remain completely public without authentication.
  - Public **Demo** tasks (e.g., `taskid=48682`) remain openly accessible without a token.
- **Migration Example:** See [`scripts/fetch_task_result.py`](scripts/fetch_task_result.py):
  ```bash
  # Inspect a public Demo task (no token needed)
  python3 scripts/fetch_task_result.py --task-id 48682 --summary

  # Fetch a private task using its Workspace Access Code (<TASK_ID>-<TOKEN>)
  python3 scripts/fetch_task_result.py --access-code "12345-<YOUR_TOKEN>" --phages --proteins --out-dir task_out/
  ```

### Pagination Cap & Rate-Limit Headers
- Paginated catalog endpoints (`/api/phage/`, `/api/votu/`, `/api/protein_families/`, etc.) enforce `pagesize <= 500`.
- API responses include `X-RateLimit-Limit` headers (`600` requests per window). Scripts should stay single-threaded and honor `HTTP 429` / `Retry-After`.

---

## 2026-12-23 — 20-Column Annotated Protein TSVs, PHROG Subcategory Filters & Annotation/Taxonomy v3

### Schema Change: Annotated Protein Bulk TSVs (19 Columns → 20 Columns)
All merged and per-dataset annotated protein metadata tables (`all_phage_annotated_protein_meta_data_v2.tsv`, `17.41 GB`, `71,973,306` rows; and per-dataset `*_annotated_protein_meta_data_v2.tsv`) were rebuilt under standardized **PHROG 10 categories / 59 subcategories**.

- **What Changed:** Inserted **`Protein_subcategory`** at **column 10** (immediately after `Protein_classification`), expanding the file from 19 to **20 tab-separated columns**.
- **Action Required for Existing Scripts:** Parse protein TSV files by **header name** (`csv.DictReader`, `pandas.read_csv(..., sep="\t")`), never by fixed 0-based column index (`row[9]`, `row[10]`, ...).
- **Runnable Streaming Example:** See [`scripts/filter_protein_tsv.py`](scripts/filter_protein_tsv.py) (works on both local `.tsv`/`.tsv.gz` files and remote HTTP slices).

| Col | Header Name | Description |
| ---: | :--- | :--- |
| 1 | `Phage_ID` | Phage genome accession |
| 2 | `Protein_source` | Source dataset identifier |
| 3 | `Function_prediction_source` | Evidence source (e.g., `SwissProt:...`, `PHROG`, `Phold`, `VOGdb`, `Pfam`) |
| 4 | `Start` | Gene start coordinate (1-based) |
| 5 | `Stop` | Gene stop coordinate |
| 6 | `Strand` | Coding strand (`+` or `-`) |
| 7 | `Protein_ID` | Unique protein record identifier |
| 8 | `Product` | Standardized protein product description |
| 9 | `Protein_classification` | PHROG Level-1 functional category (10 standard classes) |
| **10** | **`Protein_subcategory`** | **NEW — PHROG Level-2 functional subcategory (59 standard subcategories)** |
| 11 | `Molecular_weight` | Predicted molecular weight (Da) |
| 12 | `Aromaticity` | Aromatic amino acid fraction |
| 13 | `Instability_index` | ProtParam instability index |
| 14 | `Isoelectric_point` | Predicted isoelectric point (pI) |
| 15 | `Helix_fraction` | Alpha-helix secondary structure fraction |
| 16 | `Turn_fraction` | Turn secondary structure fraction |
| 17 | `Sheet_fraction` | Beta-sheet secondary structure fraction |
| 18 | `Reduced_coefficient` | Molar extinction coefficient (reduced cysteines) |
| 19 | `Oxidized_coefficient` | Molar extinction coefficient (disulfide bridges) |
| 20 | `Phage_source` | Source database name |

### New Protein Family Filter Parameters (`GET /api/protein_families/`)
- Added **`dominant_subcategory`** filter alongside **`dominant_class`** (accepts exact PHROG Level-1 category and Level-2 subcategory names):
  ```bash
  curl -s "https://phagescope.deepomics.org/api/protein_families/?dominant_class=moron,%20auxiliary%20metabolic%20gene%20and%20host%20takeover&dominant_subcategory=Anti-CRISPR&page=1&pagesize=20"
  ```
- Family JSON payloads (`/api/protein_families/`, `/api/protein_family/detail`) now include `dominant_subcategory`, `consensus_function_class`, `consensus_function_subcategory`, and `dominant_class_frac`; `/api/protein_family/members.tsv` includes `Protein_subcategory`.
- Updated [`scripts/fetch_protein_family.py`](scripts/fetch_protein_family.py) with `--browse-subcategory` and `pagesize <= 500`.

### New Online Task Result Endpoints (Annotation v3 & Taxonomy v3)
- `GET /api/tasks/result/annotation/evidence/?taskid=<ID>` (optional `&phageid=` / `&protein_id=`): Structured evidence provenance for online **Prodigal-gv + PHROG v4 / Phold / ProstT5 + Foldseek** runs.
- `GET /api/tasks/result/annotation/compare_3d/?taskid=<ID>&...` and `/compare_3d/pdb/`: Precomputed **Boltz-2** query vs. Phold reference 3D superposition metrics and coordinates.
- Online taxonomy results now emit canonical **ICTV MSL41.v1** lineages (`taxMyPhage + geNomad + VITAP`) in `taxonomy_info`.

---

## 2026-12-21 — v2.2 Direct-Evidence Host Rebuild & BFVD v3 3D Structures

- **Host Atlas & Provenance Archive:** Rebuilt host annotations across all `1,350,637` core genomes (`910,323` assigned across `80` phyla, `2,421` genera, `6,811` NCBI species; `440,314` explicitly labeled `Unresolved`). Published the downloadable `30 MB` provenance archive at `https://phagescope.deepomics.org/public-downloads/host-provenance/phagescope-host-provenance-2026-12-18.tar.gz` (see [`scripts/filter_host_provenance.py`](scripts/filter_host_provenance.py)).
- **9-Source 3D Protein Structure Layer:** Integrated `1,414,681` ColabFold models from **BFVD v3** (total `31.2M` 3D structure models covering `6.67M` core proteins across PDB, ESMFold, BFVD v3, Phold, MetaVR, GMPS, PhaRBP, Viro3D, and VAD), accessible via `/api/protein/structure/best/download/` and paginated `/api/protein/structure/bulk/download/` (`X-Structure-Bulk-Next-After` cursor).
- **Permanent Zenodo Archive:** Core v2.2 metadata, host provenance, and functional element snapshots archived at [doi:10.5281/zenodo.25555734](https://doi.org/10.5281/zenodo.25555734).
