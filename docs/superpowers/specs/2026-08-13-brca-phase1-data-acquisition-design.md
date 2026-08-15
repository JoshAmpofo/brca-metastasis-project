# BRCA Pipeline — Phase 1 Data Acquisition & Integration: Design

**Date:** 2026-08-13
**Status:** Implemented and validated on full real data (2026-08-15)
**Scope:** Phase 1 only, plus environment setup. Phases 2–5 explicitly out of scope.
**Parent spec:** `BRCA_Pipeline_Build_Spec.md` (source of truth for the overall pipeline)
**Companion:** `BRCA_Research_Implementation_Guide.docx`

---

## 1. Purpose

Implement Phase 1 of the BRCA metastasis prediction pipeline: acquire real TCGA-BRCA
multi-omics data, preprocess it, integrate it into `brca_integrated_v1.parquet` per the
Section 3 data contract, and QC it — stopping at the parent spec's own Session 1 boundary
(Section 10) so that downstream phases are written against *verified* column names rather
than assumed ones.

This document records four decisions made during brainstorming and, more importantly, the
**live-endpoint verification** behind them. Several of the parent spec's assumptions do not
survive contact with the real data sources; those deviations are enumerated in Section 4
and are the main reason this document exists.

---

## 2. Starting State (verified 2026-08-13)

### 2.1 Scaffold

31 files present. Fully implemented and working: `src/utils/pipeline_nav.py` (97 lines),
`scripts/_pipeline_nav.sh`, `run_full_pipeline.sh`, `config/config.yaml`. Everything else is
a stub — 23 Python files raising `NotImplementedError`, 2 shell scripts that `echo TODO; exit 1`,
`cli/Snakefile` a 2-line comment.

### 2.2 Data

`data/` contains **zero files**. All 10 subdirectories exist but are empty. There is no
staged artifact anywhere on this machine.

### 2.3 Environment

| Component | Status |
|---|---|
| Python (base conda) | 3.13.11, pandas 3.0.1, numpy 2.4.2 |
| Present in base | pandas, numpy, scipy, flask, joblib, matplotlib, seaborn, tqdm, requests |
| **Missing in base** | scikit-learn, pyarrow, xgboost, lightgbm, shap, lifelines, snakemake, pytest, gdown, plotly |
| `brca_cnv` conda env | does not exist (22 unrelated envs present) |
| R | 4.4.3 present |
| **Missing R packages** | TCGAbiolinks, SummarizedExperiment, DESeq2, biomaRt, maftools, **BiocManager** |
| Hardware | 12 cores, 15 GB total RAM (~5 GB available), 127 GB disk free |

Note that base's pandas 3.0 / numpy 2.4 are *newer* than the parent spec's floors, which is
itself a risk (copy-on-write and string-dtype changes in pandas 3.0; shap/lifelines wheels
commonly pin below numpy 2.4).

### 2.4 Network endpoint probes

| Endpoint | Result |
|---|---|
| GDC API `/status` | 200 |
| GDC BRCA Masked Copy Number Segment query | 200, **2229 unfiltered files; 1106 Primary Tumor files** |
| cBioPortal REST `/api/studies/brca_tcga_pan_can_atlas_2018` | 200 |
| cBioPortal S3 datahub (`.tar.gz` and direct `data_rppa.txt`) | **403 — blocked** |
| GitHub LFS datahub mirror `data_rppa.txt` | 200, 2,104,426 bytes |
| GitHub LFS datahub mirror `data_clinical_patient.txt` | 200, 341,851 bytes |
| PyPI | 200 |

---

## 3. Decisions

| # | Decision | Choice |
|---|---|---|
| D1 | Data acquisition route | **Python GDC/cBioPortal REST**, verified working. Keep `download_tcga_data.R` as the spec-mandated Path B artifact, but treat Python as the tested route. |
| D2 | Environment | **Create `brca_cnv` @ Python 3.10** per `environment.yml` + pinned `requirements.txt`. Avoids pandas-3.0/numpy-2.4 breakage; matches README quickstart. |
| D3 | Build scope | **Phase 1 + env, then gate.** Matches the parent spec's Session 1 boundary. |
| D4 | RNA-Seq download volume | **Full cohort, resumable + cached, with a configurable `max_samples` cap defaulting to unlimited.** |
| D5 | Label definition | **DFS primary, documented as a proxy** (see Section 4.1). |
| D6 | Path A / staged package | **Path B is the real builder path; Path A verifies and fails loudly** (see Section 4.2). |

---

## 4. Deviations From The Parent Spec

These are the substantive departures. Each is forced by verified evidence, not preference.

### 4.1 `metastasis_event` cannot come from M-stage

The parent spec (Section 4, `preprocess_clinical.py`) says to derive `metastasis_event` and
`time_to_event` "from the raw follow-up fields" and flags that this "needs verification
against the real file, not assumption." Verification result:

| Candidate source | Positives | Verdict |
|---|---|---|
| `diagnoses.ajcc_pathologic_m` = M1 | 22 / 1098 (2.0%) | Too rare; M1 means metastatic *at diagnosis*, not progression |
| `diagnoses.progression_or_recurrence` | 1 non-missing | Unusable |
| `diagnoses.metastasis_at_diagnosis` = "metastasis, nos" | 29 (688 missing) | Too sparse |
| `follow_ups.progression_or_recurrence` = yes | 96 | Real signal, but no cleanly paired event time |
| **`DFS_STATUS` + `DFS_MONTHS`** (cBioPortal PanCanAtlas) | **84 / 942 (8.9%)**, median 25.0 mo, range 0.0–281.3 | **Selected** |

Full M-stage distribution: m0=912, mx=164, m1=22, "cm0 (i+)"=6, missing=1.

**Decision:** `metastasis_event` = `DFS_STATUS` mapped (`0:DiseaseFree`→0,
`1:Recurred/Progressed`→1); `time_to_event` = `DFS_MONTHS` × 30.44 (days).

**Mandatory honesty requirement.** DFS is *disease-free survival* — recurrence-or-progression,
which includes local recurrence — not strictly distant metastasis. This proxy must be stated
explicitly in: (a) `preprocess_clinical.py`'s module docstring, (b) the generated
`qc_report.md`, (c) `RELEASE_README.md` from `stage_release_package.py`. It belongs in the
manuscript's limitations section. It must not be silently presented as distant metastasis.

### 4.2 Path A has no artifact to fetch (chicken-and-egg)

The parent spec makes `scripts/fetch_staged_package.sh` the default entry point for every
student, but the artifact it downloads does not exist and the guide's URL is a literal
placeholder (`github.com/<your-org>/brca_metastasis_project/releases/...`). It cannot be
implemented as written.

**Decision:** This machine is the builder. Path B produces the artifact via
`stage_release_package.py`; Path A becomes real once that artifact is published to a GitHub
Release. Until then `fetch_staged_package.sh` reads its URL and expected SHA-256 from
`config.yaml` and, when unset, exits non-zero with a clear message naming the missing config
key and pointing at the Path B alternative — never a bare `TODO`. Checksum-mismatch behavior
(exit non-zero, clear message) is implemented as specced.

### 4.3 ER/PR/HER2 are absent from PanCanAtlas

Section 3 requires `ER_status`, `PR_status`, `HER2_status`; they are the basis of `TNBC_flag`
and of all of Phase 2's subtype stratification. The PanCanAtlas study exposes 60 clinical
attributes and **none** are hormone-receptor status.

They exist only in the legacy `brca_tcga` study (138 attributes): `ER_STATUS_BY_IHC`,
`PR_STATUS_BY_IHC`, `IHC_HER2`.

**Consequence:** clinical assembly joins **three** sources — GDC (age, stage), PanCanAtlas
(DFS, SUBTYPE), and legacy `brca_tcga` (IHC receptor status). This is unavoidable, not an
optimization.

### 4.4 RPPA must use the GitHub LFS mirror

The guide directs users to cBioPortal → Download → `data_rppa.txt`. Direct S3 access returns
**403**. The GitHub LFS datahub mirror serves the same file (200, 2.1 MB) and is the route to
implement.

### 4.5 Bioconductor is absent; R path is documentation-only

TCGAbiolinks and even BiocManager are missing. Installing the Bioconductor stack is a
30–90+ minute compile with real failure risk, and would still not solve RPPA (S3 403).
`download_tcga_data.R` will be implemented as faithfully as possible but its header must
state that the Python fetcher is the tested route and that R requires a manual
`BiocManager::install(...)` step first.

### 4.6 Expected cohort is ~600–800, not "1,000+"

The spec mandates an inner join across all four assays. RPPA covers ~900 patients and DFS is
non-null for 942, so the four-way intersection will likely land at **600–800**. The guide's
"1,000+ patients" expectation (and the Section 4 acceptance check citing CNV ~1,080 /
RNA-seq ~1,100) applies to *per-assay* row counts, not the integrated cohort.

**Decision:** report the real number. Do not tune the join to hit 1,000.
`integrate_data.py` emits the full drop-by-reason report the spec already requires.

---

## 5. Resolved Data Contract

Section 3's schema is unchanged in *shape*. This table pins each column to its verified
real-world source.

| Section 3 column | Verified source | Transform |
|---|---|---|
| `patient_id` | all sources | TCGA barcode truncated to first 3 segments (`TCGA-XX-XXXX`) |
| `cnv_<gene>` | GDC Primary Tumor Masked Copy Number Segment (1106 files, DNAcopy) | segment→gene coordinate lookup, per-patient aggregation, float32 |
| `expr_<gene>` | GDC STAR Counts | CPM → log2(x+1) → near-zero-variance filter, float32 |
| `prot_<antibody>` | datahub `data_rppa.txt` (LFS mirror) | barcode reconciliation → `patient_id`, float32 |
| `ER_status` | legacy `brca_tcga` `ER_STATUS_BY_IHC` | → category Positive/Negative/Unknown |
| `PR_status` | legacy `brca_tcga` `PR_STATUS_BY_IHC` | → category Positive/Negative/Unknown |
| `HER2_status` | legacy `brca_tcga` `IHC_HER2` | → category Positive/Negative/Unknown |
| `PAM50` | PanCanAtlas `SUBTYPE` (n=981) | strip `BRCA_` prefix → LumA/LumB/Her2/Basal/Normal |
| `TNBC_flag` | derived | int8 1 iff ER, PR, HER2 all Negative |
| `metastasis_event` | PanCanAtlas `DFS_STATUS` | → int8 0/1 (84 events / 942) |
| `time_to_event` | PanCanAtlas `DFS_MONTHS` | × 30.44 → float32 days |
| `age_at_diagnosis` | GDC `diagnoses.age_at_diagnosis` | days, float32 |

Observed PAM50 distribution: LumA 499, LumB 197, Basal 171, Her2 78, Normal 36.

**Two GDC API gotchas to handle:** a case may carry **multiple `diagnoses` entries**, some
with all-null fields — pick deterministically (prefer the entry with non-null
`age_at_diagnosis` / staging) rather than blindly taking `[0]`. And `diagnoses.tumor_stage`
and `demographic.gender` are **rejected as unrecognized** by the current API; use
`ajcc_pathologic_stage` and `demographic.sex`.

Missing data is `NaN`/`pd.NA` throughout — never a sentinel such as `-999`.

The full mapping above will be written into `config.yaml` as an explicit field-mapping block
so provenance is inspectable data rather than logic buried in scripts.

---

## 6. Architecture

### 6.1 New module: `src/utils/gdc_client.py`

The parent spec's file manifest assumes R handles acquisition. Since D1 moves acquisition to
Python, one new module is added — the only file created outside the spec's manifest.

**Responsibility:** all network I/O, and nothing else.

- GDC: file query by filters, resumable download with on-disk cache keyed by `file_id` + md5
- cBioPortal: REST clinical-data fetch, and datahub flat-file fetch via the LFS mirror
- Honors `max_samples` (D4)

**Boundary that matters:** every `preprocess_*.py` remains a pure local-file → parquet
transform with zero network calls. That keeps preprocessing unit-testable offline and makes
retries cheap. Network failure is isolated to one module.

Verified endpoint detail: use
`/api/studies/{studyId}/clinical-data?clinicalDataType=PATIENT&attributeId=...&pageSize=...`
(confirmed 200 with real values). The `POST /api/clinical-data/fetch` endpoint returns
**HTTP 200 with a zero-byte body** and must not be used.

### 6.2 Files to implement this session

Utilities: `io_utils.py`, `hardware_guard.py`, `gdc_client.py` (new).

Phase 1: `preprocess_cnv.py`, `preprocess_rnaseq.py`, `preprocess_clinical.py`,
`convert_proteomics.py`, `preprocess_proteomics.py`, `integrate_data.py`,
`build_qc_report.py`, `stage_release_package.py`, `download_tcga_data.R` (documentation-grade).

Shell: `scripts/fetch_staged_package.sh`, `scripts/run_preprocessing_pipeline.sh`.

Tests: Phase 1 half of `tests/test_data_contracts.py`.

Untouched: all `phase2_*`, `phase3_*`, `run_phase*_complete.py`, `make_manuscript_figures.py`,
`cli/`, `app/`, `docker/`.

### 6.3 Data flow

```
gdc_client.py ──▶ data/raw/{cnv,rnaseq,proteomics,clinical}/
                        │
    ┌───────────────────┼───────────────────┬──────────────────┐
    ▼                   ▼                   ▼                  ▼
preprocess_cnv   preprocess_rnaseq   preprocess_clinical   convert_proteomics
                                                                  │
                                                                  ▼
                                                         preprocess_proteomics
    └───────────────────┴───────────────────┴──────────────────┘
                        ▼
                 integrate_data.py  ──▶ brca_integrated_v1.parquet
                        ▼
                 build_qc_report.py ──▶ qc_report.md + figures
                        ▼
              stage_release_package.py ──▶ release artifact + SHA-256 + RELEASE_README.md
```

---

## 7. Hardware Constraints (Section 7 compliance)

- Parquet, never CSV, for all feature tables
- float32 enforced at write time in `io_utils.write_parquet` for all `cnv_*`/`expr_*`/`prot_*`
- RNA-Seq loaded as float32 from the start, not float64-then-downcast
- CNV segments read in chunks if >200 MB; `del` + `gc.collect()` between the un-aggregated
  and aggregated stages so both never coexist in memory
- Near-zero-variance gene filter applied before writing (first size-reduction pass)
- `hardware_guard.py` prints estimated RAM/time before heavy steps
- `n_jobs` from config, never hardcoded `-1`

Given only ~5 GB RAM is actually available on this machine, the Tier 1 (4 GB) constraints are
a live engineering requirement here, not a hypothetical for some other student's laptop.

---

## 8. Navigation Convention (Section 8 compliance)

Every implemented script calls `pipeline_nav.announce_next(__file__)` as its final action,
success or failure. Shell scripts source `_pipeline_nav.sh` and call
`announce_next "path/to/self.sh"`. `download_tcga_data.R` prints the equivalent inline.
`PIPELINE_STEPS` is already correct and must not drift from the parent spec's Section 5.

---

## 9. Testing

Phase 1 cases in `tests/test_data_contracts.py` become real assertions:

- All Section 3 columns present in `brca_integrated_v1.parquet`
- `patient_id` has no duplicates
- `metastasis_event` is strictly 0/1 with no NaN
- `time_to_event` is non-negative float32 where the event is observed
- `cnv_*`/`expr_*`/`prot_*` columns are float32
- No sentinel values (`-999`) anywhere
- `app/app.py` does not import `phase3_gpu_sensitivity` — a static text check only. This is
  nominally a Phase 4 checklist item, but it is free to assert now and guards the isolation
  rule early. It reads `app/app.py` without modifying it, so Section 6.2's "`app/` untouched"
  still holds.

Phase 2/3 test cases remain `NotImplementedError` — out of scope.

Per D4, `max_samples` lets the suite run against a ~50-patient slice without the full
download; the pipeline default stays unlimited.

---

## 10. Definition of Done

1. `brca_cnv` env exists at Python 3.10; every `requirements.txt` package imports cleanly
2. Real data downloaded from GDC + cBioPortal (no synthetic data on the required path)
3. `data/processed/brca_integrated_v1.parquet` exists, honoring the Section 5 contract
4. Cohort size reported honestly, with the drop-by-reason report written
5. Phase 1 pytest cases pass
6. `qc_report.md` + figures generated, DFS-proxy caveat stated in the report
7. Every Phase 1 script prints a correct `NEXT` line pointing at a real path
8. DFS-proxy caveat present in docstring, QC report, and release README

Explicitly **not** done this session: Phases 2–5, a runnable end-to-end
`run_full_pipeline.sh` (it will still fail at the Phase 2 stubs, which the parent spec
says is expected).

---

## 11. Open Risks

| Risk | Mitigation |
|---|---|
| Integrated cohort < 600 | Report honestly; consider relaxing the four-way inner join to a documented three-way (dropping RPPA) as a follow-up decision, not silently |
| 84 positives is thin for 5-fold stratified CV | Surfaces in Phase 3, not now; stratification + class weighting to be revisited then |
| Segment→gene mapping needs a gene-coordinate reference (GRCh38) | Choose and pin an explicit source during implementation; document it in the docstring |
| pandas 3.0 elsewhere on the machine | Isolated by the 3.10 env (D2) |
| GDC STAR Counts download is slow on first run | Resumable + cached (D4); `max_samples` for smoke runs |
| RPPA barcode format differs from GDC | Explicit reconciliation step, already required by the parent spec |

---

## 12. Next Step On Resume

Phase 1 passed its full real-data gate: 1,106 Primary Tumor CNV files, 1,111 Primary
Tumor RNA-Seq files, a 750-patient four-assay labeled cohort (64 DFS events), 27,539
variables, passing contract tests, QC artifacts, and a checksum-verified staged release
package. Continue with Phase 2 CNV discovery and feature selection from
`data/processed/brca_integrated_v1.parquet`.
