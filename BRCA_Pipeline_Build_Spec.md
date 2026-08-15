# BRCA Metastasis Prediction Pipeline — Build Specification

This is a build spec, not a tutorial. It defines every file the pipeline needs, the exact
data contract each one must honor, and the hardware constraints from the implementation
guide. Hand this whole document to Claude Code as the source of truth. A matching repo
skeleton (empty stub files with docstrings) ships alongside this document — start from
that skeleton rather than a blank folder.

Companion document: `BRCA_Research_Implementation_Guide.docx` (the narrative guide with
week-by-week teaching framing). This spec is the engineering counterpart — read the guide
for *why*, read this for *exactly what to build*.

---

## 0. How to Use This With Claude Code

Paste this as your opening prompt in a fresh Claude Code session, pointed at the unzipped
scaffold:

> I'm building a bioinformatics ML pipeline described in `BRCA_Pipeline_Build_Spec.md` in
> this repo. Start with Phase 1, file by file, in the order listed in Section 5. For each
> file: implement it per its spec in Section 4, run it against real data, fix any schema
> mismatches you find against the Data Contracts in Section 3, and confirm the Acceptance
> Check passes before moving to the next file. Every script must respect the hardware
> rules in Section 7 — flag me immediately if a step you're implementing can't stay inside
> the 4GB RAM / CPU-only budget so we can redesign it rather than silently exceeding it.
> Don't move to Phase 2 until every Phase 1 acceptance check passes on real downloaded data.

Work one phase at a time in separate sessions/compactions if context gets long — Section 10
gives a suggested session breakdown.

---

## 1. Repository Structure

```
brca_metastasis_project/
├── environment.yml              # conda env: brca_cnv (Python)
├── environment_r.yml            # conda env: brca_r (R / TCGAbiolinks)
├── requirements.txt             # pip freeze equivalent, pinned
├── README.md
├── config/
│   └── config.yaml              # paths, hardware tier, feature cap, CV folds, seeds
├── data/
│   ├── raw/{cnv,rnaseq,proteomics,clinical}/
│   ├── processed/                # brca_integrated_v1.parquet lands here
│   └── results/{figures,tables,models}/
├── run_full_pipeline.sh          # MASTER ORCHESTRATOR — runs Phases 1-3 end-to-end, one command
├── src/
│   ├── utils/
│   │   ├── io_utils.py           # parquet I/O, dtype downcasting helpers
│   │   ├── hardware_guard.py     # prints estimated RAM/time before a step runs
│   │   ├── pipeline_nav.py       # "what to run next" logging, called by every script
│   │   └── gdc_client.py         # tested Python acquisition route (GDC + cBioPortal)
│   ├── download_tcga_data.R
│   ├── preprocess_cnv.py
│   ├── preprocess_rnaseq.py
│   ├── preprocess_clinical.py
│   ├── convert_proteomics.py
│   ├── preprocess_proteomics.py
│   ├── integrate_data.py
│   ├── build_qc_report.py
│   ├── stage_release_package.py
│   ├── phase2_cnv_analysis.py
│   ├── phase2_subtype_stratified_analysis.py
│   ├── phase2_cnv_gene_correlation.py
│   ├── phase2_feature_selection.py
│   ├── run_phase2_complete.py
│   ├── phase3_train_classifiers.py
│   ├── phase3_survival_analysis.py
│   ├── phase3_shap_interpretability.py
│   ├── phase3_gpu_sensitivity.py     # OPTIONAL, instructor-only
│   ├── run_phase3_complete.py
│   └── make_manuscript_figures.py
├── cli/
│   ├── Snakefile
│   └── predict_cli.py
├── app/
│   ├── app.py
│   ├── predict.py
│   ├── templates/index.html
│   └── static/style.css
├── docker/                      # OPTIONAL
│   ├── Dockerfile
│   └── docker-compose.yml
├── tests/
│   └── test_data_contracts.py
├── notebooks/                    # exploratory only, not pipeline-critical
├── scripts/
│   ├── run_preprocessing_pipeline.sh
│   ├── fetch_staged_package.sh   # student-side, Path A
│   └── _pipeline_nav.sh          # bash helper, wraps pipeline_nav.py for .sh scripts
└── models/                       # joblib artifacts land here at runtime
```

---

## 2. Environment & Dependencies

**`requirements.txt`** (Python — CPU-only, no PyTorch/TensorFlow in the required path):

```
pandas>=2.0
numpy>=1.24
scipy>=1.10
scikit-learn>=1.3
matplotlib>=3.7
seaborn>=0.12
plotly>=5.15
pyarrow>=12.0
xgboost>=2.0,<3.1  # SHAP 0.49 TreeExplainer is incompatible with XGBoost 3.1+ vector base_score serialization
lightgbm>=4.0
shap>=0.44
lifelines>=0.27
snakemake>=7.32
flask>=3.0
gdown>=4.7
joblib>=1.3
tqdm>=4.66
pytest>=7.4
requests>=2.31
PyYAML>=6.0
```

**`environment.yml`**:
```yaml
name: brca_cnv
channels: [conda-forge, bioconda]
dependencies:
  - python=3.10
  - bedtools
  - samtools
  - pip
  - pip:
      - -r requirements.txt
```

**`environment_r.yml`** (instructor / Path B only):
```yaml
name: brca_r
channels: [conda-forge]
dependencies:
  - r-base=4.4.0
  - r-xml2
  - r-curl
  - r-openssl
  - r-jsonlite
  - r-httr
  - libxml2
```
R packages installed post-env-creation via `BiocManager::install(c('TCGAbiolinks',
'SummarizedExperiment', 'DESeq2', 'biomaRt', 'maftools'))` — not conda-installable
reliably, keep as a documented manual step in README.md.

**Optional, instructor-only GPU sensitivity run:**
```
torch  # installed separately: pip install torch --index-url https://download.pytorch.org/whl/cu121
```
Must NOT appear in the main `requirements.txt` — it belongs only in
`src/phase3_gpu_sensitivity.py`'s own header comment with its install line, so no student
environment attempts to install it.

---

## 3. Data Contracts

Every script reads and writes to these exact schemas. Getting this section right up front
is what keeps 20+ scripts interoperable — Claude Code should treat this as non-negotiable
unless a real-data mismatch forces a documented change (and if so, this section must be
updated to match, everywhere).

**Join key:** `patient_id` — TCGA participant barcode truncated to `TCGA-XX-XXXX` (first
3 barcode segments). Every processed table is indexed by this column, one row per patient.

**`data/processed/brca_integrated_v1.parquet`** — the canonical integrated table:

| Column pattern | Type | Notes |
|---|---|---|
| `patient_id` | str | join key, index |
| `cnv_<region_or_gene>` | float32 | copy-number log2 ratio or discretized -2..2 |
| `expr_<gene_symbol>` | float32 | log2(CPM+1), post-normalization |
| `prot_<antibody_id>` | float32 | normalized RPPA value |
| `ER_status`, `PR_status`, `HER2_status` | category (`Positive`/`Negative`/`Unknown`) | |
| `PAM50` | category | `LumA`/`LumB`/`Her2`/`Basal`/`Normal` |
| `TNBC_flag` | int8 (0/1) | derived: ER−/PR−/HER2− |
| `metastasis_event` | int8 (0/1) | PanCanAtlas DFS event; recurrence/progression proxy, not strictly distant metastasis |
| `time_to_event` | float32 | days; used by survival models |
| `age_at_diagnosis`, other clinical covariates | float32 / category | as available |

Missing data: use `NaN`/`pd.NA`, never sentinel values like `-999`. Every script that
consumes this table must assert required columns exist before proceeding (see Section 6).

**`data/processed/selected_features.json`** (output of Phase 2, input to Phase 3):
```json
{
  "features": ["cnv_...", "expr_...", "prot_..."],
  "n_features": 342,
  "selection_method": "combined mRMR+LASSO+RF rank",
  "cap": 500
}
```
`n_features` must be ≤ `cap`. This is a hard checkpoint — Phase 3 scripts must refuse to
run (raise, not warn) if this file is missing or `n_features` exceeds the configured cap.

**`models/` artifacts** (output of Phase 3, input to Phase 4):
- `models/best_classifier.joblib` — sklearn-compatible `.predict_proba()`
- `models/feature_list.json` — must match `selected_features.json`'s feature order
- `models/cox_model.joblib` — fitted `lifelines.CoxPHFitter`
- `models/shap_explainer.joblib` — fitted `shap.TreeExplainer`
- `models/metrics.json` — AUC-ROC, accuracy, sensitivity, specificity, concordance index, per hardware tier used

**`config/config.yaml`** — single source of truth for paths, `HARDWARE_TIER` (`"tier1_4gb"`
or `"tier2_16gb"`), `FEATURE_CAP`, `CV_FOLDS` (5), `RANDOM_SEED`. Every script reads this
rather than hardcoding values — this is what lets the tiered hyperparameter grids in
Section 7 switch with one config change.

---

## 4. Phase-by-Phase File Manifest

**Standing rule for every script below, in addition to its individual spec:** the last
thing the script does before exiting — success or failure — is announce what to run next,
per the Navigation Logging Convention in Section 8. Python scripts call
`pipeline_nav.announce_next(__file__)`; `.sh` scripts source `_pipeline_nav.sh` and call
`announce_next "path/to/self.sh"`; `download_tcga_data.R` prints the equivalent message
directly (no shared module needed for a single instructor-only script). A student should
never finish running a script and have to go back to this spec or the guide to figure out
what comes next — the terminal should tell them.

### PHASE 1 — Data Acquisition & Integration

**`src/utils/gdc_client.py`** *(tested builder / Path B route)*
- Inputs: none (GDC and cBioPortal APIs; GitHub LFS datahub mirror for RPPA)
- Outputs: primary-tumor CNV and RNA-Seq files plus manifests, clinical parquet sources,
  and RPPA under `data/raw/`
- Must restrict both GDC assays to `Primary Tumor`; matched normal aliquots must never be
  averaged into tumor profiles
- Downloads are cached, resumable, checksum-verified, and bounded by configurable workers

**`src/download_tcga_data.R`** *(instructor reference only)*
- Inputs: none (hits GDC + TCGAbiolinks directly)
- Outputs: reference CNV, RNA-Seq, clinical, and subtype objects under `data/raw/r_reference/`
- Must implement: `GDCquery`/`GDCdownload` for CNV (Masked Copy Number Segment, DNAcopy
  workflow) and RNA-Seq (STAR Counts); `GDCquery_clinic('TCGA-BRCA','clinical')`;
  `TCGAquery_subtype(tumor='BRCA')` for ER/PR/HER2/PAM50
- Acceptance check: primary-tumor manifests land near verified counts (CNV 1,106 files /
  1,096 cases; RNA-Seq 1,111 files / 1,095 cases; clinical ~1,100)

**`src/preprocess_cnv.py`**
- Input: raw CNV segment file
- Output: `data/processed/cnv_features.parquet` (`patient_id` + `cnv_*` columns, float32)
- Must implement: segment-to-gene/region mapping (bedtools intersect or a gene-coordinate
  lookup), aggregation of overlapping segments per patient, discretization thresholds
  documented in a docstring
- Hardware constraint: read segment file in chunks if >200MB; never hold the full
  un-aggregated segment table and the aggregated output in memory simultaneously — `del` + `gc.collect()` between

**`src/preprocess_rnaseq.py`**
- Input: raw STAR counts matrix
- Output: `data/processed/rnaseq_features.parquet` (`patient_id` + `expr_*`, log2(CPM+1), float32)
- Must implement: CPM normalization, log2 transform, low-count gene filtering (drop genes
  with near-zero variance before writing — this is the first of several size-reduction passes)
- Hardware constraint: load with `dtype='float32'` from the start, not float64-then-downcast

**`src/preprocess_clinical.py`**
- Input: raw clinical CSV + subtype CSV
- Output: `data/processed/clinical_features.parquet` — all clinical/subtype columns from
  Section 3, plus derivation of `metastasis_event` and `time_to_event` from the raw
  follow-up fields (document exact source columns used, TCGA clinical field names vary by
  export — this needs verification against the real file, not assumption)
- Must implement: `TNBC_flag` derivation (ER=Negative & PR=Negative & HER2=Negative)

**`src/convert_proteomics.py`** → **`src/preprocess_proteomics.py`**
- Input: `data_rppa.txt` (cBioPortal export)
- Output: `data/processed/proteomics_features.parquet` (`patient_id` + `prot_*`, float32)
- Must implement: antibody-to-column mapping, patient ID reconciliation (RPPA files often
  use a slightly different barcode format — needs explicit remapping to `patient_id`)

**`src/integrate_data.py`**
- Inputs: the four processed parquet files above
- Output: `data/processed/brca_integrated_v1.parquet` (full Section 3 schema)
- Must implement: inner-join on `patient_id` by default, with a logged report of which
  patients were dropped and why (missing in which data type) — this report matters for
  the manuscript's cohort-selection paragraph

**`src/build_qc_report.py`**
- Input: `brca_integrated_v1.parquet`
- Output: `data/results/tables/qc_report.md` + missingness/subtype-balance plots in `data/results/figures/`
- Must implement: missingness-by-column summary, subtype balance table (ER/PR/HER2/TNBC/PAM50), basic outlier flags

**`src/stage_release_package.py`** *(instructor only — produces the Path A artifact)*
- Input: `brca_integrated_v1.parquet`
- Output: the exact file to publish to the configured Google Drive distribution link, plus
  `RELEASE_README.md` and a SHA-256 checksum file
- Must implement: checksum generation, a short auto-written README describing column
  provenance and cohort size

**`scripts/fetch_staged_package.sh`** *(student-side, Path A default)*
- Downloads the released parquet via `gdown` or `wget`, verifies the checksum, places it
  at `data/processed/brca_integrated_v1.parquet`
- Must exit non-zero with a clear message if the checksum doesn't match

**`scripts/run_preprocessing_pipeline.sh`**
- Orchestrates preprocess_* → integrate_data.py → build_qc_report.py in order, printing
  step timings

---

### PHASE 2 — CNV Discovery, Subtype Stratification & Feature Selection

**`src/phase2_cnv_analysis.py`**
- Input: `brca_integrated_v1.parquet`
- Output: `data/results/tables/cnv_differential_results.parquet` (region, statistic, p-value, FDR-adjusted q-value), plus frequency plots
- Must implement: metastasis-positive vs. -negative differential CNV frequency test (e.g.
  Fisher's exact or Mann-Whitney per region), multiple-testing correction (Benjamini-Hochberg)

**`src/phase2_subtype_stratified_analysis.py`**
- Same as above, repeated within each of ER+/ER−/HER2+/TNBC subsets
- Output: `data/results/tables/cnv_differential_by_subtype.parquet` with a `subtype` column
- Must implement: minimum subgroup size guard (skip/flag a subtype-region combination if n
  is too small for a stable test — document the threshold used)

**`src/phase2_cnv_gene_correlation.py`**
- Correlates flagged CNV regions from `phase2_cnv_analysis.py` against `expr_*` columns
  for the same genomic region
- Output: `data/results/tables/cnv_expression_correlation.parquet`

**`src/phase2_feature_selection.py`**
- Input: all Phase 2 outputs + full integrated table
- Output: `data/processed/selected_features.json` (per the Section 3 contract)
- Must implement: mRMR, LASSO (`sklearn.linear_model.Lasso` with CV-selected alpha), and
  Random Forest importance; combine via rank-averaging; **hard-enforce the `FEATURE_CAP`
  from `config.yaml` (default 500) — this must not be skippable**

**`src/run_phase2_complete.py`** — orchestrates the four scripts above in order

---

### PHASE 3 — Modeling: Classification, Survival, Interpretability

**`src/phase3_train_classifiers.py`**
- Input: `brca_integrated_v1.parquet` filtered to `selected_features.json`
- Output: `models/best_classifier.joblib`, `models/metrics.json`
- Must implement: Random Forest, XGBoost (`tree_method='hist'`), LightGBM, and
  `MLPClassifier` — each trained under 5-fold stratified CV, hyperparameter grid selected
  from `config.yaml`'s `HARDWARE_TIER` per Section 7's tiered table; select best by AUC-ROC
- Hardware constraint: `n_jobs` must come from config (default 2 for tier1), never
  hardcoded to `-1`

**`src/phase3_survival_analysis.py`**
- Input: same filtered table, using `time_to_event`/`metastasis_event`
- Output: `models/cox_model.joblib`, Kaplan-Meier figures stratified by CNV-burden
  tertile and by subtype
- Must implement: `lifelines.KaplanMeierFitter` + `CoxPHFitter`, concordance index reported to `models/metrics.json`

**`src/phase3_shap_interpretability.py`**
- Input: `models/best_classifier.joblib`
- Output: `models/shap_explainer.joblib`, SHAP summary + dependence plots
- Must implement: `shap.TreeExplainer` only — **must raise an explicit error if the best
  model is the MLP** (TreeExplainer doesn't apply); in that case fall back to a
  `shap.Explainer` limited to the top ~50 features only, never full KernelExplainer on the
  whole feature set (see Section 7)

**`src/phase3_gpu_sensitivity.py`** *(OPTIONAL, instructor-only)*
- A deeper PyTorch feed-forward or multi-branch fusion network, trained on the builder's
  GPU, reported only as a supplementary metrics comparison against `models/metrics.json`
- Must NOT be imported or called by any required script or by `run_phase3_complete.py`'s
  default path — gate it behind an explicit `--gpu-sensitivity` flag

**`src/run_phase3_complete.py`** — orchestrates train → survival → SHAP, skips the GPU script unless flagged

---

### PHASE 4 — Tool Development & Deployment

**`cli/Snakefile`** + **`cli/predict_cli.py`**
- Snakemake rules mirroring Phases 1–3 for reproducible re-runs; `predict_cli.py` loads
  `models/best_classifier.joblib` and scores a new patient CSV from the command line

**`app/app.py`, `app/predict.py`, `app/templates/index.html`, `app/static/style.css`**
- Flask app: upload a patient's feature CSV → returns risk score, SHAP explanation plot,
  and estimated risk trajectory (from the Cox model)
- Must implement: runs via `flask run` with no external services required — no Redis, no
  Postgres, no background workers. This is the required path for every student.

**`docker/Dockerfile`, `docker/docker-compose.yml`** *(OPTIONAL)*
- Clearly commented at the top: "Optional convenience path. The conda/venv + `flask run`
  path above is the required install method — this Dockerfile is not tested against the
  4GB RAM tier and should not be assumed to work there."

---

### PHASE 5 — Manuscript Support

**`src/make_manuscript_figures.py`**
- Regenerates the 6–8 headline figures (CNV frequency, subtype comparison, ROC curves,
  SHAP summary, KM curves) at publication resolution/format from saved artifacts — no
  retraining, purely reads from `data/results/` and `models/`

---

## 5. Execution Order / Dependency Graph

```
Phase 1:  gdc_client.py --fetch (tested builder route)
             │
             ▼  (or fetch_staged_package.sh, student default)
          preprocess_cnv.py ──┐
          preprocess_rnaseq.py ─┤
          preprocess_clinical.py ─┼──▶ integrate_data.py ──▶ build_qc_report.py
          convert/preprocess_proteomics.py ─┘
                                                  │
Phase 2:                                          ▼
          phase2_cnv_analysis.py ──▶ phase2_subtype_stratified_analysis.py
                    │
                    ▼
          phase2_cnv_gene_correlation.py
                    │
                    ▼
          phase2_feature_selection.py ──▶ selected_features.json  [HARD CHECKPOINT]
                                                  │
Phase 3:                                          ▼
          phase3_train_classifiers.py ──▶ phase3_shap_interpretability.py
          phase3_survival_analysis.py  (parallel, independent)
          (phase3_gpu_sensitivity.py — optional, off the required path)
                                                  │
Phase 4:                                          ▼
          cli/predict_cli.py  +  app/app.py   (both consume models/*.joblib)
                                                  │
Phase 5:                                          ▼
                                     make_manuscript_figures.py
```

---

## 6. Validation Checklist Per Phase

Claude Code should implement these as actual `assert`s / `pytest` cases in
`tests/test_data_contracts.py`, not just manual checks:

- [ ] **Phase 1:** `brca_integrated_v1.parquet` has all Section 3 columns; `patient_id` has no duplicates; `metastasis_event` is 0/1 only, no NaN
- [ ] **Phase 2:** `selected_features.json`'s `n_features` ≤ `FEATURE_CAP`; every listed feature actually exists as a column in the integrated table
- [ ] **Phase 3:** `models/metrics.json` reports AUC-ROC on held-out folds, not training folds; concordance index is present; `models/feature_list.json` order matches what the saved classifier was trained on (a silent order mismatch here is a classic, hard-to-catch bug)
- [ ] **Phase 4:** the Flask app starts and serves a prediction using only packages in `requirements.txt` — no import of anything from `phase3_gpu_sensitivity.py`
- [ ] **Navigation:** every script in `pipeline_nav.PIPELINE_STEPS` prints a `NEXT` line pointing to a real, existing file path when run — spot-check this after each phase, not just at the end
- [ ] **Master orchestrator:** `./run_full_pipeline.sh` completes Phases 1–3 with a single command on a fresh clone (after `fetch_staged_package.sh` succeeds) and its final summary lists every artifact path correctly

---

## 7. Hardware Tier Enforcement — Where Each Rule Lives in Code

| Rule (from the implementation guide, Section 2.2) | Enforced in |
|---|---|
| Parquet not CSV for feature tables | every `preprocess_*.py`, `integrate_data.py` |
| float32 not float64 | all `expr_*`/`cnv_*`/`prot_*` columns at write time |
| Feature cap before Phase 3 | `phase2_feature_selection.py` (hard assert) |
| Tree models default; MLP small | `phase3_train_classifiers.py` hyperparameter grids, keyed off `config.yaml: HARDWARE_TIER` |
| TreeExplainer not KernelExplainer | `phase3_shap_interpretability.py` |
| No Docker requirement | `app/` runs standalone via `flask run`; `docker/` clearly optional |
| Staged data by default | `scripts/fetch_staged_package.sh` is the documented Week 1 default in README.md |
| Scripts report estimated RAM/time before running | `src/utils/hardware_guard.py`, imported and called at the top of every `phase*_complete.py` orchestrator |
| Tiered hyperparameter grids | `config/config.yaml: HARDWARE_TIER`, read by `phase3_train_classifiers.py` |
| GPU work isolated | `phase3_gpu_sensitivity.py` only, never imported elsewhere |

---

## 8. Student Navigation & the Master Orchestrator

Two related but distinct needs, both required:

1. **Per-script navigation.** A student who just ran one script, by hand, needs to know
   the next command without re-reading the guide.
2. **A single-command master run.** Once a student understands each stage individually,
   they should be able to run the whole thing — Phase 1 through Phase 3 — with one command,
   and see it as one coherent pipeline rather than a pile of separate scripts.

These are implemented as two pieces of connective tissue, both already fully implemented
(not stubs) in the scaffold, since neither depends on real data to be correct.

### 8.1 `src/utils/pipeline_nav.py` — the navigation module

A single ordered list, `PIPELINE_STEPS`, is the canonical source of truth for "what comes
after what" — it mirrors Section 5's dependency graph exactly, and should be updated there
if the execution order ever changes. Each entry tags which data path it belongs to (`"A"`
= staged/default, `"B"` = full self-download/optional, `"both"` = every student runs this).

`announce_next(current_file)` looks up the calling script, prints a `DONE` line for the
step just finished, and a `NEXT` line with the exact command to run — branching into two
suggestions if the next step differs by data path (e.g., right after fetching data, Path A
students go straight to QC while Path B students still have four preprocessing scripts to
run). On the final step it prints a completion message instead of a next command.

Example console output a student would actually see, after running `phase2_feature_selection.py`:

```
============================================================
DONE  Step 12: Select final modeling features  (Phase 2)
NEXT  python src/phase3_train_classifiers.py  — Train classifiers (RF/XGBoost/LightGBM/MLP)
============================================================
```

Because `.sh` and `.R` scripts can't import a Python module as cleanly, `.sh` scripts
source `scripts/_pipeline_nav.sh`, a thin wrapper that shells out to the same
`pipeline_nav.py` (so there is still only one list to maintain, not three). The single
instructor-only R script prints an equivalent message inline rather than depending on the
Python environment being active.

### 8.2 `run_full_pipeline.sh` — the master orchestrator

Lives at the repo root, not inside `scripts/`, so it's the obvious "run everything" entry
point. It does not reimplement any logic — it calls the exact same phase-level
orchestrators a student already ran by hand (`fetch_staged_package.sh` or
`gdc_client.py --fetch` → `run_preprocessing_pipeline.sh` → `run_phase2_complete.py` →
`run_phase3_complete.py`), each wrapped in a labeled banner with per-phase timing, so
running it end-to-end is visibly "the same steps, chained."

Required behavior:
- `./run_full_pipeline.sh` — Path A (staged data), Tier 1 hardware, no GPU step. This is
  what every student should be able to run after finishing the manual walkthrough.
- `--path-b` — substitutes the raw-download step for the staged fetch
- `--skip-fetch` — skips data acquisition entirely (useful for re-running Phase 2/3 after
  data is already in place)
- `--gpu-sensitivity` — instructor-only, passes the flag through to
  `run_phase3_complete.py`
- On completion, prints where every key artifact landed (`brca_integrated_v1.parquet`,
  `selected_features.json`, the `models/` files) and the exact next command to launch the
  Flask app or regenerate manuscript figures — the master script gets its own `NEXT`
  message too, consistent with every other script in the pipeline.
- Uses `set -euo pipefail` and stops immediately with a clear phase label if any stage
  fails, rather than silently continuing into a phase whose input never got produced.

This script will fail loudly against the current scaffold, since the phase scripts it
calls are still `NotImplementedError` stubs — that's expected. It becomes runnable
incrementally, as each phase's scripts get filled in, and should be re-tested at the end of
every Claude Code session in Section 10's plan, not saved for a final integration pass.

---

## 9. What's Already Scaffolded

The accompanying `brca_metastasis_project_scaffold.zip` contains the full directory tree
from Section 1 with every file created as a stub: correct filename, a docstring copied
from this spec's purpose/inputs/outputs, and `raise NotImplementedError` where a function
body goes. `config/config.yaml`, `requirements.txt`, both `environment.yml` files,
`src/utils/pipeline_nav.py`, `scripts/_pipeline_nav.sh`, and `run_full_pipeline.sh` are all
filled in completely and are real, working code — none of them depend on real TCGA data to
be correct, only on the stub scripts they call eventually being implemented. Point Claude
Code at this unzipped folder rather than starting from nothing.

---

## 10. Suggested Claude Code Session Plan

Doing all five phases in one continuous session risks losing earlier context by the time
Phase 3 needs to remember Phase 1's exact column names. Suggested breakpoints:

1. **Session 1:** Phase 1 only, ending when `build_qc_report.py` runs clean on real
   downloaded data, Section 6's Phase 1 checklist passes, and every Phase 1 script prints
   a correct `NEXT` line.
2. **Session 2:** Phase 2 only, starting from the confirmed `brca_integrated_v1.parquet`.
   End when `selected_features.json` exists, passes its checklist, and navigation messages
   chain correctly from `build_qc_report.py` through to `phase3_train_classifiers.py`.
3. **Session 3:** Phase 3 only (classifiers + survival + SHAP; skip the GPU script unless
   you're doing that run yourself). End when `models/metrics.json` is populated.
4. **Session 4:** Phase 4 (CLI + Flask app), using the real saved model artifacts. Try
   `./run_full_pipeline.sh` for the first time at the end of this session — it should now
   run Phases 1–3 in one command against the real pipeline you've built.
5. **Session 5:** Phase 5 figures, once you have real results to plot. Do a final pass
   re-running `run_full_pipeline.sh` on a clean checkout to confirm it's genuinely
   reproducible end-to-end, not just working because of leftover state from earlier sessions.

At the start of each session, paste the relevant Section 4 subsection plus Section 3 in
full — the data contract is the thing most worth re-grounding on every time.
