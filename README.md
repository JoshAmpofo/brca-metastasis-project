# BRCA Multi-Omics Recurrence-Risk Research Pipeline

> **Research use only.** The modeled outcome is a disease-free-survival proxy covering
> recurrence or progression (including local recurrence), not a strict distant-metastasis
> endpoint. Held-out performance does not support clinical use.

## The problem

Breast tumors can be described using copy-number changes, RNA expression, protein abundance,
and clinical follow-up, but combining these measurements into a reproducible prediction
workflow is difficult. The data are high-dimensional, assays are incomplete across patients,
and recurrence or progression events are much rarer than non-events. These conditions make it
easy to build a model that appears successful during development but fails on unseen patients.

This project asks whether primary-tumor multi-omics measurements from TCGA-BRCA can predict a
documented disease-free-survival recurrence/progression proxy—and, equally importantly, how
much confidence that prediction deserves when evaluated honestly.

## The approach

This repository implements the reproducible CPU path described in the
[`Student Capstone Guide`](docs/STUDENT_CAPSTONE_GUIDE.md). It:

- acquires Primary Tumor data from TCGA and cBioPortal, or downloads a checksum-verified staged
  dataset for the student route;
- preprocesses and integrates CNV, RNA-expression, RPPA-protein, and clinical measurements;
- preserves a fixed held-out patient set while performing feature selection and model-family
  comparison with the training data;
- compares classification models, fits a penalized Cox survival model, and uses SHAP to examine
  model behavior; and
- exposes the saved models through command-line and Flask interfaces and regenerates documented
  figures and validation artifacts.

## Current validated result

- Integrated cohort: 750 patients, 27,539 variables, 64 DFS events
- Modalities before integration: CNV 1,096 × 19,337; RNA 1,095 × 8,000; RPPA 876 × 191
- Fixed split: 600 training patients and 150 untouched held-out patients
- Selected features: 200 (120 expression, 68 CNV, 12 proteomics)
- Best model by training CV: XGBoost, mean 5-fold CV AUC 0.829
- Honest held-out XGBoost AUC: 0.432; penalized Cox held-out C-index: 0.566
- CNV outcome tests: 0 of 19,337 significant at FDR 0.05
- Exploratory matched CNV-expression tests: 79 of 105 significant at FDR 0.05

The discrepancy between CV and held-out performance is retained and disclosed; the model
has not been relabeled, tuned on the test set, or presented as clinically useful.

## Implications for further research

The held-out results indicate that the current molecular feature panel does not generalize
well enough for clinical prediction. They do not prove that multi-omics data contain no useful
signal; instead, they identify where a future study needs stronger design and evidence.

Further research should prioritize fully nested feature selection, smaller and more stable
predictor panels, clinical-only baselines, survival-aware modeling, calibration, uncertainty
estimation, and prespecified evaluation horizons. Any revised model should be frozen before
assessment in an independent cohort, with careful endpoint and assay harmonization. External
validation—not additional tuning against the existing held-out set—is the necessary next step
before discussing clinical utility.

## Student and advanced-builder tracks

- **Required student track:** use the staged integrated Parquet dataset, run Phases 1–5,
  inspect the held-out results once, and discuss the limitations.
- **Advanced student extension:** compare clinical-only, omics-only, and combined models
  using nested validation without consulting the held-out set.
- **Advanced-builder track:** reproduce acquisition and preprocessing from raw TCGA and
  cBioPortal sources.
- **Future research track:** harmonize and externally validate a transferable model in an
  independent cohort such as METABRIC.

## Environment

```bash
conda env create -f environment.yml
conda activate brca_cnv
```

The master script now checks required packages before starting, so accidentally running it
from another environment fails immediately with an activation hint.

## Run the pipeline

Path A is the required student route. It downloads the staged dataset from Google Drive,
verifies its SHA-256 checksum, and completes Phases 1–3:

```bash
./run_full_pipeline.sh
```

Run Phase 5 separately after modeling:

```bash
python src/make_manuscript_figures.py
```

### Run the student path one component at a time

Students can bypass the master Bash script and run every required component directly from the
repository root. Run the commands in this order so that each script receives the artifacts
created by the preceding step:

```bash
# Phase 1: staged-data acquisition and quality control
bash scripts/fetch_staged_package.sh
python src/build_qc_report.py

# Phase 2: CNV analyses and multimodal feature selection
python src/phase2_cnv_analysis.py
python src/phase2_subtype_stratified_analysis.py
python src/phase2_cnv_gene_correlation.py
python src/phase2_feature_selection.py

# Phase 3: classification, survival modeling, and interpretation
python src/phase3_train_classifiers.py
python src/phase3_survival_analysis.py
python src/phase3_shap_interpretability.py

# Phase 5 and final validation
python src/make_manuscript_figures.py
pytest -q tests/test_data_contracts.py
```

This route is useful for teaching because students can inspect the new files in `data/`,
`models/`, and `data/results/` after each command. The phase wrappers
`src/run_phase2_complete.py` and `src/run_phase3_complete.py` remain available when students
want fewer commands without returning to the full master script.

Path B is the advanced-builder route and downloads Primary Tumor samples only:

```bash
python src/utils/gdc_client.py --fetch
bash scripts/run_preprocessing_pipeline.sh --path-b
python src/run_phase2_complete.py
python src/run_phase3_complete.py
```

Downloads are cached, checksum-verified, retried, and bounded to four concurrent streams.
For a small acquisition smoke test, add `--max-samples 50`. To rerun all analytical phases
from an existing integrated artifact:

```bash
./run_full_pipeline.sh --skip-fetch
```

The reproducible Snakemake graph mirrors Phases 1–3 and uses the staged Google Drive dataset
by default:

```bash
snakemake -s cli/Snakefile --cores 2
```

Preview the commands without running them:

```bash
snakemake -s cli/Snakefile --dry-run --printshellcmds --cores 2
```

The advanced-builder can select full raw acquisition explicitly:

```bash
snakemake -s cli/Snakefile --cores 2 --config data_path=B
```

Rule-specific output is retained under `logs/snakemake/`. Snakemake can reuse the active
`brca_cnv` environment, or create the declared environment when invoked with `--use-conda`.

The Google Drive URL and checksum for Path A live in
[`config/config.yaml`](config/config.yaml). The exact advanced-builder copy and its provenance
README are prepared under `data/results/release/`; the 114 MB dataset itself remains outside
Git and is installed into `data/processed/` for each student.

## Prediction tools

Start the standalone Flask application (no database, queue, or external service):

```bash
cd app
flask run
```

Open `http://127.0.0.1:5000`, download the feature template, and upload exactly one patient
row. A ready-to-upload synthetic example is included at
[`examples/example_patient.csv`](examples/example_patient.csv). The interface also shows
example `cnv_*`, `expr_*`, and `prot_*` headers and provides a manual form for ten influential
features. Missing selected features are median-imputed by the saved training pipeline and the
UI reports how many were supplied; partial-input scores demonstrate mechanics rather than a
complete patient assessment.

A CSV containing 2–100 rows is handled as a batch. The interface displays one summary row per
patient and offers a results CSV containing the classifier score, supplied-feature count,
Cox-estimated DFS-event risk at one, three, and five years, and the estimated median DFS time
when the fitted curve crosses 50%. These values describe the project's DFS proxy; they are not
predicted dates of metastasis, recurrence, or death.

Score one or more rows from the command line with the same prediction implementation:

```bash
python cli/predict_cli.py patient.csv --output predictions.json
python cli/predict_cli.py patient.csv --strict
```

`--strict` requires all 200 selected features in their exact training order.

The displayed classifier percentage is an uncalibrated XGBoost score for the documented DFS
recurrence/progression proxy using all three omics families. It is not a percentage likelihood
of “CNV metastasis” and is not a clinically validated absolute probability.

## Manuscript figures and validation

Regenerate eight headline figures as 300-DPI PNG and PDF files from saved artifacts only:

```bash
python src/make_manuscript_figures.py
pytest -q tests/test_data_contracts.py
```

Outputs land in `data/results/figures/manuscript/`; `figure_manifest.json` records provenance,
metrics, and interpretation limitations. The contract suite validates the integrated schema,
train/test separation, feature cap/order, held-out metrics, navigation map, and a real
model-backed Flask prediction.

The R/TCGAbiolinks downloader remains an advanced-builder reference. The Python GDC/cBioPortal
client is the validated acquisition implementation. Docker and the GPU sensitivity analysis
are optional scaffolds and are not imported by the required CPU workflow.

## Why this result belongs in the capstone

The gap between cross-validation and held-out performance is an intended teaching result,
not an error students are expected to hide. Real biomedical datasets often combine far more
candidate measurements than outcome events, incomplete follow-up, heterogeneous assays,
class imbalance, and imperfect clinical labels. A pipeline can run correctly and still
produce a model that does not generalize.

Students should finish this project able to explain:

- why 51 training events provide weak support for a 200-feature model;
- why feature selection performed before cross-validation can inflate internal estimates;
- why ordinary accuracy is misleading when only a small fraction of patients have events;
- why an untouched evaluation set must not be used to choose a better-looking algorithm;
- why a negative result can still be reproducible, informative bioinformatics research.

The required capstone stops at honest evaluation. A possible improvement path—nested feature
selection, smaller stable panels, clinical baselines, survival-aware modeling, calibration,
and independent-cohort validation—is described in the
[`Student Capstone Guide`](docs/STUDENT_CAPSTONE_GUIDE.md). It is an extension roadmap, not a
promise that a more complicated model will achieve a higher AUC.

For a short guided lesson, open
[`When a Good CV Score Fails`](lessons/0001-when-a-good-cv-score-fails.html) in a browser.
