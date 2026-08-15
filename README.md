# BRCA Multi-Omics Recurrence-Risk Research Pipeline

This repository implements the required CPU path in
[`BRCA_Pipeline_Build_Spec.md`](BRCA_Pipeline_Build_Spec.md): primary-tumor TCGA-BRCA
acquisition, multimodal preprocessing, CNV analysis, leakage-controlled feature selection,
classification and survival modeling, SHAP interpretation, web/CLI prediction tools, and
publication figures.

> **Research use only.** The modeled outcome is a disease-free-survival proxy covering
> recurrence or progression (including local recurrence), not a strict distant-metastasis
> endpoint. Held-out performance does not support clinical use.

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

## Environment

```bash
conda env create -f environment.yml
conda activate brca_cnv
```

The master script now checks required packages before starting, so accidentally running it
from another environment fails immediately with an activation hint.

## Run the pipeline

Path B is the fully tested builder route and downloads Primary Tumor samples only:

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

The reproducible Snakemake graph mirrors Phases 1–3:

```bash
snakemake -s cli/Snakefile --cores 2
```

Path A is the student-facing staged-data route, but it intentionally remains unavailable
until the 114 MB release artifact is published and `staged_package.url` plus
`staged_package.sha256` are set in [`config/config.yaml`](config/config.yaml). The local,
checksum-verified release payload is prepared under `data/results/release/`.

## Prediction tools

Start the standalone Flask application (no database, queue, or external service):

```bash
cd app
flask run
```

Open `http://127.0.0.1:5000`, download the feature template, and upload exactly one patient
row. Missing selected features are median-imputed by the saved training pipeline and the UI
reports how many were supplied.

Score one or more rows from the command line with the same prediction implementation:

```bash
python cli/predict_cli.py patient.csv --output predictions.json
python cli/predict_cli.py patient.csv --strict
```

`--strict` requires all 200 selected features in their exact training order.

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

The R/TCGAbiolinks downloader remains an instructor reference. The Python GDC/cBioPortal
client is the validated acquisition implementation. Docker and the GPU sensitivity analysis
are optional scaffolds and are not imported by the required CPU workflow.
