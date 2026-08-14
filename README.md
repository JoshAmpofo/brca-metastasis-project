# BRCA Metastasis Prediction Pipeline

Scaffold generated from `BRCA_Pipeline_Build_Spec.md`. Every file below is a stub —
see that spec (Section 4) for the full purpose/inputs/outputs/must-implement details
for each one, and Section 3 for the data contracts every script must honor.

## Quickstart (Path A — default, staged data)
1. `conda env create -f environment.yml && conda activate brca_cnv`
2. `bash scripts/fetch_staged_package.sh`
3. `bash scripts/run_preprocessing_pipeline.sh` (re-runs QC only, since data is pre-integrated)
4. `python src/run_phase2_complete.py`
5. `python src/run_phase3_complete.py`
6. `cd app && flask run`

## Path B (optional, full self-download, 8GB+ RAM recommended)
1. `conda env create -f environment_r.yml && conda activate brca_r`
2. `Rscript src/download_tcga_data.R`
3. Continue from step 3 above.
