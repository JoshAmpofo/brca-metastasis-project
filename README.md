# CNV Driven Metastasis Prediction in Breast Cancer: An Interpretable Deep Learning Approach Integrating Multi Omics and Temporal Progression Data

## Project Overview

This project investigates whether integrated molecular features from breast cancer patients can be used to characterize recurrence risk and support prediction of disease progression.

The analysis combines copy number variation, RNA expression, protein expression, and clinical information from the TCGA BRCA cohort. Machine learning and survival analysis methods were used to identify informative molecular features, compare predictive models, evaluate performance on an untouched held out cohort, and interpret model predictions.

The project was developed as a reproducible computational biology workflow with an emphasis on biological interpretation, model validation, and transparent reporting of limitations.

## Important Endpoint Note

The original project title refers to metastasis prediction. However, the clinical endpoint available in this analysis is derived from disease free survival data.

The outcome represents recurrence or progression, including local recurrence. It should therefore be interpreted as a recurrence or progression proxy rather than confirmed distant metastasis.

For scientific accuracy, the results in this repository are reported according to the available disease free survival endpoint.

## Research Objective

The main objective was to investigate whether integrated multi omics features can provide useful information for breast cancer recurrence risk prediction and whether copy number alterations show relationships with gene expression and clinical outcome.

The analysis focused on five major questions:

1. What is the molecular composition and quality of the integrated TCGA BRCA dataset?

2. Are specific copy number features associated with recurrence or progression?

3. Do copy number alterations show concordance with corresponding gene expression?

4. Can machine learning models distinguish patients with and without observed recurrence or progression?

5. Which molecular features contribute most strongly to model predictions and survival risk?

## Dataset

The analysis used a staged integrated TCGA BRCA dataset containing:

| Data type             | Features |
| --------------------- | -------: |
| Copy number variation |   19,337 |
| RNA expression        |    8,000 |
| Protein expression    |      191 |
| Clinical variables    |       11 |
| Total variables       |   27,539 |
| Patients              |      750 |

The cohort contained 64 observed DFS events, corresponding to approximately 8.5 percent of patients.

A fixed patient split was used throughout the modelling workflow:

| Cohort   | Patients | Events |
| -------- | -------: | -----: |
| Training |      600 |     51 |
| Held out |      150 |     13 |

The held out cohort was kept separate from feature selection and model fitting and was used only for final evaluation.

## Computational Workflow

The analysis followed the following sequence:

```text
Integrated BRCA Dataset
        |
        v
Quality Control
        |
        v
Clinical and Molecular Characterization
        |
        v
CNV Outcome Analysis
        |
        v
Subtype Stratified CNV Analysis
        |
        v
CNV Expression Correlation
        |
        v
Feature Selection
        |
        v
Machine Learning Classification
        |
        v
Survival Analysis
        |
        v
SHAP Interpretation
        |
        v
Manuscript Figure Generation
```

## Quality Control

Initial quality control assessed the structure of the integrated dataset, missing values, subtype distributions, and extreme observations.

The analysis identified:

• 750 patients

• 27,539 variables excluding patient identifiers

• 64 DFS events

• CNV as the largest molecular feature family with 19,337 variables

Clinical subtype distributions were also examined for ER status, PR status, HER2 status, PAM50 classification, and triple negative breast cancer status.

Extreme values were identified using an IQR based rule. These were treated as review flags rather than automatically removed from the analysis.

## CNV Differential Analysis

A total of 19,337 CNV features were tested for association with the recurrence or progression endpoint.

After multiple testing correction:

**0 of 19,337 CNV features reached FDR less than or equal to 0.05.**

Several features showed nominal associations before correction, but these findings did not remain statistically significant after controlling for multiple comparisons.

This result was retained as an important negative finding rather than selecting nominally significant features for reporting.

## Subtype Stratified Analysis

To investigate possible molecular heterogeneity, CNV analysis was repeated within selected clinically relevant groups:

| Group         | Patients | Events |
| ------------- | -------: | -----: |
| ER positive   |      534 |     38 |
| ER negative   |      177 |     22 |
| HER2 positive |      111 |      8 |
| TNBC          |       83 |      8 |

The subtype analyses produced several nominal associations, but these exploratory findings did not remain significant after multiple testing correction.

The subtype analysis was therefore interpreted as exploratory evidence of possible heterogeneity rather than as confirmation of subtype specific biomarkers.

## CNV and Gene Expression Concordance

A matched CNV expression analysis was performed for 105 genes for which corresponding copy number and expression measurements were available.

Unlike the outcome based CNV analysis, this analysis identified substantial relationships between copy number and gene expression.

**79 of 105 matched gene pairs reached FDR less than or equal to 0.05.**

The strongest observed correlation was:

| Gene    | Correlation |
| ------- | ----------: |
| CHKA    |       0.591 |
| TMEM134 |       0.559 |
| CORO1B  |       0.557 |
| CANT1   |       0.545 |
| NDUFS8  |       0.530 |

These results indicate that copy number alterations can be concordant with gene expression changes in the dataset.

However, correlation does not demonstrate biological causation and does not by itself establish an association with recurrence.

## Feature Selection

The integrated molecular matrix contained more than 27,000 variables, which is substantially larger than the number of patients.

To reduce dimensionality while protecting the held out cohort from information leakage, feature selection was performed using the training partition only.

The selection strategy combined:

• mRMR ranking

• LASSO based selection

• Random Forest importance ranking

The process reduced the candidate space to 1,500 variables before producing the final feature panel.

The final modelling matrix contained:

| Feature family     | Selected features |
| ------------------ | ----------------: |
| RNA expression     |               120 |
| CNV                |                68 |
| Protein expression |                12 |
| Total              |               200 |

The feature selection procedure was performed using the 600 patient training partition.

The 150 patient held out cohort remained untouched.

## Machine Learning Models

Four classification models were compared:

### Random Forest

A tree ensemble model designed to capture nonlinear relationships and interactions among molecular variables.

### XGBoost

A gradient boosting model that builds trees sequentially to improve prediction errors from previous trees.

### LightGBM

Another gradient boosting approach designed for efficient tree based learning.

### Multilayer Perceptron

A neural network model used to investigate whether a nonlinear neural approach could provide useful discrimination.

## Cross Validation Results

Models were compared using five fold cross validation within the training partition.

| Model         | Mean training CV AUC | Held out AUC |
| ------------- | -------------------: | -----------: |
| Random Forest |                0.819 |        0.494 |
| XGBoost       |                0.829 |        0.432 |
| LightGBM      |                0.800 |        0.455 |
| MLP           |                0.734 |        0.609 |

XGBoost achieved the highest mean training cross validation AUC and was therefore selected as the primary classifier according to the predefined training based selection criterion.

## Held Out Evaluation

The final XGBoost classifier achieved:

**Held out AUC: 0.432**

At the selected decision threshold:

**Sensitivity: 0.308**

**Specificity: 0.562**

The substantial difference between training cross validation performance and held out performance indicates limited generalization to the untouched cohort.

This result is important because it demonstrates that strong internal cross validation performance does not necessarily translate into strong performance on unseen patients.

The held out cohort was not used to switch the selected model after observing the results.

Although the MLP produced a higher held out AUC of 0.609, selecting it after inspecting the held out result would compromise the independence of the evaluation set.

For this reason, XGBoost remains the reported primary model according to the predefined selection rule.

## Survival Analysis

A penalized Cox proportional hazards model was used to investigate time to recurrence or progression.

The model was fitted using the training data and evaluated on the untouched held out cohort.

The held out concordance index was:

**C index: 0.566**

The concordance index measures how consistently the model ranks patients according to their observed survival or event times.

A value near 0.5 represents limited discrimination, while higher values indicate stronger concordance.

The observed C index therefore suggests modest predictive discrimination rather than strong clinical performance.

## Model Interpretation

SHAP analysis was applied to the XGBoost model using TreeExplainer.

The analysis examined the contribution of the selected molecular features to individual model predictions.

The most important feature in the SHAP analysis was:

**expr_MARVELD3**

Other highly ranked features included molecular variables from expression, CNV, and protein data.

SHAP values were used to understand model behaviour and feature contribution.

These results should not be interpreted as evidence that a feature is a causal driver of recurrence or as proof that it represents a clinically validated biomarker.

## Key Findings

The major findings from the analysis were:

1. The integrated cohort contained 750 breast cancer patients and more than 27,000 molecular and clinical variables.

2. The dataset contained relatively few DFS events compared with the total number of patients.

3. No CNV feature remained significantly associated with the outcome after multiple testing correction.

4. Strong CNV expression concordance was observed for many matched genes, with 79 of 105 tested pairs reaching FDR significance.

5. Feature selection reduced more than 27,000 variables to a final panel of 200 variables using the training cohort only.

6. XGBoost achieved the highest mean five fold training CV AUC at 0.829.

7. The XGBoost held out AUC decreased to 0.432, demonstrating a substantial generalization gap.

8. The penalized Cox model achieved a held out C index of 0.566.

9. SHAP analysis provided an interpretable view of feature contributions to the model.

10. The overall findings do not support a claim of clinical readiness or reliable metastasis prediction.

## Reproducibility

The project was executed in a Linux based environment using Conda.

Example environment:

```bash
conda activate brca_cnv
```

Core software included:

```text
Python 3.10
Snakemake 7.32.4
pandas
numpy
scikit learn
XGBoost
LightGBM
SHAP
lifelines
matplotlib
seaborn
PyYAML
```

The analysis was designed for a low resource CPU environment.

The Tier 1 configuration used two parallel jobs and was designed for approximately 4 GB RAM.

## Main Analysis Commands

The main analysis scripts were executed sequentially:

```bash
python src/build_qc_report.py

python src/phase2_cnv_analysis.py

python src/phase2_subtype_stratified_analysis.py

python src/phase2_cnv_gene_correlation.py

python src/phase2_feature_selection.py

python src/phase3_train_classifiers.py

python src/phase3_survival_analysis.py

python src/phase3_shap_interpretability.py

python src/make_manuscript_figures.py
```

The repository also contains a Snakemake workflow.

A dry run was successfully evaluated using:

```bash
snakemake -s cli/Snakefile --dry-run --printshellcmds --cores 2
```

The individual analysis scripts were used for the reported analysis so that each stage could be inspected and understood directly.

## Generated Outputs

The analysis produced:

### Quality Control

```text
data/results/tables/qc_report.md
data/results/tables/qc_subtype_balance.csv
data/results/tables/qc_missingness_by_column.parquet
data/results/tables/qc_outlier_flags.parquet
```

### CNV Analysis

```text
data/results/tables/cnv_differential_results.parquet
data/results/tables/cnv_differential_by_subtype.parquet
data/results/tables/cnv_expression_correlation.parquet
```

### Feature Selection

```text
data/processed/model_split.json
data/processed/selected_features.json
data/results/tables/feature_selection_ranking.parquet
```

### Machine Learning

```text
models/best_classifier.joblib
models/feature_list.json
models/metrics.json
models/cox_model.joblib
models/shap_explainer.joblib
```

### Figures

Eight manuscript figures were generated:

```text
Figure 1  CNV gain frequency

Figure 2  Subtype CNV comparison

Figure 3  CNV expression concordance

Figure 4  Feature selection

Figure 5  Held out ROC curve

Figure 6  SHAP feature importance

Figure 7  Kaplan Meier analysis of CNV burden

Figure 8  Kaplan Meier analysis by PAM50 subtype
```

## Repository Structure

```text
brca-metastasis-project/
│
├── config/
│   └── config.yaml
│
├── data/
│   ├── processed/
│   └── results/
│
├── models/
│
├── src/
│
├── scripts/
│
├── cli/
│   └── Snakefile
│
├── tests/
│
├── requirements.txt
│
├── MISSION.md
│
├── README.md
│
└── run_full_pipeline.sh
```

## Limitations

Several limitations must be considered when interpreting these results.

### Limited Number of Events

Only 64 recurrence or progression events were observed among 750 patients. This creates a difficult statistical setting for high dimensional modelling.

### High Dimensionality

The original matrix contained more than 27,000 variables for only 750 patients.

### Generalization Gap

The strong training cross validation performance of XGBoost did not translate to the held out cohort.

This suggests possible overfitting, instability, or limited reproducibility of the selected feature patterns.

### Endpoint Limitation

The outcome represents DFS recurrence or progression and is not equivalent to confirmed distant metastasis.

### Exploratory CNV Findings

The outcome based CNV analysis produced no FDR significant features.

The subtype and CNV expression analyses therefore remain exploratory.

### No External Validation

The present analysis does not include an independent external cohort such as METABRIC.

### No Clinical Readiness Claim

The models are research models and should not be considered clinically validated prediction tools.

## Future Work

Future development could include:

• Nested validation for feature selection and model tuning

• Clinical only baseline models

• Omics only baseline models

• Combined clinical and omics models

• Survival aware machine learning approaches

• Calibration analysis

• Stability analysis across repeated splits

• External validation using an independent breast cancer cohort

• Evaluation at prespecified clinical time horizons

• Investigation of smaller and more stable molecular feature panels

## Validation

Repository tests were executed using:

```bash
pytest -q tests/test_data_contracts.py
```

Result:

```text
8 passed
```

## Research Interpretation

The main value of this project is not simply achieving a high predictive score.

The analysis demonstrates the importance of:

• separating training and evaluation data

• protecting the held out cohort from feature selection

• correcting for multiple testing

• distinguishing correlation from causation

• interpreting survival models differently from classification models

• investigating model interpretability

• reporting negative findings honestly

• recognizing the difference between cross validation performance and true generalization

This project therefore serves as a reproducible computational biology study of multi omics breast cancer data while also demonstrating practical challenges in high dimensional biomedical machine learning.

## Author

**Isreal Oluwafemi Abiodun**

Computational Biology | Bioinformatics | Cancer Genomics | Machine Learning

Nigeria

## Project Status

Research project and computational portfolio project.

The repository contains the analysis workflow, generated results, modelling artifacts, interpretation outputs, and reproducibility documentation for the study.