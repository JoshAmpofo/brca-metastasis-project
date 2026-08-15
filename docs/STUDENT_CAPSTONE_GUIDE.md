# Student Capstone Guide: Learning from a Model That Does Not Generalize

## Capstone question

Can primary-tumor copy number, expression, and proteomic measurements predict a documented
disease-free-survival recurrence/progression proxy in TCGA-BRCA—and how confidently can we
trust the resulting model?

The second half of that question matters as much as the first. This project deliberately
keeps the disappointing held-out result because reproducible negative results are part of
real bioinformatics.

## What students will build

Students follow a complete CPU pipeline:

1. Acquire or fetch documented primary-tumor data.
2. Normalize CNV, RNA expression, clinical, and RPPA measurements.
3. Integrate patients across modalities and run quality-control checks.
4. Test CNV associations and CNV-expression concordance.
5. Select a bounded multimodal feature panel using training patients only.
6. Compare four classifiers and fit a penalized Cox model.
7. Interpret predictions using SHAP.
8. Use the same saved models through a CLI and Flask application.
9. Regenerate publication figures from saved artifacts without retraining.

The student-facing route uses the staged 114 MB integrated Parquet artifact. Downloading and
processing the approximately 4.6 GB raw cache is an advanced-builder exercise.

The same required path can be orchestrated with
`snakemake -s cli/Snakefile --cores 2`. Path A is the default; the raw-data builder is an
explicit advanced-builder extension selected with `--config data_path=B`.

Students who want to run each analytical component separately instead of using the master
Bash script can follow the ordered commands under **Run the student path one component at a
time** in the project [`README`](../README.md). That walkthrough exposes every required Phase
1, Phase 2, Phase 3, figure-generation, and validation command.

For the Flask exercise, students can upload `examples/example_patient.csv` or use the manual
entry form. Both examples intentionally supply only ten features; the application reports
that the remaining features were median-imputed. This validates the interface and illustrates
missing-data handling, but it does not represent a clinically complete patient profile.
Students may also upload 2–100 rows to compare batch outputs and download the summary CSV.
The classifier percentage is a model score for the broad DFS proxy, while the one-, three-,
and five-year columns come from the separate Cox model. Neither is a validated probability of
CNV-driven metastasis, and “median DFS not reached” is not a prediction of infinite survival.

## The result students should confront

| Quantity | Observed result | Interpretation |
|---|---:|---|
| Integrated cohort | 750 patients | Reasonable patient count, but events determine effective information |
| DFS proxy events | 64 total, 51 training | Sparse outcome relative to candidate predictors |
| Selected features | 200 | Much larger than the event count can reliably support |
| XGBoost training CV AUC | 0.829 | Optimistic internal comparison; selection occurred before classifier CV |
| XGBoost held-out AUC | 0.432 | No demonstrated discrimination in the held-out sample |
| Held-out Cox C-index | 0.566 | Weak time-to-event ranking performance |
| Outcome-associated CNVs at FDR 0.05 | 0 | The data do not support a significant CNV-outcome claim |

The model-family choice was made from training cross-validation only. Students must not
switch to the MLP because its already-observed held-out AUC happens to look better; doing so
would turn the test set into a tuning set.

## Why this can happen without a coding bug

### High dimensionality and few events

There are tens of thousands of omics measurements but only 51 training events. Models can
find unstable patterns that appear useful within resampled training data yet disappear in
new patients. Modern sample-size planning considers outcome frequency, candidate parameters,
anticipated model fit, and desired precision—not patient count alone.

### Selection outside classifier folds

Feature selection uses only the training partition, so it does not leak the final held-out
patients. However, the same selected panel is reused in all classifier CV folds. Consequently,
the CV score is suitable for the specified model-family comparison but is not a fully nested,
unbiased estimate of the complete discovery procedure.

### Endpoint limitations

The event label represents disease-free-survival recurrence or progression, including local
recurrence. It is not a clean distant-metastasis endpoint. Binary classification also ignores
how long event-free patients were followed and whether they were censored early.

### Modality intersection and missingness

Requiring multiple omics modalities reduces the cohort. Median imputation makes the model
runnable but cannot recover biological information that was never measured.

## Required student interpretation

After running the pipeline, answer these questions using saved tables and figures:

1. Why is the number of events more informative than the total number of patients here?
2. Which transformations were learned from training data, and which analyses used all data?
3. Why would choosing the MLP after viewing its test AUC invalidate a clean comparison?
4. Why can 91% accuracy be achieved by predicting no events, and which metrics are preferable?
5. What does “zero discoveries at FDR 0.05” permit you to conclude—and what does it not permit?
6. Which claims in the web application would become unsafe if the research disclaimer vanished?

Students should cite specific artifacts such as `models/metrics.json`,
`data/processed/model_split.json`, and `data/results/tables/qc_report.md` in their responses.

## Improvement roadmap

These extensions teach how the next study should be designed. They must not silently replace
the reported baseline.

### Level 1 — stronger baselines

- Compare clinical-only, expression-only, CNV-only, and combined predictor sets.
- Add an interpretable penalized logistic-regression baseline.
- Compare small panels of 10, 25, and 50 features.
- Report PR-AUC, balanced accuracy, Brier score, and confidence intervals alongside AUC.

### Level 2 — fully nested internal validation

- Put imputation, scaling, feature selection, and tuning inside the inner folds.
- Use outer folds only for performance estimation.
- Record how often each feature is selected to measure panel stability.
- Keep grids deliberately small enough for a two-core, 4 GB student machine.

The current held-out results are already known. Do not use them to select panel size,
algorithm, hyperparameters, or thresholds during this extension.

### Level 3 — survival-aware modeling

- Select Cox predictors using the survival outcome rather than classifier ranks.
- Tune penalization inside resampling.
- Check proportional-hazards assumptions.
- Report time-specific calibration and discrimination at a prespecified horizon.
- Treat censoring explicitly rather than turning every non-event into a permanent control.

### Level 4 — external validation

- Define the intended population, prediction time, endpoint, and clinical decision first.
- Harmonize only predictors that can be measured consistently in an independent cohort.
- Validate a frozen model in a cohort such as METABRIC.
- Compare clinical-only and clinical-plus-omics models before claiming added value.
- Assess calibration, net clinical benefit, subgroup performance, and assay reproducibility.

External validation is a future research project, not a weekend requirement.

## Scientific guardrails

- Do not tune against the held-out evaluation results.
- Do not replace “DFS proxy” with “distant metastasis.”
- Do not describe exploratory top-ranked genes as FDR-significant discoveries.
- Do not interpret SHAP values as causal effects.
- Do not claim clinical utility from AUC or C-index alone.
- Do not hide a negative result by reporting only the best split or model.

## Suggested assessment rubric

| Dimension | Evidence of completion |
|---|---|
| Reproducibility | Pipeline and contract tests run successfully from documented commands |
| Data provenance | Student identifies sources, sample-type restriction, and endpoint caveat |
| Statistical reasoning | Student explains imbalance, event scarcity, multiplicity, and leakage risk |
| Model evaluation | Student distinguishes training CV, held-out evaluation, and external validation |
| Interpretation | Student makes claims consistent with uncertainty and negative findings |
| Extension design | Proposed improvement preserves fold isolation and laptop constraints |

Correct interpretation should receive more credit than achieving a larger metric.

## Trusted starting points

- [TRIPOD+AI reporting guidance](https://www.bmj.com/content/385/bmj.q902)
- [PROBAST+AI quality and risk-of-bias guidance](https://www.bmj.com/content/388/bmj-2024-082505)
- [Clinical prediction-model sample-size guidance](https://www.bmj.com/content/368/bmj.m441)
- [Nested cross-validation with embedded feature selection for transcriptomics](https://pmc.ncbi.nlm.nih.gov/articles/PMC10125905/)

The goal is not to force the dataset to tell a more exciting story. The goal is to learn how
to tell the story the evidence actually supports.
