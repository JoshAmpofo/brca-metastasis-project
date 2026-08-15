"""
Extract clinical, subtype, and outcome features, deriving the modeling labels.

Inputs:
    - data/raw/clinical/gdc_clinical.parquet     (age, stage, M-stage)
    - data/raw/clinical/pancan_clinical.parquet  (DFS_STATUS, DFS_MONTHS, SUBTYPE)
    - data/raw/clinical/legacy_clinical.parquet  (ER/PR/HER2 by IHC)

Outputs:
    - data/processed/clinical_features.parquet

Must implement:
    - Derive metastasis_event (0/1) and time_to_event (days) from raw follow-up fields — verify exact source column names against the real export, do not assume
    - Derive TNBC_flag = (ER_status=='Negative' & PR_status=='Negative' & HER2_status=='Negative')

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.

=============================================================================
LABEL PROVENANCE AND ITS LIMITATION -- READ BEFORE USING metastasis_event
=============================================================================
`metastasis_event` is derived from cBioPortal PanCanAtlas **DFS_STATUS**
(disease-free survival), NOT from AJCC M-stage.

This is a documented PROXY, and the distinction is scientifically material:

    DFS counts recurrence OR progression of any kind -- INCLUDING LOCAL
    recurrence -- whereas "metastasis" in the strict sense means distant
    spread. A patient with a local chest-wall recurrence and no distant
    disease counts as an event here.

Why the proxy is nonetheless the right choice -- every strict alternative in the
real data is unusable (verified against the live GDC/cBioPortal APIs):

    Candidate source                            Positives    Verdict
    ------------------------------------------  -----------  ----------------------
    diagnoses.ajcc_pathologic_m == M1            22 / 1098   Too rare, and M1 means
                                                             metastatic AT DIAGNOSIS,
                                                             not progression
    diagnoses.progression_or_recurrence               1      Effectively empty
    diagnoses.metastasis_at_diagnosis                29      Too sparse (688 missing)
    follow_ups.progression_or_recurrence == yes      96      Real signal, but no
                                                             cleanly paired event time
    DFS_STATUS + DFS_MONTHS                      84 / 942    SELECTED

This caveat is repeated in the generated qc_report.md and RELEASE_README.md, and
belongs in the manuscript's limitations section. Do not describe model output as
predicting distant metastasis without this qualification.
=============================================================================
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from io_utils import load_config, resolve_path, write_parquet  # noqa: E402

DAYS_PER_MONTH = 30.44

DFS_MAP = {"0:DiseaseFree": 0, "1:Recurred/Progressed": 1}

# Indeterminate/Equivocal must become Unknown, never Negative. Collapsing them to
# Negative would manufacture triple-negative patients who are not triple-negative.
RECEPTOR_MAP = {
    "Positive": "Positive",
    "Negative": "Negative",
    "Indeterminate": "Unknown",
    "Equivocal": "Unknown",
    "[Not Evaluated]": "Unknown",
    "[Not Available]": "Unknown",
    "[Unknown]": "Unknown",
}

RECEPTORS = {
    "ER_status": "ER_STATUS_BY_IHC",
    "PR_status": "PR_STATUS_BY_IHC",
    "HER2_status": "IHC_HER2",
}


def _normalize_receptor(series):
    return series.map(lambda v: RECEPTOR_MAP.get(v, "Unknown") if pd.notna(v) else "Unknown")


def main():
    cfg = load_config()
    raw = resolve_path(cfg["paths"]["raw_dir"]) / "clinical"

    gdc = pd.read_parquet(raw / "gdc_clinical.parquet")
    pancan = pd.read_parquet(raw / "pancan_clinical.parquet")
    legacy = pd.read_parquet(raw / "legacy_clinical.parquet")
    print(f"[clinical] sources: GDC {len(gdc)}, PanCanAtlas {len(pancan)}, "
          f"legacy {len(legacy)}")

    # Three-way outer join. ER/PR/HER2 live ONLY in the legacy study (PanCanAtlas exposes
    # 60 clinical attributes, none of them hormone-receptor status), so this is forced.
    df = gdc.merge(pancan, on="patient_id", how="outer").merge(
        legacy, on="patient_id", how="outer"
    )
    print(f"[clinical] merged: {len(df)} patients")

    # ---- label ----
    df["metastasis_event"] = df["DFS_STATUS"].map(DFS_MAP)
    df["time_to_event"] = (
        pd.to_numeric(df["DFS_MONTHS"], errors="coerce") * DAYS_PER_MONTH
    )

    # An event with no time, or a negative time, cannot be used by a survival model.
    bad_time = df["metastasis_event"].notna() & (
        df["time_to_event"].isna() | (df["time_to_event"] < 0)
    )
    if bad_time.any():
        print(f"[clinical] dropping label for {int(bad_time.sum())} patients with "
              f"missing/negative DFS_MONTHS")
        df.loc[bad_time, ["metastasis_event", "time_to_event"]] = np.nan

    labeled = df["metastasis_event"].notna()
    n_labeled = int(labeled.sum())
    events = int(df.loc[labeled, "metastasis_event"].sum())
    print(f"[clinical] label: {n_labeled} patients, {events} events "
          f"({events / max(n_labeled, 1):.1%}) -- DFS PROXY, see module docstring")

    # ---- receptors + subtype ----
    for out_col, src_col in RECEPTORS.items():
        df[out_col] = _normalize_receptor(df[src_col])

    df["TNBC_flag"] = (
        (df["ER_status"] == "Negative")
        & (df["PR_status"] == "Negative")
        & (df["HER2_status"] == "Negative")
    ).astype("int8")
    print(f"[clinical] TNBC: {int(df['TNBC_flag'].sum())} patients")

    df["PAM50"] = (
        df["SUBTYPE"].astype("string").str.replace("BRCA_", "", regex=False)
    )
    print(f"[clinical] PAM50: {int(df['PAM50'].notna().sum())} assigned -> "
          f"{df['PAM50'].value_counts().to_dict()}")

    df["age_at_diagnosis"] = pd.to_numeric(df["age_at_diagnosis"], errors="coerce")

    keep = [
        "patient_id",
        "age_at_diagnosis",
        "stage",
        "ajcc_pathologic_m",
        "vital_status",
        "ER_status",
        "PR_status",
        "HER2_status",
        "PAM50",
        "TNBC_flag",
        "metastasis_event",
        "time_to_event",
    ]
    out_df = df[keep].copy()

    for col in ("ER_status", "PR_status", "HER2_status", "PAM50"):
        out_df[col] = out_df[col].astype("category")

    out = resolve_path(cfg["paths"]["processed_dir"]) / "clinical_features.parquet"
    write_parquet(out_df, out)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
