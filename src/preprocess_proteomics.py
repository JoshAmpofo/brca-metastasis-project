"""
Normalize the converted RPPA matrix into final proteomics features.

Inputs:
    - data/processed/proteomics_raw_matrix.parquet

Outputs:
    - data/processed/proteomics_features.parquet  (patient_id + prot_* columns, float32)

Must implement:
    - Normalization method documented in docstring (e.g. median-centering per antibody)

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.

Normalization method
--------------------
cBioPortal's `data_rppa.txt` is already replicate-based-normalized (RBN) by TCGA, so
values arrive roughly centered -- re-standardizing wholesale would be redundant. What is
applied here, and why:

  1. Drop antibodies missing in more than MAX_MISSING_FRACTION of patients. Imputing a
     column that is majority-absent invents more data than it preserves.
  2. Median-center each antibody. Cheap, and it removes residual per-antibody offset
     without the variance distortion that dividing by a small SD can introduce.
  3. Median-impute the remaining sparse gaps, which after centering is 0.0. Left as NaN,
     these would force sklearn estimators in Phase 3 to drop whole patients.

Deliberately NOT scaled to unit variance: the tree models that dominate Phase 3 are
scale-invariant, and preserving each antibody's true spread keeps the SHAP values in
Phase 3 interpretable in the assay's own units.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import pandas as pd  # noqa: E402

from io_utils import load_config, read_parquet, resolve_path, write_parquet  # noqa: E402

MAX_MISSING_FRACTION = 0.30


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])

    df = read_parquet(processed / "proteomics_raw_matrix.parquet")
    print(f"[prot] loaded {df.shape[0]} patients x {df.shape[1] - 1} antibodies")

    value_cols = [c for c in df.columns if c != "patient_id"]
    values = df[value_cols]

    missing_frac = values.isna().mean()
    keep = missing_frac[missing_frac <= MAX_MISSING_FRACTION].index
    dropped = len(value_cols) - len(keep)
    print(f"[prot] missingness filter (<={MAX_MISSING_FRACTION:.0%}): "
          f"kept {len(keep)}, dropped {dropped}")
    values = values[keep]

    medians = values.median()
    centered = (values - medians).astype("float32")

    remaining = int(centered.isna().sum().sum())
    if remaining:
        print(f"[prot] median-imputing {remaining} remaining missing values (-> 0.0)")
        centered = centered.fillna(0.0)

    out_df = pd.concat(
        [df[["patient_id"]].reset_index(drop=True), centered.reset_index(drop=True)],
        axis=1,
    )
    out_df.columns = ["patient_id"] + [f"prot_{c}" for c in keep]

    print(f"[prot] final: {out_df.shape[0]} patients x {out_df.shape[1] - 1} antibodies")
    out = processed / "proteomics_features.parquet"
    write_parquet(out_df, out)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
