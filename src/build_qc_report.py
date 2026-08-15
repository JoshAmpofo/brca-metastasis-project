"""
Generate a QC summary of the integrated dataset.

Inputs:
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/qc_report.md
    - data/results/figures/ (missingness + subtype-balance plots)

Must implement:
    - Missingness-by-column summary
    - Subtype balance table (ER/PR/HER2/TNBC/PAM50)
    - Basic outlier flags

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from io_utils import (  # noqa: E402
    assert_required_columns,
    load_config,
    read_parquet,
    resolve_path,
)


REQUIRED = [
    "patient_id",
    "ER_status",
    "PR_status",
    "HER2_status",
    "PAM50",
    "TNBC_flag",
    "metastasis_event",
    "time_to_event",
]


def _family(column: str) -> str:
    for prefix, family in (("cnv_", "CNV"), ("expr_", "RNA-Seq"), ("prot_", "Proteomics")):
        if column.startswith(prefix):
            return family
    return "Clinical"


def _markdown_table(df: pd.DataFrame) -> list[str]:
    if df.empty:
        return ["_No rows._"]
    headers = [str(c) for c in df.columns]
    rows = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for values in df.itertuples(index=False, name=None):
        rows.append("| " + " | ".join(str(v).replace("|", "\\|") for v in values) + " |")
    return rows


def _missingness(df: pd.DataFrame) -> pd.DataFrame:
    out = pd.DataFrame({
        "column": df.columns,
        "missing_n": df.isna().sum().to_numpy(),
        "missing_pct": (df.isna().mean().to_numpy() * 100),
    })
    out["family"] = out["column"].map(_family)
    return out.sort_values(["missing_pct", "column"], ascending=[False, True])


def _subtype_balance(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    labels = {
        "ER_status": None,
        "PR_status": None,
        "HER2_status": None,
        "PAM50": None,
        "TNBC_flag": {0: "Non-TNBC", 1: "TNBC"},
    }
    for column, mapping in labels.items():
        values = df[column].map(mapping) if mapping else df[column].astype("object")
        values = values.where(pd.notna(values), "Missing")
        counts = values.value_counts(dropna=False)
        for level, count in counts.items():
            rows.append({
                "variable": column,
                "level": str(level),
                "n": int(count),
                "percent": round(100 * int(count) / len(df), 1),
            })
    return pd.DataFrame(rows)


def _outlier_flags(df: pd.DataFrame, feature_cols: list[str]) -> pd.DataFrame:
    """Count extreme 5-IQR feature values per patient without materializing a second full matrix."""
    counts = np.zeros(len(df), dtype="int32")
    assessed = 0
    for start in range(0, len(feature_cols), 500):
        cols = feature_cols[start:start + 500]
        block = df[cols]
        q1 = block.quantile(0.25)
        q3 = block.quantile(0.75)
        iqr = q3 - q1
        usable = iqr[iqr > 0].index
        if len(usable):
            flags = block[usable].lt(q1[usable] - 5 * iqr[usable]) | block[usable].gt(
                q3[usable] + 5 * iqr[usable]
            )
            counts += flags.sum(axis=1).to_numpy(dtype="int32")
            assessed += len(usable)
    return pd.DataFrame({
        "patient_id": df["patient_id"].astype(str),
        "extreme_value_count": counts,
        "extreme_value_pct": np.where(assessed, counts / assessed * 100, 0).astype("float32"),
    }).sort_values("extreme_value_count", ascending=False)


def _write_plots(
    missing: pd.DataFrame,
    balance: pd.DataFrame,
    figures_dir,
) -> None:
    figures_dir.mkdir(parents=True, exist_ok=True)

    family_missing = missing.groupby("family", observed=True)["missing_pct"].mean().sort_values()
    fig, ax = plt.subplots(figsize=(7, 4))
    family_missing.plot.barh(ax=ax, color="#3b82f6")
    ax.set_xlabel("Mean missing values across columns (%)")
    ax.set_ylabel("")
    ax.set_title("Missingness by data family")
    fig.tight_layout()
    fig.savefig(figures_dir / "qc_missingness_by_family.png", dpi=180)
    plt.close(fig)

    variables = ["ER_status", "PR_status", "HER2_status", "TNBC_flag", "PAM50"]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7))
    for ax, variable in zip(axes.flat, variables):
        part = balance[balance["variable"] == variable]
        ax.bar(part["level"], part["n"], color="#2563eb")
        ax.set_title(variable)
        ax.tick_params(axis="x", rotation=35)
        ax.set_ylabel("Patients")
    axes.flat[-1].axis("off")
    fig.suptitle("Clinical and molecular subtype balance")
    fig.tight_layout()
    fig.savefig(figures_dir / "qc_subtype_balance.png", dpi=180)
    plt.close(fig)


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results = resolve_path(cfg["paths"]["results_dir"])
    tables_dir = results / "tables"
    figures_dir = results / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)

    df = read_parquet(processed / "brca_integrated_v1.parquet")
    assert_required_columns(df, REQUIRED)
    feature_cols = [c for c in df.columns if c.startswith(("cnv_", "expr_", "prot_"))]
    if not feature_cols:
        raise ValueError("Integrated table has no omics feature columns")

    missing = _missingness(df)
    missing.to_parquet(tables_dir / "qc_missingness_by_column.parquet", index=False)
    balance = _subtype_balance(df)
    balance.to_csv(tables_dir / "qc_subtype_balance.csv", index=False)
    outliers = _outlier_flags(df, feature_cols)
    outliers.to_parquet(tables_dir / "qc_outlier_flags.parquet", index=False)
    _write_plots(missing, balance, figures_dir)

    family_counts = pd.DataFrame([
        {"family": family, "columns": int(sum(
            c != "patient_id" and _family(c) == family for c in df.columns
        ))}
        for family in ("CNV", "RNA-Seq", "Proteomics", "Clinical")
    ])
    top_missing = missing.head(30).copy()
    top_missing["missing_pct"] = top_missing["missing_pct"].round(2)
    top_outliers = outliers.head(20).copy()
    top_outliers["extreme_value_pct"] = top_outliers["extreme_value_pct"].map(
        lambda value: f"{value:.3f}"
    )

    events = int(df["metastasis_event"].sum())
    report = [
        "# BRCA integrated dataset QC report",
        "",
        "## Label definition and limitation",
        "",
        "`metastasis_event` uses cBioPortal PanCanAtlas disease-free survival (DFS): "
        "recurrence or progression, including local recurrence. It is a proxy and must "
        "not be described as strictly distant metastasis.",
        "",
        "## Cohort",
        "",
        f"- Patients: {len(df):,}",
        f"- DFS events: {events:,} ({events / len(df):.1%})",
        f"- Variables excluding patient_id: {len(df.columns) - 1:,}",
        "",
        "## Feature families",
        "",
        *_markdown_table(family_counts),
        "",
        "## Subtype balance",
        "",
        *_markdown_table(balance),
        "",
        "## Missingness",
        "",
        "The complete per-column table is `qc_missingness_by_column.parquet`. "
        "The 30 columns with the most missing values are shown below.",
        "",
        *_markdown_table(top_missing[["column", "family", "missing_n", "missing_pct"]]),
        "",
        "## Basic outlier flags",
        "",
        "Values beyond five interquartile ranges from a feature's quartiles are counted "
        "per patient. These are review flags, not automatic exclusions. The complete table "
        "is `qc_outlier_flags.parquet`.",
        "",
        *_markdown_table(top_outliers),
        "",
    ]
    report_path = tables_dir / "qc_report.md"
    report_path.write_text("\n".join(report))
    print(f"[qc] report -> {report_path}")
    print(f"[qc] figures -> {figures_dir / 'qc_missingness_by_family.png'}, "
          f"{figures_dir / 'qc_subtype_balance.png'}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
