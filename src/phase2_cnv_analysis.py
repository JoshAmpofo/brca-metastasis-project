"""
Differential CNV analysis: metastasis-positive vs. -negative, across the full cohort.

Inputs:
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/cnv_differential_results.parquet (region, statistic, p-value, q-value)
    - frequency plots in data/results/figures/

Must implement:
    - Per-region differential test (e.g. Fisher's exact or Mann-Whitney)
    - Benjamini-Hochberg FDR correction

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
from scipy.stats import mannwhitneyu  # noqa: E402

from io_utils import (  # noqa: E402
    assert_required_columns,
    benjamini_hochberg,
    load_config,
    read_parquet,
    resolve_path,
)


def _frequency(values: np.ndarray, predicate) -> np.ndarray:
    valid = np.isfinite(values)
    denominator = valid.sum(axis=0)
    numerator = (predicate(values) & valid).sum(axis=0)
    return np.divide(
        numerator, denominator, out=np.full(values.shape[1], np.nan), where=denominator > 0
    )


def analyze_cnv(df: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Vectorized continuous CNV differential analysis for one cohort/subgroup."""
    assert_required_columns(df, ["metastasis_event"])
    columns = [c for c in df.columns if c.startswith("cnv_")]
    if not columns:
        raise ValueError("No cnv_ columns in the integrated table")

    y = df["metastasis_event"].to_numpy(dtype="int8")
    values = df[columns].to_numpy(dtype="float32", copy=False)
    positive = values[y == 1]
    negative = values[y == 0]
    if len(positive) < 2 or len(negative) < 2:
        raise ValueError("CNV analysis requires at least two patients in each outcome class")

    valid = (np.isfinite(positive).sum(axis=0) >= 2) & (
        np.isfinite(negative).sum(axis=0) >= 2
    )
    statistic = np.full(len(columns), np.nan)
    p_value = np.full(len(columns), np.nan)
    if valid.any():
        test = mannwhitneyu(
            positive[:, valid], negative[:, valid], alternative="two-sided",
            axis=0, nan_policy="omit", method="asymptotic",
        )
        statistic[valid] = test.statistic
        p_value[valid] = test.pvalue

    p2 = cfg.get("phase2", {})
    gain = float(p2.get("gain_threshold", 0.3))
    loss = float(p2.get("loss_threshold", -0.3))
    result = pd.DataFrame({
        "feature": columns,
        "region": [c.removeprefix("cnv_") for c in columns],
        "statistic": statistic,
        "p_value": p_value,
        "q_value": benjamini_hochberg(p_value),
        "mean_difference": np.nanmean(positive, axis=0) - np.nanmean(negative, axis=0),
        "median_difference": np.nanmedian(positive, axis=0) - np.nanmedian(negative, axis=0),
        "gain_frequency_event": _frequency(positive, lambda x: x > gain),
        "gain_frequency_nonevent": _frequency(negative, lambda x: x > gain),
        "loss_frequency_event": _frequency(positive, lambda x: x < loss),
        "loss_frequency_nonevent": _frequency(negative, lambda x: x < loss),
        "n_event": len(positive),
        "n_nonevent": len(negative),
    })
    result["gain_frequency_difference"] = (
        result["gain_frequency_event"] - result["gain_frequency_nonevent"]
    )
    result["loss_frequency_difference"] = (
        result["loss_frequency_event"] - result["loss_frequency_nonevent"]
    )
    return result.sort_values(["q_value", "p_value"], na_position="last").reset_index(drop=True)


def _plot_results(result: pd.DataFrame, figures_dir) -> None:
    figures_dir.mkdir(parents=True, exist_ok=True)
    top = result.dropna(subset=["q_value"]).nsmallest(25, "q_value").sort_values(
        "mean_difference"
    )
    if top.empty:
        return

    fig, ax = plt.subplots(figsize=(9, 8))
    colors = np.where(top["mean_difference"] >= 0, "#dc2626", "#2563eb")
    ax.barh(top["region"], top["mean_difference"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Mean CNV difference (DFS event - no event)")
    ax.set_title("Top differential CNV genes")
    fig.tight_layout()
    fig.savefig(figures_dir / "phase2_cnv_differential_top25.png", dpi=200)
    plt.close(fig)

    freq = top.sort_values("gain_frequency_difference")
    fig, ax = plt.subplots(figsize=(9, 8))
    ax.barh(freq["region"], freq["gain_frequency_difference"], color="#7c3aed")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Gain-frequency difference (DFS event - no event)")
    ax.set_title("CNV gain frequency among top differential genes")
    fig.tight_layout()
    fig.savefig(figures_dir / "phase2_cnv_gain_frequency_top25.png", dpi=200)
    plt.close(fig)


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    df = read_parquet(processed / "brca_integrated_v1.parquet")
    result = analyze_cnv(df, cfg)

    tables = results_dir / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    out = tables / "cnv_differential_results.parquet"
    result.to_parquet(out, index=False)
    _plot_results(result, results_dir / "figures")

    alpha = float(cfg.get("phase2", {}).get("fdr_alpha", 0.05))
    significant = int((result["q_value"] <= alpha).sum())
    print(f"[phase2 cnv] tested {len(result):,} genes; {significant:,} at FDR <= {alpha}")
    print(f"[phase2 cnv] results -> {out}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
