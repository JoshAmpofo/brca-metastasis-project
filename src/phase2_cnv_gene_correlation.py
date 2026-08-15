"""
Correlate flagged CNV regions against expression of genes in the same genomic region.

Inputs:
    - data/results/tables/cnv_differential_results.parquet
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/cnv_expression_correlation.parquet

Must implement:
    - Correlation test per flagged region-gene pair
    - Multiple-testing correction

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
from scipy.stats import pearsonr  # noqa: E402

from io_utils import (  # noqa: E402
    benjamini_hochberg,
    load_config,
    read_parquet,
    resolve_path,
)


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    differential = read_parquet(results_dir / "tables" / "cnv_differential_results.parquet")
    integrated = read_parquet(processed / "brca_integrated_v1.parquet")

    p2 = cfg.get("phase2", {})
    alpha = float(p2.get("fdr_alpha", 0.05))
    top_n = int(p2.get("correlation_top_n", 250))
    significant = differential[differential["q_value"] <= alpha]
    if len(significant):
        candidates = pd.concat(
            [significant, differential.nsmallest(top_n, "q_value")], ignore_index=True
        ).drop_duplicates("feature")
        basis = "FDR-significant plus top-q candidates"
    else:
        candidates = differential.nsmallest(top_n, "q_value").copy()
        basis = "top-q exploratory fallback (no FDR-significant CNVs)"

    rows = []
    for row in candidates.itertuples(index=False):
        expression_feature = f"expr_{row.region}"
        if expression_feature not in integrated.columns:
            continue
        x = integrated[row.feature].to_numpy(dtype="float64")
        y = integrated[expression_feature].to_numpy(dtype="float64")
        valid = np.isfinite(x) & np.isfinite(y)
        if valid.sum() < 10 or np.nanstd(x[valid]) == 0 or np.nanstd(y[valid]) == 0:
            continue
        test = pearsonr(x[valid], y[valid])
        rows.append({
            "region": row.region,
            "cnv_feature": row.feature,
            "expression_feature": expression_feature,
            "correlation": float(test.statistic),
            "p_value": float(test.pvalue),
            "n": int(valid.sum()),
            "cnv_q_value": float(row.q_value),
            "cnv_mean_difference": float(row.mean_difference),
            "selection_basis": basis,
        })

    columns = [
        "region", "cnv_feature", "expression_feature", "correlation", "p_value",
        "q_value", "n", "cnv_q_value", "cnv_mean_difference", "selection_basis",
    ]
    result = pd.DataFrame(rows)
    if result.empty:
        result = pd.DataFrame(columns=columns)
    else:
        result["q_value"] = benjamini_hochberg(result["p_value"])
        result = result[columns].sort_values(["q_value", "p_value"]).reset_index(drop=True)

    tables = results_dir / "tables"
    figures = results_dir / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    out = tables / "cnv_expression_correlation.parquet"
    result.to_parquet(out, index=False)

    if not result.empty:
        top = result.nsmallest(20, "q_value").sort_values("correlation")
        fig, ax = plt.subplots(figsize=(9, 7))
        colors = np.where(top["correlation"] >= 0, "#dc2626", "#2563eb")
        ax.barh(top["region"], top["correlation"], color=colors)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_xlabel("Pearson correlation (CNV vs expression)")
        ax.set_title("CNV-expression concordance among top CNV candidates")
        fig.tight_layout()
        fig.savefig(figures / "phase2_cnv_expression_correlation_top20.png", dpi=200)
        plt.close(fig)

    significant_correlations = int((result["q_value"] <= alpha).sum()) if len(result) else 0
    print(f"[phase2 correlation] tested {len(result):,} matched genes; "
          f"{significant_correlations:,} at FDR <= {alpha}")
    print(f"[phase2 correlation] candidate policy: {basis}")
    print(f"[phase2 correlation] results -> {out}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
