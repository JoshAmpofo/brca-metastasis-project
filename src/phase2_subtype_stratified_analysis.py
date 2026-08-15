"""
Repeat the Phase 2 differential CNV analysis within each molecular subtype.

Inputs:
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/cnv_differential_by_subtype.parquet (adds a subtype column)

Must implement:
    - Stratify by ER+/ER-/HER2+/TNBC
    - Minimum subgroup-size guard — document and enforce the threshold used before testing

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

from io_utils import load_config, read_parquet, resolve_path  # noqa: E402
from phase2_cnv_analysis import analyze_cnv  # noqa: E402


def _subgroups(df: pd.DataFrame) -> dict[str, pd.Series]:
    return {
        "ER_positive": df["ER_status"].eq("Positive"),
        "ER_negative": df["ER_status"].eq("Negative"),
        "HER2_positive": df["HER2_status"].eq("Positive"),
        "TNBC": df["TNBC_flag"].eq(1),
    }


def _plot_heatmap(result: pd.DataFrame, path) -> None:
    tested = result[result["status"] == "tested"].dropna(subset=["q_value"])
    if tested.empty:
        return
    features = []
    for _, part in tested.groupby("subtype", observed=True):
        features.extend(part.nsmallest(10, "q_value")["region"].tolist())
    features = list(dict.fromkeys(features))
    matrix = tested[tested["region"].isin(features)].pivot_table(
        index="region", columns="subtype", values="mean_difference", aggfunc="first"
    )
    fig, ax = plt.subplots(figsize=(8, max(6, len(matrix) * 0.24)))
    sns.heatmap(matrix, center=0, cmap="vlag", ax=ax, cbar_kws={"label": "Mean CNV difference"})
    ax.set_title("Subtype-stratified differential CNV effects")
    ax.set_xlabel("")
    ax.set_ylabel("Gene")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    df = read_parquet(processed / "brca_integrated_v1.parquet")

    # With only 64 events overall, 5 patients per outcome class is the minimum that keeps
    # HER2+ and TNBC analyzable. Results from these thin strata must be treated as exploratory.
    minimum = int(cfg.get("phase2", {}).get("min_subtype_class_size", 5))
    outputs = []
    for subtype, mask in _subgroups(df).items():
        group = df.loc[mask]
        events = int(group["metastasis_event"].sum())
        nonevents = len(group) - events
        print(f"[phase2 subtype] {subtype}: n={len(group)}, events={events}, "
              f"nonevents={nonevents}")
        if min(events, nonevents) < minimum:
            outputs.append(pd.DataFrame([{
                "subtype": subtype,
                "status": "skipped_min_class_size",
                "n_subgroup": len(group),
                "n_event": events,
                "n_nonevent": nonevents,
            }]))
            continue
        result = analyze_cnv(group, cfg)
        result.insert(0, "subtype", subtype)
        result.insert(1, "status", "tested")
        result["n_subgroup"] = len(group)
        outputs.append(result)

    combined = pd.concat(outputs, ignore_index=True, sort=False)
    tables = results_dir / "tables"
    figures = results_dir / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    out = tables / "cnv_differential_by_subtype.parquet"
    combined.to_parquet(out, index=False)
    _plot_heatmap(combined, figures / "phase2_subtype_cnv_heatmap.png")

    tested_subtypes = combined.loc[combined["status"] == "tested", "subtype"].nunique()
    print(f"[phase2 subtype] tested {tested_subtypes}/4 subtypes (minimum class n={minimum})")
    print(f"[phase2 subtype] results -> {out}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
