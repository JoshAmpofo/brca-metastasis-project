"""Regenerate publication figures from saved analysis artifacts without retraining."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "results"
TABLES = RESULTS / "tables"
SOURCE_FIGURES = RESULTS / "figures"
MODELS = ROOT / "models"
OUTPUT = SOURCE_FIGURES / "manuscript"
PUBLICATION_DPI = 300


def _require(paths: list[Path]) -> None:
    missing = [str(path.relative_to(ROOT)) for path in paths if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Required saved artifacts are missing; run Phases 2 and 3 first: "
            + ", ".join(missing)
        )


def _save(fig: plt.Figure, stem: str) -> list[str]:
    """Write both review-friendly PNG and publication-friendly vector PDF."""
    OUTPUT.mkdir(parents=True, exist_ok=True)
    outputs = []
    for suffix in ("png", "pdf"):
        path = OUTPUT / f"{stem}.{suffix}"
        fig.savefig(path, dpi=PUBLICATION_DPI, bbox_inches="tight", facecolor="white")
        outputs.append(str(path.relative_to(ROOT)))
    plt.close(fig)
    return outputs


def _barh(
    labels: pd.Series,
    values: pd.Series,
    *,
    xlabel: str,
    title: str,
    colors: np.ndarray | str,
    stem: str,
    zero_line: bool = False,
) -> list[str]:
    fig, ax = plt.subplots(figsize=(7.2, 6.5))
    ax.barh(labels, values, color=colors)
    if zero_line:
        ax.axvline(0, color="#111827", linewidth=0.8)
    ax.set_xlabel(xlabel)
    ax.set_title(title, loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#e5e7eb", linewidth=0.7)
    ax.set_axisbelow(True)
    fig.tight_layout()
    return _save(fig, stem)


def _cnv_frequency() -> list[str]:
    data = pd.read_parquet(TABLES / "cnv_differential_results.parquet")
    top = data.dropna(subset=["q_value"]).nsmallest(25, "q_value")
    top = top.sort_values("gain_frequency_difference")
    return _barh(
        top["region"],
        top["gain_frequency_difference"],
        xlabel="Gain-frequency difference (DFS event - no event)",
        title="CNV gain-frequency differences among top-ranked genes",
        colors=np.where(top["gain_frequency_difference"] >= 0, "#c2410c", "#2563eb"),
        stem="figure_01_cnv_gain_frequency",
        zero_line=True,
    )


def _subtype_comparison() -> list[str]:
    data = pd.read_parquet(TABLES / "cnv_differential_by_subtype.parquet")
    tested = data.loc[data["status"].eq("tested")].dropna(subset=["q_value"])
    genes: list[str] = []
    for _, group in tested.groupby("subtype", observed=True):
        genes.extend(group.nsmallest(8, "q_value")["region"].tolist())
    genes = list(dict.fromkeys(genes))
    matrix = tested.loc[tested["region"].isin(genes)].pivot_table(
        index="region", columns="subtype", values="mean_difference", aggfunc="first"
    )
    if matrix.empty:
        raise ValueError("No tested subtype results are available for the heatmap")

    limit = float(np.nanmax(np.abs(matrix.to_numpy()))) or 1.0
    fig, ax = plt.subplots(figsize=(7.2, max(5.0, 0.22 * len(matrix))))
    image = ax.imshow(matrix, aspect="auto", cmap="coolwarm", vmin=-limit, vmax=limit)
    ax.set_xticks(range(len(matrix.columns)), matrix.columns, rotation=25, ha="right")
    ax.set_yticks(range(len(matrix.index)), matrix.index)
    ax.set_title("Subtype-stratified CNV effect estimates", loc="left", fontweight="bold")
    ax.set_xlabel("Exploratory subgroup")
    ax.set_ylabel("Gene")
    fig.colorbar(image, ax=ax, shrink=0.7, label="Mean CNV difference")
    fig.tight_layout()
    return _save(fig, "figure_02_subtype_cnv_comparison")


def _cnv_expression() -> list[str]:
    data = pd.read_parquet(TABLES / "cnv_expression_correlation.parquet")
    top = data.dropna(subset=["q_value"]).nsmallest(20, "q_value").sort_values("correlation")
    return _barh(
        top["region"],
        top["correlation"],
        xlabel="Pearson correlation (CNV vs expression)",
        title="Exploratory CNV-expression concordance",
        colors=np.where(top["correlation"] >= 0, "#c2410c", "#2563eb"),
        stem="figure_03_cnv_expression_concordance",
        zero_line=True,
    )


def _feature_selection() -> list[str]:
    data = pd.read_parquet(TABLES / "feature_selection_ranking.parquet")
    top = data.nsmallest(25, "overall_rank").sort_values("overall_rank", ascending=False)
    palette = {"cnv": "#7c3aed", "expr": "#059669", "prot": "#d97706"}
    colors = top["family"].map(palette).fillna("#64748b").to_numpy()
    return _barh(
        top["feature"],
        top["overall_rank"],
        xlabel="Overall rank (lower is better)",
        title="Training-only multimodal feature selection",
        colors=colors,
        stem="figure_04_feature_selection",
    )


def _shap_importance() -> list[str]:
    data = pd.read_parquet(TABLES / "shap_feature_importance.parquet")
    top = data.nlargest(20, "mean_abs_shap").sort_values("mean_abs_shap")
    return _barh(
        top["feature"],
        top["mean_abs_shap"],
        xlabel="Mean absolute SHAP value",
        title="Global held-out classifier feature importance",
        colors="#0f766e",
        stem="figure_06_shap_importance",
    )


def _republish(source_name: str, stem: str) -> list[str]:
    """Re-emit a saved evaluation figure; this intentionally performs no model fitting."""
    image = mpimg.imread(SOURCE_FIGURES / source_name)
    height, width = image.shape[:2]
    fig = plt.figure(figsize=(width / PUBLICATION_DPI, height / PUBLICATION_DPI))
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(image)
    ax.axis("off")
    return _save(fig, stem)


def main() -> None:
    required = [
        TABLES / "cnv_differential_results.parquet",
        TABLES / "cnv_differential_by_subtype.parquet",
        TABLES / "cnv_expression_correlation.parquet",
        TABLES / "feature_selection_ranking.parquet",
        TABLES / "shap_feature_importance.parquet",
        SOURCE_FIGURES / "phase3_classifier_roc_heldout.png",
        SOURCE_FIGURES / "phase3_km_cnv_burden.png",
        SOURCE_FIGURES / "phase3_km_pam50.png",
        MODELS / "metrics.json",
    ]
    _require(required)
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9})

    figures: dict[str, list[str]] = {}
    figures["cnv_gain_frequency"] = _cnv_frequency()
    figures["subtype_cnv_comparison"] = _subtype_comparison()
    figures["cnv_expression_concordance"] = _cnv_expression()
    figures["feature_selection"] = _feature_selection()
    figures["held_out_roc"] = _republish(
        "phase3_classifier_roc_heldout.png", "figure_05_held_out_roc"
    )
    figures["shap_importance"] = _shap_importance()
    figures["km_cnv_burden"] = _republish(
        "phase3_km_cnv_burden.png", "figure_07_km_cnv_burden"
    )
    figures["km_pam50"] = _republish("phase3_km_pam50.png", "figure_08_km_pam50")

    metrics = json.loads((MODELS / "metrics.json").read_text())
    manifest = {
        "figure_count": len(figures),
        "formats": ["png", "pdf"],
        "publication_dpi": PUBLICATION_DPI,
        "generation_policy": "saved artifacts only; no fitting or retraining",
        "outcome_definition": "disease-free-survival recurrence/progression proxy, not distant metastasis",
        "limitations": [
            "No CNV feature met FDR <= 0.05 for outcome association.",
            "Subtype and CNV-expression panels are exploratory.",
            "Held-out classifier performance does not support clinical use.",
        ],
        "held_out_auc_roc": metrics.get("held_out_auc_roc"),
        "held_out_cox_concordance_index": metrics.get("concordance_index"),
        "figures": figures,
    }
    manifest_path = OUTPUT / "figure_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"[phase5] generated {len(figures)} figures in PNG and PDF format")
    print(f"[phase5] manifest -> {manifest_path}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
