"""
Select the final modeling feature set from all Phase 2 analyses.

Inputs:
    - Phase 2 analysis outputs
    - data/processed/brca_integrated_v1.parquet
    - config/config.yaml (modeling.feature_cap)

Outputs:
    - data/processed/selected_features.json

Must implement:
    - mRMR ranking
    - LASSO with CV-selected alpha
    - Random Forest importance
    - Rank-average the three methods
    - HARD-ENFORCE feature_cap from config.yaml — must raise, not warn, if exceeded

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import warnings  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.feature_selection import f_classif, mutual_info_classif  # noqa: E402
from sklearn.linear_model import LassoCV  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402
from sklearn.model_selection import train_test_split  # noqa: E402
from sklearn.utils.class_weight import compute_sample_weight  # noqa: E402

import hardware_guard  # noqa: E402
from io_utils import (  # noqa: E402
    load_config,
    read_parquet,
    resolve_path,
    write_json,
)


def _impute_matrix(df: pd.DataFrame, features: list[str]):
    matrix = df[features].to_numpy(dtype="float32", copy=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        medians = np.nanmedian(matrix, axis=0)
    medians = np.where(np.isfinite(medians), medians, 0).astype("float32")
    missing = np.where(~np.isfinite(matrix))
    matrix[missing] = medians[missing[1]]
    variance = matrix.var(axis=0)
    keep = variance > 1e-8
    return matrix[:, keep], np.asarray(features, dtype=object)[keep].tolist()


def _candidate_features(features: list[str], scores: np.ndarray, pool_size: int) -> list[str]:
    """Training-only univariate prefilter with family quotas.

    Outcome-derived full-cohort discovery tables are deliberately not allowed to influence
    the modeling pool; doing so would leak held-out labels into final evaluation.
    """
    order = np.argsort(np.nan_to_num(scores, nan=-np.inf))[::-1]
    forced = []
    quota = max(25, pool_size // 10)
    for prefix in ("cnv_", "expr_", "prot_"):
        indices = [i for i in order if features[i].startswith(prefix)][:quota]
        forced.extend(features[i] for i in indices)

    candidates = list(dict.fromkeys(forced))
    seen = set(candidates)
    for index in order:
        feature = features[index]
        if feature not in seen:
            candidates.append(feature)
            seen.add(feature)
        if len(candidates) >= pool_size:
            break
    return candidates[:pool_size]


def _mrmr_order(matrix: np.ndarray, y: np.ndarray, seed: int) -> tuple[np.ndarray, np.ndarray]:
    relevance = mutual_info_classif(matrix, y, random_state=seed)
    relevance_scaled = relevance / max(float(np.nanmax(relevance)), 1e-12)
    correlation = np.abs(np.corrcoef(matrix, rowvar=False))
    correlation = np.nan_to_num(correlation, nan=0.0, posinf=0.0, neginf=0.0)
    np.fill_diagonal(correlation, 0.0)

    redundancy_sum = np.zeros(matrix.shape[1], dtype="float64")
    available = np.ones(matrix.shape[1], dtype=bool)
    order = np.empty(matrix.shape[1], dtype="int32")
    for position in range(matrix.shape[1]):
        score = relevance_scaled if position == 0 else relevance_scaled - redundancy_sum / position
        score = np.where(available, score, -np.inf)
        chosen = int(np.argmax(score))
        order[position] = chosen
        available[chosen] = False
        redundancy_sum += correlation[chosen]
    return order, relevance


def main():
    cfg = load_config()
    hardware_guard.report(
        "phase2_feature_selection: combined mRMR + LASSO + Random Forest ranking",
        est_ram_gb={"tier1_4gb": 2.5, "tier2_16gb": 4},
        est_minutes={"tier1_4gb": 8, "tier2_16gb": 3},
        cfg=cfg,
    )
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    df = read_parquet(processed / "brca_integrated_v1.parquet")
    features = [c for c in df.columns if c.startswith(("cnv_", "expr_", "prot_"))]
    y = df["metastasis_event"].to_numpy(dtype="int8")
    matrix, features = _impute_matrix(df, features)
    print(f"[phase2 select] usable omics matrix: {matrix.shape[0]:,} x {matrix.shape[1]:,}")

    seed = int(cfg["modeling"]["random_seed"])
    train_index, test_index = train_test_split(
        np.arange(len(df)), test_size=float(cfg["modeling"].get("test_size", 0.20)),
        stratify=y, random_state=seed,
    )
    selection_matrix = matrix[train_index]
    selection_y = y[train_index]
    split_payload = {
        "train_patient_ids": df.iloc[train_index]["patient_id"].tolist(),
        "test_patient_ids": df.iloc[test_index]["patient_id"].tolist(),
        "random_seed": seed,
        "test_size": float(cfg["modeling"].get("test_size", 0.20)),
        "stratified_on": "metastasis_event",
    }
    write_json(split_payload, processed / "model_split.json")
    print(f"[phase2 select] leakage guard: selection uses {len(train_index)} training patients; "
          f"{len(test_index)} held out untouched")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        univariate_score, _ = f_classif(selection_matrix, selection_y)

    p2 = cfg.get("phase2", {})
    pool_size = min(int(p2.get("candidate_pool", 1500)), matrix.shape[1])
    target = int(p2.get("target_features", 200))
    cap = int(cfg["modeling"]["feature_cap"])
    if target > cap:
        raise ValueError(f"phase2.target_features={target} exceeds hard feature cap={cap}")

    candidates = _candidate_features(features, univariate_score, pool_size)
    feature_index = {feature: i for i, feature in enumerate(features)}
    candidate_indices = [feature_index[feature] for feature in candidates]
    candidate_matrix = selection_matrix[:, candidate_indices]
    scaled = StandardScaler().fit_transform(candidate_matrix).astype("float32")
    print(f"[phase2 select] candidate pool: {len(candidates):,}")

    mrmr_order, relevance = _mrmr_order(scaled, selection_y, seed)
    mrmr_rank = np.empty(len(candidates), dtype="float64")
    mrmr_rank[mrmr_order] = np.arange(1, len(candidates) + 1)

    n_jobs = hardware_guard.n_jobs(cfg)
    sample_weight = compute_sample_weight(class_weight="balanced", y=selection_y)
    lasso = LassoCV(cv=int(cfg["modeling"]["cv_folds"]), random_state=seed,
                    n_jobs=n_jobs, max_iter=20000, n_alphas=50)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=FutureWarning)
        lasso.fit(scaled, selection_y, sample_weight=sample_weight)
    lasso_importance = np.abs(lasso.coef_)

    forest = RandomForestClassifier(
        n_estimators=300, max_depth=8, class_weight="balanced_subsample",
        random_state=seed, n_jobs=n_jobs,
    )
    forest.fit(candidate_matrix, selection_y)
    forest_importance = forest.feature_importances_

    ranking = pd.DataFrame({
        "feature": candidates,
        "family": [f.split("_", 1)[0] for f in candidates],
        "mrmr_relevance": relevance,
        "mrmr_rank": mrmr_rank,
        "lasso_importance": lasso_importance,
        "rf_importance": forest_importance,
    })
    ranking["lasso_rank"] = ranking["lasso_importance"].rank(
        ascending=False, method="average"
    )
    ranking["rf_rank"] = ranking["rf_importance"].rank(ascending=False, method="average")
    ranking["combined_rank"] = ranking[["mrmr_rank", "lasso_rank", "rf_rank"]].mean(axis=1)

    # Phase 2 discovery evidence is attached for interpretation only, after ranks are fixed.
    ranking["discovery_cnv_q_value"] = np.nan
    differential_path = results_dir / "tables" / "cnv_differential_results.parquet"
    if differential_path.exists():
        differential = pd.read_parquet(differential_path).set_index("feature")["q_value"]
        ranking["discovery_cnv_q_value"] = ranking["feature"].map(differential)
    ranking["cnv_expression_q_value"] = np.nan
    correlation_path = results_dir / "tables" / "cnv_expression_correlation.parquet"
    if correlation_path.exists():
        correlation = pd.read_parquet(correlation_path)
        evidence = {}
        for row in correlation.itertuples(index=False):
            evidence[row.cnv_feature] = min(evidence.get(row.cnv_feature, 1.0), row.q_value)
            evidence[row.expression_feature] = min(
                evidence.get(row.expression_feature, 1.0), row.q_value
            )
        ranking["cnv_expression_q_value"] = ranking["feature"].map(evidence)
    ranking = ranking.sort_values(["combined_rank", "mrmr_rank", "feature"]).reset_index(drop=True)
    ranking.insert(0, "overall_rank", np.arange(1, len(ranking) + 1))

    n_select = min(target, len(ranking))
    selected = ranking.head(n_select)["feature"].tolist()
    if len(selected) > cap:
        raise AssertionError(f"Selected {len(selected)} features, exceeding cap {cap}")
    if not set(selected).issubset(df.columns):
        raise AssertionError("Selected feature list contains columns absent from integrated table")

    tables = results_dir / "tables"
    figures = results_dir / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    ranking.to_parquet(tables / "feature_selection_ranking.parquet", index=False)
    payload = {
        "features": selected,
        "n_features": len(selected),
        "selection_method": "combined mRMR+LASSO+RF rank",
        "cap": cap,
        "candidate_pool": len(candidates),
        "random_seed": seed,
        "selection_cohort": "training partition only",
        "n_selection_patients": len(train_index),
        "n_held_out_patients": len(test_index),
    }
    out = write_json(payload, processed / "selected_features.json")

    top = ranking.head(30).sort_values("combined_rank", ascending=False)
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.barh(top["feature"], top["combined_rank"], color="#2563eb")
    ax.invert_xaxis()
    ax.set_xlabel("Combined mean rank (lower is better)")
    ax.set_title("Top combined Phase 2 features")
    fig.tight_layout()
    fig.savefig(figures / "phase2_feature_selection_top30.png", dpi=200)
    plt.close(fig)

    families = ranking.head(n_select)["family"].value_counts().to_dict()
    print(f"[phase2 select] selected {len(selected)} features under hard cap {cap}: {families}")
    print(f"[phase2 select] LASSO alpha={lasso.alpha_:.6g}; output -> {out}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
