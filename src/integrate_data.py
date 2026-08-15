"""
Merge all processed data types into the single canonical integrated table.

Inputs:
    - data/processed/cnv_features.parquet
    - data/processed/rnaseq_features.parquet
    - data/processed/clinical_features.parquet
    - data/processed/proteomics_features.parquet

Outputs:
    - data/processed/brca_integrated_v1.parquet  (full schema per Build Spec Section 3)

Must implement:
    - Inner-join on patient_id by default
    - Log a report of which patients were dropped and from which data type — needed for the manuscript's cohort-selection paragraph

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

from pathlib import Path  # noqa: E402

import pandas as pd  # noqa: E402

from io_utils import (  # noqa: E402
    assert_required_columns,
    load_config,
    read_parquet,
    resolve_path,
    write_parquet,
)


SOURCES = {
    "cnv": "cnv_features.parquet",
    "rnaseq": "rnaseq_features.parquet",
    "clinical": "clinical_features.parquet",
    "proteomics": "proteomics_features.parquet",
}

CLINICAL_REQUIRED = [
    "patient_id",
    "ER_status",
    "PR_status",
    "HER2_status",
    "PAM50",
    "TNBC_flag",
    "metastasis_event",
    "time_to_event",
]


def _load_source(processed: Path, name: str, filename: str) -> pd.DataFrame:
    df = read_parquet(processed / filename)
    assert_required_columns(df, ["patient_id"])
    if df["patient_id"].isna().any():
        raise ValueError(f"{filename}: patient_id contains missing values")
    if df["patient_id"].duplicated().any():
        examples = df.loc[df["patient_id"].duplicated(), "patient_id"].head().tolist()
        raise ValueError(f"{filename}: duplicate patient_id values (e.g. {examples})")

    expected_prefix = {"cnv": "cnv_", "rnaseq": "expr_", "proteomics": "prot_"}.get(name)
    if expected_prefix and not any(c.startswith(expected_prefix) for c in df.columns):
        raise ValueError(f"{filename}: no {expected_prefix} feature columns found")
    return df


def _write_cohort_report(
    frames: dict[str, pd.DataFrame],
    omics_ids: set[str],
    labeled_ids: set[str],
    final_ids: list[str],
    path: Path,
) -> None:
    universe = set().union(*(set(df["patient_id"]) for df in frames.values()))
    lines = [
        "# BRCA cohort integration report",
        "",
        "All four assays were inner-joined on the TCGA participant barcode. Patients "
        "without a usable DFS label/time were then excluded from the modeling table.",
        "",
        "| Stage/source | Patients | Missing from union |",
        "|---|---:|---:|",
    ]
    for name, df in frames.items():
        ids = set(df["patient_id"])
        lines.append(f"| {name} available | {len(ids):,} | {len(universe - ids):,} |")
    lines.extend(
        [
            f"| Four-assay intersection | {len(omics_ids):,} | {len(universe - omics_ids):,} |",
            f"| Clinical rows with usable DFS label/time | {len(labeled_ids):,} | "
            f"{len(universe - labeled_ids):,} |",
            f"| Final modeling cohort | {len(final_ids):,} | {len(universe - set(final_ids)):,} |",
            "",
            "## Drop reasons",
            "",
        ]
    )
    for name, df in frames.items():
        missing = sorted(universe - set(df["patient_id"]))
        preview = ", ".join(missing[:12]) if missing else "None"
        suffix = f" (and {len(missing) - 12:,} more)" if len(missing) > 12 else ""
        lines.append(f"- Missing {name}: {len(missing):,}. Examples: {preview}{suffix}")
    unlabeled = sorted(omics_ids - labeled_ids)
    preview = ", ".join(unlabeled[:12]) if unlabeled else "None"
    suffix = f" (and {len(unlabeled) - 12:,} more)" if len(unlabeled) > 12 else ""
    lines.append(f"- Four-assay patients excluded for unusable DFS label/time: "
                 f"{len(unlabeled):,}. Examples: {preview}{suffix}")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    print(f"[integrate] cohort report -> {path}")


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results = resolve_path(cfg["paths"]["results_dir"])

    frames = {
        name: _load_source(processed, name, filename)
        for name, filename in SOURCES.items()
    }
    assert_required_columns(frames["clinical"], CLINICAL_REQUIRED)

    omics_ids = set.intersection(*(set(df["patient_id"]) for df in frames.values()))
    clinical = frames["clinical"]
    usable_label = (
        clinical["metastasis_event"].isin([0, 1])
        & clinical["time_to_event"].notna()
        & (clinical["time_to_event"] >= 0)
    )
    labeled_ids = set(clinical.loc[usable_label, "patient_id"])
    final_ids = sorted(omics_ids & labeled_ids)
    if not final_ids:
        raise ValueError(
            "The four-assay intersection contains no patients with a usable DFS label/time. "
            "Check the acquisition manifests and clinical mapping."
        )

    print("[integrate] source cohort sizes: " + ", ".join(
        f"{name}={len(df):,}" for name, df in frames.items()
    ))
    print(f"[integrate] four-assay intersection={len(omics_ids):,}; "
          f"final labeled cohort={len(final_ids):,}")

    # Restrict before concatenation to keep peak memory bounded. patient_id is inserted once.
    blocks = []
    for name in ("cnv", "rnaseq", "proteomics", "clinical"):
        block = frames[name].set_index("patient_id").loc[final_ids]
        if name != "clinical":
            block = block[[c for c in block.columns if c.startswith(
                {"cnv": "cnv_", "rnaseq": "expr_", "proteomics": "prot_"}[name]
            )]]
        blocks.append(block)

    integrated = pd.concat(blocks, axis=1).reset_index()
    if integrated.columns.duplicated().any():
        dupes = integrated.columns[integrated.columns.duplicated()].tolist()
        raise ValueError(f"Duplicate columns after integration: {dupes[:10]}")

    out = processed / "brca_integrated_v1.parquet"
    write_parquet(integrated, out)

    report = results / "tables" / "cohort_integration_report.md"
    _write_cohort_report(frames, omics_ids, labeled_ids, final_ids, report)

    events = int(integrated["metastasis_event"].sum())
    print(f"[integrate] final: {len(integrated):,} patients x "
          f"{len(integrated.columns) - 1:,} variables; {events:,} DFS events")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
