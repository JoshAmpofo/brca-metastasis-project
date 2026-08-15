"""
Shared I/O helpers: config loading, parquet read/write wrappers, and dtype-downcasting
utilities used across every preprocessing and modeling script.

Inputs:
    - n/a (library module)

Outputs:
    - n/a (library module)

Must implement:
    - read_parquet(path) -> pd.DataFrame
    - write_parquet(df, path) -> None (enforce float32 downcast on numeric columns before writing)
    - downcast_numeric(df) -> pd.DataFrame

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""

from __future__ import annotations

import gc
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

# Feature-column prefixes that the Section 3 data contract requires to be float32.
FEATURE_PREFIXES = ("cnv_", "expr_", "prot_")

# Section 3: missing data is NaN/pd.NA, never a sentinel. Guarded at write time.
SENTINELS = (-999, -999.0)

CATEGORICAL_COLUMNS = ("ER_status", "PR_status", "HER2_status", "PAM50")


def project_root() -> Path:
    """Repo root, resolved from this file rather than the caller's cwd."""
    return Path(__file__).resolve().parents[2]


def load_config(path: str | os.PathLike | None = None) -> dict:
    """Load config/config.yaml — the single source of truth for paths and constants."""
    cfg_path = Path(path) if path else project_root() / "config" / "config.yaml"
    with open(cfg_path) as fh:
        cfg = yaml.safe_load(fh)

    # BRCA_HARDWARE_TIER lets this machine run tier2 without committing a change that
    # would silently raise every student's memory floor above their 4 GB laptop.
    override = os.environ.get("BRCA_HARDWARE_TIER")
    if override:
        cfg.setdefault("hardware", {})["tier"] = override
    return cfg


def resolve_path(relative: str | os.PathLike) -> Path:
    """Resolve a config-relative path against the repo root."""
    p = Path(relative)
    return p if p.is_absolute() else project_root() / p


def display_path(path: str | os.PathLike) -> Path:
    """Prefer a repo-relative display path, while supporting absolute test/config paths."""
    p = Path(path)
    try:
        return p.relative_to(project_root())
    except ValueError:
        return p


def is_feature_column(name: str) -> bool:
    return name.startswith(FEATURE_PREFIXES)


def downcast_numeric(df: pd.DataFrame) -> pd.DataFrame:
    """Cast every cnv_/expr_/prot_ column to float32, and shrink 0/1 flags to int8.

    Returns a new frame; the caller's copy is untouched.
    """
    out = df.copy()
    for col in out.columns:
        if is_feature_column(col) and pd.api.types.is_numeric_dtype(out[col]):
            out[col] = out[col].astype("float32")

    for col in ("metastasis_event", "TNBC_flag"):
        if col in out.columns and out[col].notna().all():
            out[col] = out[col].astype("int8")

    if "time_to_event" in out.columns:
        out["time_to_event"] = out["time_to_event"].astype("float32")
    if "age_at_diagnosis" in out.columns:
        out["age_at_diagnosis"] = out["age_at_diagnosis"].astype("float32")
    return out


def assert_no_sentinels(df: pd.DataFrame) -> None:
    """Fail loudly if a sentinel leaked in — a silent -999 corrupts every downstream model."""
    feature_cols = [c for c in df.columns if is_feature_column(c)]
    if not feature_cols:
        return
    block = df[feature_cols]
    for sentinel in SENTINELS:
        hits = int((block == sentinel).sum().sum())
        if hits:
            offenders = block.columns[(block == sentinel).any()].tolist()[:5]
            raise ValueError(
                f"Found {hits} sentinel {sentinel} values in feature columns "
                f"(e.g. {offenders}). Section 3 requires NaN/pd.NA for missing data."
            )


def assert_required_columns(df: pd.DataFrame, required: list[str]) -> None:
    """Section 6 requires every consumer to assert its contract before proceeding."""
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Data contract violation — missing required columns: {missing}. "
            f"Frame has {len(df.columns)} columns."
        )


def benjamini_hochberg(pvalues) -> np.ndarray:
    """Benjamini-Hochberg adjusted q-values, preserving NaN positions."""
    p = np.asarray(pvalues, dtype="float64")
    q = np.full(p.shape, np.nan, dtype="float64")
    finite = np.isfinite(p)
    values = p[finite]
    if not len(values):
        return q
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.clip(adjusted, 0, 1)
    q[finite] = restored
    return q


def read_parquet(path: str | os.PathLike, columns: list[str] | None = None) -> pd.DataFrame:
    """Read a processed parquet table, with a clear message when the producer never ran."""
    p = resolve_path(path)
    if not p.exists():
        raise FileNotFoundError(
            f"{p} does not exist. Run the script that produces it before this one "
            f"(see run_full_pipeline.sh for the order)."
        )
    return pd.read_parquet(p, columns=columns)


def write_parquet(df: pd.DataFrame, path: str | os.PathLike, index: bool = False) -> Path:
    """Enforce the dtype + no-sentinel contract, then write. Parquet only, never CSV."""
    p = resolve_path(path)
    p.parent.mkdir(parents=True, exist_ok=True)

    out = downcast_numeric(df)
    assert_no_sentinels(out)
    out.to_parquet(p, index=index, compression="snappy")

    # These frames run to several GB; releasing the copy matters on a 4 GB tier.
    del out
    gc.collect()

    size_mb = p.stat().st_size / 1e6
    print(f"[io] wrote {display_path(p)}  "
          f"({len(df):,} rows x {len(df.columns):,} cols, {size_mb:.1f} MB)")
    return p


def write_json(obj, path: str | os.PathLike) -> Path:
    p = resolve_path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w") as fh:
        json.dump(obj, fh, indent=2, default=_json_default)
    print(f"[io] wrote {display_path(p)}")
    return p


def read_json(path: str | os.PathLike):
    p = resolve_path(path)
    if not p.exists():
        raise FileNotFoundError(f"{p} does not exist.")
    with open(p) as fh:
        return json.load(fh)


def _json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    raise TypeError(f"Not JSON serializable: {type(o)}")


def truncate_barcode(barcode: str) -> str | float:
    """TCGA barcode -> patient_id (`TCGA-XX-XXXX`), the universal join key.

    Handles the RPPA/GDC format divergence: both use `-` segments, but RPPA sometimes
    carries a sample/vial suffix (`TCGA-A1-A0SB-01`) that must be dropped before joining.
    """
    if not isinstance(barcode, str):
        return np.nan
    parts = barcode.strip().replace(".", "-").split("-")
    if len(parts) < 3:
        return np.nan
    return "-".join(parts[:3]).upper()


def add_patient_id(df: pd.DataFrame, source_col: str) -> pd.DataFrame:
    """Derive patient_id from a barcode column and drop rows where it can't be parsed."""
    out = df.copy()
    out["patient_id"] = out[source_col].map(truncate_barcode)
    bad = int(out["patient_id"].isna().sum())
    if bad:
        print(f"[io] dropped {bad} rows with unparseable barcodes in '{source_col}'")
    return out[out["patient_id"].notna()]


def dedupe_by_patient(df: pd.DataFrame, how: str = "first") -> pd.DataFrame:
    """One row per patient. TCGA ships replicate samples per participant.

    how='mean' averages numeric replicates; 'first' keeps the first occurrence.
    """
    if "patient_id" not in df.columns:
        raise ValueError("dedupe_by_patient requires a patient_id column")
    dupes = int(df["patient_id"].duplicated().sum())
    if not dupes:
        return df
    print(f"[io] collapsing {dupes} replicate rows by patient_id (how={how})")
    if how == "mean":
        numeric = df.select_dtypes(include=[np.number]).columns.tolist()
        return df.groupby("patient_id", as_index=False)[numeric].mean()
    return df.drop_duplicates(subset="patient_id", keep="first")


def main():
    """Library module — smoke-check the contract helpers when run directly."""
    cfg = load_config()
    print(f"[io_utils] config loaded, hardware tier = {cfg['hardware']['tier']}")
    assert truncate_barcode("TCGA-A1-A0SB-01A-11R-A144-07") == "TCGA-A1-A0SB"
    assert truncate_barcode("TCGA-A1-A0SB") == "TCGA-A1-A0SB"
    assert pd.isna(truncate_barcode("junk"))
    print("[io_utils] barcode truncation OK")


if __name__ == "__main__":
    main()
