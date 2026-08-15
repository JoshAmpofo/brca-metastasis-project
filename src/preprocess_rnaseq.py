"""
Normalize raw RNA-Seq counts into log2(CPM+1) expression features.

Inputs:
    - data/raw/rnaseq/ (STAR counts matrix)

Outputs:
    - data/processed/rnaseq_features.parquet  (patient_id + expr_* columns, float32)

Must implement:
    - CPM normalization
    - log2(x+1) transform
    - Low-count / near-zero-variance gene filtering before writing

Hardware constraint: load with dtype='float32' from the start, not float64-then-downcast

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.

Implementation notes
--------------------
GDC ships one `augmented_star_gene_counts.tsv` per aliquot rather than a single matrix, so
this assembles the matrix itself. Each file carries a `# gene-model: GENCODE v36` comment
and four leading summary rows (`N_unmapped`, `N_multimapping`, `N_noFeature`,
`N_ambiguous`) that are alignment QC, not genes -- counting them into the library size
would deflate every CPM value, so they are dropped before normalization.

The `unstranded` column is used: it is the column GDC's own downstream products are built
from for these libraries.

Filtering happens in two passes, ordered cheapest-first: drop genes expressed in fewer
than MIN_EXPRESSED_FRACTION of samples, then keep the top-variance tail. Both run before
the parquet write, so the file on disk is already the reduced feature space (the spec's
"first size-reduction pass").

The acquisition manifest is restricted to Primary Tumor samples; matched-normal RNA-Seq
files are intentionally excluded.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import gc  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import hardware_guard  # noqa: E402
from io_utils import (  # noqa: E402
    load_config,
    resolve_path,
    truncate_barcode,
    write_parquet,
)

# STAR summary rows that precede the real gene rows in every GDC counts file.
STAR_SUMMARY_ROWS = ("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")

# A gene must be expressed (count > 0) in at least this fraction of samples to be kept.
MIN_EXPRESSED_FRACTION = 0.20

# Keep the most variable genes; the rest carry little discriminative signal downstream.
TOP_N_VARIABLE = 8000


def _load_manifest(raw_dir):
    manifest_path = raw_dir / "_manifest.parquet"
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"{manifest_path} missing. Run: python src/utils/gdc_client.py --fetch"
        )
    man = pd.read_parquet(manifest_path)
    if "sample_type" in man and not man["sample_type"].eq("Primary Tumor").all():
        raise ValueError("RNA-Seq manifest contains non-Primary-Tumor files; reacquire before preprocessing")
    man = man[man["local_path"].notna()].copy()
    man["patient_id"] = man["submitter_id"].map(truncate_barcode)
    man = man[man["patient_id"].notna()]
    # One file per patient; replicates would otherwise become duplicate columns.
    return man.drop_duplicates(subset="patient_id", keep="first")


def _read_counts(manifest):
    """Assemble a genes x patients count matrix, one file at a time.

    Builds a dict of Series and concatenates once at the end; growing a DataFrame
    column-by-column would reallocate on every insert.
    """
    series = {}
    total = len(manifest)

    for i, row in enumerate(manifest.itertuples(index=False), start=1):
        df = pd.read_csv(
            row.local_path,
            sep="\t",
            comment="#",
            usecols=["gene_id", "gene_name", "gene_type", "unstranded"],
            dtype={"gene_id": "str", "gene_name": "str", "gene_type": "str",
                   "unstranded": "float32"},
        )
        df = df[~df["gene_id"].isin(STAR_SUMMARY_ROWS)]
        df = df[df["gene_type"] == "protein_coding"]
        # Duplicate symbols exist in GENCODE; sum their counts so one symbol = one row.
        series[row.patient_id] = df.groupby("gene_name", observed=True)["unstranded"].sum()

        if i % 100 == 0 or i == total:
            print(f"[rnaseq] read {i}/{total} count files")

    matrix = pd.DataFrame(series, dtype="float32")
    del series
    gc.collect()
    print(f"[rnaseq] raw matrix: {matrix.shape[0]:,} genes x {matrix.shape[1]:,} patients")
    return matrix


def _cpm_log2(matrix):
    """CPM-normalize per sample, then log2(x+1). Stays float32 throughout."""
    lib_size = matrix.sum(axis=0)
    zero_lib = int((lib_size == 0).sum())
    if zero_lib:
        print(f"[rnaseq] dropping {zero_lib} samples with zero library size")
        matrix = matrix.loc[:, lib_size > 0]
        lib_size = lib_size[lib_size > 0]

    print(f"[rnaseq] median library size: {lib_size.median():,.0f} reads")
    cpm = matrix.div(lib_size, axis=1) * 1e6
    logged = np.log2(cpm + 1).astype("float32")
    del cpm
    gc.collect()
    return logged


def _filter_genes(logged, raw_counts):
    """Two-pass size reduction: presence filter, then top-variance selection."""
    n_samples = raw_counts.shape[1]
    expressed = (raw_counts > 0).sum(axis=1) / n_samples
    keep = expressed >= MIN_EXPRESSED_FRACTION
    print(f"[rnaseq] presence filter (>={MIN_EXPRESSED_FRACTION:.0%} of samples): "
          f"{int(keep.sum()):,} of {len(keep):,} genes kept")
    logged = logged.loc[keep.reindex(logged.index, fill_value=False)]

    variances = logged.var(axis=1)
    # Guard against a degenerate smoke run with fewer genes than the cap.
    n_keep = min(TOP_N_VARIABLE, len(variances))
    top = variances.nlargest(n_keep).index
    logged = logged.loc[top]
    print(f"[rnaseq] variance filter: kept top {n_keep:,} most variable genes "
          f"(min var {variances[top].min():.4f})")
    return logged


def main():
    cfg = load_config()
    hardware_guard.report(
        "preprocess_rnaseq: assemble + CPM-normalize ~1100 Primary Tumor STAR files",
        est_ram_gb={"tier1_4gb": 3, "tier2_16gb": 5},
        est_minutes={"tier1_4gb": 15, "tier2_16gb": 6},
        cfg=cfg,
    )

    raw_dir = resolve_path(cfg["paths"]["raw_dir"]) / "rnaseq"
    manifest = _load_manifest(raw_dir)
    print(f"[rnaseq] {len(manifest)} files / patients")

    counts = _read_counts(manifest)
    logged = _cpm_log2(counts)
    logged = _filter_genes(logged, counts)

    del counts
    gc.collect()

    # genes x patients -> patients x genes, the modeling orientation.
    wide = logged.T
    del logged
    gc.collect()

    wide.columns = [f"expr_{c}" for c in wide.columns]
    wide.index.name = "patient_id"
    wide = wide.reset_index()

    print(f"[rnaseq] final: {wide.shape[0]} patients x {wide.shape[1] - 1} genes")
    out = resolve_path(cfg["paths"]["processed_dir"]) / "rnaseq_features.parquet"
    write_parquet(wide, out)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
