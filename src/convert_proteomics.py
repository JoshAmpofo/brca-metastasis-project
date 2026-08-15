"""
Convert the raw cBioPortal RPPA export into a patient x antibody matrix.

Inputs:
    - data/raw/proteomics/data_rppa.txt

Outputs:
    - data/processed/proteomics_raw_matrix.parquet

Must implement:
    - Antibody-to-column mapping
    - Patient barcode reconciliation to patient_id format

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.

Implementation notes
--------------------
The real file is ANTIBODIES AS ROWS (198) x SAMPLES AS COLUMNS (876) -- transposed
relative to every other table in this pipeline -- so it is transposed here.

Two format details verified against the real file:

  1. Row IDs are `GENE|ANTIBODY` (e.g. `YWHAE|14-3-3_epsilon`). The antibody half is the
     unique identifier; the gene half repeats across phospho-variants
     (`EIF4EBP1|4E-BP1`, `..._pS65`, `..._pT37T46` are three distinct measurements of the
     same gene). Keying on the gene would silently collapse them, so the antibody half
     becomes the column name.

  2. Column headers are SAMPLE barcodes with a vial suffix (`TCGA-EW-A2FR-01`), not
     patient barcodes. Without truncating to `TCGA-EW-A2FR` the join against every other
     assay finds zero matches -- this is the barcode reconciliation the spec calls for.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import pandas as pd  # noqa: E402

from io_utils import load_config, resolve_path, truncate_barcode, write_parquet  # noqa: E402

ID_COLUMN = "Composite.Element.REF"


def main():
    cfg = load_config()
    src = resolve_path(cfg["paths"]["raw_dir"]) / "proteomics" / "data_rppa.txt"
    if not src.exists():
        raise FileNotFoundError(
            f"{src} missing. Run: python src/utils/gdc_client.py --fetch"
        )

    raw = pd.read_csv(src, sep="\t")
    print(f"[prot] raw file: {raw.shape[0]} antibodies x {raw.shape[1] - 1} samples")

    # `GENE|ANTIBODY` -> antibody, which is the unique measurement identifier.
    ids = raw[ID_COLUMN].astype("string")
    antibodies = ids.str.split("|").str[-1].str.strip()
    dupes = int(antibodies.duplicated().sum())
    if dupes:
        print(f"[prot] {dupes} duplicate antibody names; suffixing to keep them distinct")
        antibodies = antibodies.where(
            ~antibodies.duplicated(keep=False),
            antibodies + "_" + ids.str.split("|").str[0],
        )

    matrix = raw.drop(columns=[ID_COLUMN])
    matrix.index = antibodies
    matrix = matrix.apply(pd.to_numeric, errors="coerce").astype("float32")

    # antibodies x samples -> samples x antibodies
    wide = matrix.T
    wide.index.name = "sample_barcode"
    wide = wide.reset_index()

    wide["patient_id"] = wide["sample_barcode"].map(truncate_barcode)
    unparsed = int(wide["patient_id"].isna().sum())
    if unparsed:
        print(f"[prot] dropping {unparsed} columns with unparseable barcodes")
        wide = wide[wide["patient_id"].notna()]

    # A patient with several RPPA samples gets the mean; the alternative (keeping the
    # first) discards real replicate measurements for no benefit.
    n_before = len(wide)
    value_cols = [c for c in wide.columns if c not in ("sample_barcode", "patient_id")]
    wide = wide.groupby("patient_id", as_index=False)[value_cols].mean()
    if len(wide) != n_before:
        print(f"[prot] collapsed {n_before} samples -> {len(wide)} patients (replicate mean)")

    print(f"[prot] converted: {wide.shape[0]} patients x {len(value_cols)} antibodies")
    out = resolve_path(cfg["paths"]["processed_dir"]) / "proteomics_raw_matrix.parquet"
    write_parquet(wide, out)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
