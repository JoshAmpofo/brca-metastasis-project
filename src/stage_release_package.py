"""
ADVANCED-BUILDER ONLY. Package the integrated dataset for Path A distribution to students.

Inputs:
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - The release-ready parquet file
    - RELEASE_README.md
    - SHA-256 checksum file

Must implement:
    - Checksum generation
    - Auto-written README describing column provenance and cohort size

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
from __future__ import annotations

import hashlib
import os
import shutil
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from io_utils import load_config, resolve_path  # noqa: E402

CHUNK = 1 << 20


def _sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    cfg = load_config()
    source = resolve_path(cfg["paths"]["processed_dir"]) / "brca_integrated_v1.parquet"
    if not source.exists():
        raise FileNotFoundError(f"{source} missing. Run python src/integrate_data.py first.")

    release_dir = resolve_path(cfg["paths"]["results_dir"]) / "release"
    release_dir.mkdir(parents=True, exist_ok=True)
    artifact = release_dir / source.name
    shutil.copy2(source, artifact)

    digest = _sha256(artifact)
    checksum = release_dir / f"{artifact.name}.sha256"
    checksum.write_text(f"{digest}  {artifact.name}\n")

    df = pd.read_parquet(artifact)
    family_counts = {
        "CNV": sum(c.startswith("cnv_") for c in df.columns),
        "RNA-Seq": sum(c.startswith("expr_") for c in df.columns),
        "Proteomics": sum(c.startswith("prot_") for c in df.columns),
    }
    events = int(df["metastasis_event"].sum())
    readme = release_dir / "RELEASE_README.md"
    readme.write_text(
        "# BRCA integrated dataset release\n\n"
        f"- Cohort: {len(df):,} patients\n"
        f"- DFS events: {events:,} ({events / len(df):.1%})\n"
        f"- Features: {family_counts['CNV']:,} CNV, {family_counts['RNA-Seq']:,} RNA-Seq, "
        f"{family_counts['Proteomics']:,} RPPA\n"
        f"- SHA-256: `{digest}`\n\n"
        "## Provenance\n\n"
        "- CNV: GDC TCGA-BRCA Masked Copy Number Segments mapped to GENCODE v36 genes.\n"
        "- RNA-Seq: GDC TCGA-BRCA STAR counts transformed to log2(CPM+1).\n"
        "- Proteomics: cBioPortal PanCanAtlas RPPA, median-centered per antibody.\n"
        "- Receptors: cBioPortal legacy TCGA-BRCA ER/PR/HER2 IHC fields.\n"
        "- PAM50 and outcome: cBioPortal PanCanAtlas.\n\n"
        "## Outcome limitation\n\n"
        "`metastasis_event` is a disease-free survival (DFS) proxy: recurrence or "
        "progression, including local recurrence. It is not a strict distant-metastasis label.\n"
    )
    print(f"[release] artifact -> {artifact}")
    print(f"[release] checksum -> {checksum}")
    print(f"[release] README -> {readme}")


if __name__ == "__main__":
    main()
