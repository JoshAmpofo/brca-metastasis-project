"""
Process raw CNV segment data into per-patient region/gene-level features.

Inputs:
    - data/raw/cnv/ (raw segment file from download_tcga_data.R or GDC manifest)

Outputs:
    - data/processed/cnv_features.parquet  (patient_id + cnv_* columns, float32)

Must implement:
    - Segment-to-gene/region mapping (bedtools intersect or coordinate lookup)
    - Aggregation of overlapping segments per patient
    - Document discretization thresholds used, if any

Hardware constraint: chunk the segment file if >200MB; del + gc.collect() between raw and aggregated stages

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.

Implementation notes
--------------------
Segment->gene mapping uses GENCODE v36 coordinates, pinned to match the gene model that
GDC's own STAR Counts files declare, so `cnv_<gene>` and `expr_<gene>` refer to the same
reference rather than two that quietly disagree. Only protein-coding genes are mapped
(19,932 of 59,427) -- CNV over lncRNA/pseudogene loci adds ~40k columns of noise that the
Phase 2 feature cap would discard anyway.

A gene's value is the length-weighted mean `Segment_Mean` (log2 copy ratio) across every
segment overlapping it. Weighting by overlap matters: an unweighted mean lets a 500 bp
focal segment outvote a 40 Mb arm-level one.

Values stay CONTINUOUS log2 ratios -- no discretization. The Section 3 contract permits
either, and thresholding to -2..2 destroys the magnitude information the tree models and
the CNV-expression correlation in Phase 2 both rely on. Conventional GISTIC-style cutoffs
(+-0.3 for gain/loss) are applied only for the frequency *reporting* in Phase 2, never to
the stored features.

The acquisition manifest is restricted to Primary Tumor samples. Matched-normal segment
files must never be averaged into a tumor patient's CNV profile.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import gc  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import hardware_guard  # noqa: E402
from gdc_client import gene_annotation  # noqa: E402
from io_utils import (  # noqa: E402
    load_config,
    resolve_path,
    truncate_barcode,
    write_parquet,
)

# Segments below this probe count are noise-dominated in the SNP6 arrays TCGA used.
MIN_PROBES = 10

# Reported (not applied to stored features) in Phase 2 frequency tables.
GAIN_THRESHOLD = 0.3
LOSS_THRESHOLD = -0.3


def _load_manifest(raw_cnv_dir):
    """Map each downloaded segment file back to a patient via the fetch manifest.

    The .seg.v2.txt payloads key on GDC_Aliquot, not on a TCGA barcode, so the manifest
    written at fetch time is the only link from file to patient.
    """
    manifest_path = raw_cnv_dir / "_manifest.parquet"
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"{manifest_path} missing. Run: python src/utils/gdc_client.py --fetch"
        )
    man = pd.read_parquet(manifest_path)
    if "sample_type" in man and not man["sample_type"].eq("Primary Tumor").all():
        raise ValueError("CNV manifest contains non-Primary-Tumor files; reacquire before preprocessing")
    man = man[man["local_path"].notna()].copy()
    man["patient_id"] = man["submitter_id"].map(truncate_barcode)
    return man[man["patient_id"].notna()]


def _read_segments(manifest):
    """Concatenate every per-aliquot segment file into one long table.

    Reads file-by-file rather than globbing into one giant frame so peak memory stays
    proportional to the biggest single file, honoring the Tier-1 constraint.
    """
    frames = []
    total = len(manifest)
    for i, row in enumerate(manifest.itertuples(index=False), start=1):
        seg = pd.read_csv(
            row.local_path,
            sep="\t",
            dtype={"Chromosome": "str", "Start": "int64", "End": "int64",
                   "Num_Probes": "float32", "Segment_Mean": "float32"},
            usecols=["Chromosome", "Start", "End", "Num_Probes", "Segment_Mean"],
        )
        seg["patient_id"] = row.patient_id
        frames.append(seg)
        if i % 250 == 0 or i == total:
            print(f"[cnv] read {i}/{total} segment files")

    segments = pd.concat(frames, ignore_index=True)
    del frames
    gc.collect()

    before = len(segments)
    segments = segments[segments["Num_Probes"].fillna(0) >= MIN_PROBES]
    segments = segments[segments["Segment_Mean"].notna()]
    segments["Chromosome"] = segments["Chromosome"].str.replace("chr", "", regex=False)
    print(f"[cnv] {before:,} segments -> {len(segments):,} after "
          f"Num_Probes>={MIN_PROBES} and non-null Segment_Mean")
    return segments


BUCKET = 10_000_000


def _expand_buckets(df, start_col, end_col):
    """Replicate each interval once per 10 Mb bucket it spans, tagged with `_mb`.

    Lets an interval-overlap join be expressed as an equality join on `_mb`, which pandas
    can hash efficiently, instead of a cross join filtered afterward.
    """
    starts = df[start_col].to_numpy() // BUCKET
    ends = df[end_col].to_numpy() // BUCKET
    spans = (ends - starts + 1).astype("int64")

    out = df.loc[df.index.repeat(spans)].copy()
    # Per-row offset 0,1,2,... within each repeated block.
    offsets = np.arange(spans.sum()) - np.repeat(np.cumsum(spans) - spans, spans)
    out["_mb"] = np.repeat(starts, spans) + offsets
    return out


def _map_segments_to_genes(segments, genes):
    """Length-weighted mean log2 ratio per (patient, gene).

    Interval join is done per chromosome with a merge-then-filter: cross-joining all
    segments against all genes genome-wide would be ~10^10 pairs, but per chromosome the
    intermediate stays manageable, and the overlap filter cuts it immediately.
    """
    out_frames = []
    chroms = [c for c in genes["chrom"].unique() if c in set(segments["Chromosome"])]

    for chrom in sorted(chroms, key=lambda c: (len(c), c)):
        seg_c = segments[segments["Chromosome"] == chrom]
        gene_c = genes[genes["chrom"] == chrom]
        if seg_c.empty or gene_c.empty:
            continue

        # Bucket by 10 Mb so only segments and genes in the same neighborhood are compared.
        # Without this, even a per-chromosome cross join runs to ~10^8 rows.
        #
        # Both sides are expanded across every bucket they span. Expanding only one side
        # would silently miss overlaps at bucket boundaries (a gene just past a boundary
        # vs. a segment starting just after it).
        seg_exp = _expand_buckets(seg_c, "Start", "End")
        gene_exp = _expand_buckets(gene_c, "start", "end")

        pairs = seg_exp.merge(gene_exp, on="_mb", how="inner")
        if pairs.empty:
            continue

        # A pair sharing more than one bucket appears more than once. Left un-deduped it
        # would count that overlap repeatedly and skew the weighted mean toward whichever
        # segments happen to span the most buckets.
        pairs = pairs.drop_duplicates(
            subset=["patient_id", "gene_name", "Start", "End"]
        )

        overlap = (np.minimum(pairs["End"].to_numpy(), pairs["end"].to_numpy())
                   - np.maximum(pairs["Start"].to_numpy(), pairs["start"].to_numpy()))
        pairs = pairs[overlap > 0]
        if pairs.empty:
            continue
        pairs["_w"] = overlap[overlap > 0].astype("float64")
        pairs["_wv"] = pairs["_w"] * pairs["Segment_Mean"].astype("float64")

        agg = pairs.groupby(["patient_id", "gene_name"], as_index=False, observed=True).agg(
            _wv=("_wv", "sum"), _w=("_w", "sum")
        )
        agg["value"] = (agg["_wv"] / agg["_w"]).astype("float32")
        out_frames.append(agg[["patient_id", "gene_name", "value"]])

        del seg_c, gene_c, seg_exp, pairs, agg
        gc.collect()
        print(f"[cnv] chr{chrom}: mapped")

    if not out_frames:
        raise RuntimeError("No segment-gene overlaps found — check coordinate builds match.")
    return pd.concat(out_frames, ignore_index=True)


def main():
    cfg = load_config()
    hardware_guard.report(
        "preprocess_cnv: segment->gene mapping over ~1100 Primary Tumor files",
        est_ram_gb={"tier1_4gb": 3, "tier2_16gb": 6},
        est_minutes={"tier1_4gb": 25, "tier2_16gb": 10},
        cfg=cfg,
    )

    raw_cnv = resolve_path(cfg["paths"]["raw_dir"]) / "cnv"
    manifest = _load_manifest(raw_cnv)
    print(f"[cnv] {len(manifest)} files across {manifest['patient_id'].nunique()} patients")

    segments = _read_segments(manifest)

    genes = gene_annotation(cfg=cfg)
    genes = genes[genes["gene_type"] == "protein_coding"]
    print(f"[cnv] mapping against {len(genes):,} protein-coding genes (GENCODE v36)")

    long = _map_segments_to_genes(segments, genes)

    # Both the un-aggregated segment table and the wide output must never coexist.
    del segments
    gc.collect()

    print(f"[cnv] {len(long):,} (patient, gene) values -> pivoting to wide")
    # A patient with replicate aliquots gets one value per gene: mean across replicates.
    wide = long.pivot_table(
        index="patient_id", columns="gene_name", values="value", aggfunc="mean"
    )
    del long
    gc.collect()

    wide.columns = [f"cnv_{c}" for c in wide.columns]
    wide = wide.reset_index()

    gains = int((wide.filter(like="cnv_") > GAIN_THRESHOLD).sum().sum())
    losses = int((wide.filter(like="cnv_") < LOSS_THRESHOLD).sum().sum())
    print(f"[cnv] {wide.shape[0]} patients x {wide.shape[1] - 1} genes; "
          f"{gains:,} gain calls / {losses:,} loss calls at +-{GAIN_THRESHOLD}")

    out = resolve_path(cfg["paths"]["processed_dir"]) / "cnv_features.parquet"
    write_parquet(wide, out)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
