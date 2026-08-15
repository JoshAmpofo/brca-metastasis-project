"""
All network I/O for Phase 1 data acquisition -- and nothing else.

Design doc Section 6.1. Isolating every HTTP call in one module is what lets every
preprocess_*.py stay a pure local-file -> parquet transform: unit-testable offline, and
cheap to retry, because a network failure can only originate here.

Inputs:
    - config/config.yaml (acquisition.*)

Outputs:
    - files under data/raw/{cnv,rnaseq,proteomics,clinical}/ plus a download cache

Sources, all verified live:
    - GDC REST      : file query + download (Masked Copy Number Segment, STAR Counts)
    - cBioPortal    : clinical attributes via GET /clinical-data
    - datahub mirror: data_rppa.txt via GitHub LFS (cBioPortal's own S3 returns 403)

Two verified gotchas this module exists to encode:
    - POST /api/clinical-data/fetch returns HTTP 200 with a ZERO-BYTE body. Never use it.
      Use GET /api/studies/{id}/clinical-data?clinicalDataType=PATIENT&attributeId=...
    - The cBioPortal S3 datahub 403s. The GitHub LFS mirror serves identical files.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from io_utils import load_config, project_root, resolve_path  # noqa: E402
from pipeline_nav import announce_next  # noqa: E402

CHUNK = 1 << 20  # 1 MiB streaming chunks — never load a download fully into memory
TIMEOUT = 60
RETRIES = 4
BACKOFF = 3  # seconds, multiplied by attempt number


class AcquisitionError(RuntimeError):
    """Raised when a data source cannot be reached or returns unusable content."""


def _session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": "brca-metastasis-pipeline/1.0"})
    return s


def _request(method: str, url: str, session: requests.Session | None = None, **kw):
    """HTTP with bounded retries. Raises AcquisitionError rather than leaking requests errors."""
    sess = session or _session()
    kw.setdefault("timeout", TIMEOUT)
    last = None
    for attempt in range(1, RETRIES + 1):
        try:
            resp = sess.request(method, url, **kw)
            if resp.status_code == 200:
                return resp
            # 4xx other than 429 will not fix themselves; fail fast.
            if 400 <= resp.status_code < 500 and resp.status_code != 429:
                raise AcquisitionError(f"{method} {url} -> HTTP {resp.status_code}")
            last = f"HTTP {resp.status_code}"
        except requests.RequestException as exc:
            last = f"{type(exc).__name__}: {exc}"
        if attempt < RETRIES:
            wait = BACKOFF * attempt
            print(f"[gdc] retry {attempt}/{RETRIES - 1} in {wait}s ({last}) — {url[:80]}")
            time.sleep(wait)
    raise AcquisitionError(f"{method} {url} failed after {RETRIES} attempts: {last}")


def _sha_ok(path: Path, md5: str | None) -> bool:
    """Cache validity check. GDC gives md5sum per file, so a partial download is detectable."""
    if md5 is None:
        return path.exists() and path.stat().st_size > 0
    if not path.exists():
        return False
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest() == md5


# --------------------------------------------------------------------------- GDC


def gdc_query_files(
    data_type: str,
    project: str = "TCGA-BRCA",
    workflow_type: str | None = None,
    extra_filters: list[dict] | None = None,
    page_size: int = 1000,
    cfg: dict | None = None,
) -> pd.DataFrame:
    """Return one row per matching GDC file: file_id, file_name, md5sum, size, patient_id.

    Paginates fully — the CNV query alone matches 2229 files, well past one page.
    """
    cfg = cfg or load_config()
    base = cfg["acquisition"]["gdc_api"].rstrip("/")

    content = [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": [project]}},
        {"op": "in", "content": {"field": "data_type", "value": [data_type]}},
    ]
    if workflow_type:
        content.append(
            {"op": "in", "content": {"field": "analysis.workflow_type", "value": [workflow_type]}}
        )
    if extra_filters:
        content.extend(extra_filters)
    filters = {"op": "and", "content": content}

    fields = "file_id,file_name,file_size,md5sum,cases.submitter_id,data_type"
    sess = _session()
    rows: list[dict] = []
    start = 0
    while True:
        resp = _request(
            "GET",
            f"{base}/files",
            session=sess,
            params={
                "filters": json.dumps(filters),
                "size": page_size,
                "from": start,
                "fields": fields,
                "format": "json",
                # Stable ordering so a resumed/capped run picks the same files every time.
                "sort": "file_id:asc",
            },
        )
        payload = resp.json()["data"]
        hits = payload["hits"]
        for h in hits:
            cases = h.get("cases") or [{}]
            rows.append(
                {
                    "file_id": h["file_id"],
                    "file_name": h["file_name"],
                    "file_size": h.get("file_size"),
                    "md5sum": h.get("md5sum"),
                    "submitter_id": cases[0].get("submitter_id"),
                }
            )
        pag = payload["pagination"]
        start += pag["size"]
        if start >= pag["total"] or not hits:
            break

    df = pd.DataFrame(rows)
    print(f"[gdc] {data_type}: {len(df)} files matched")
    return df


def gdc_download_file(file_id: str, dest: Path, md5: str | None = None,
                      session: requests.Session | None = None, cfg: dict | None = None) -> Path:
    """Download one GDC file to dest, skipping the fetch when a valid cached copy exists."""
    cfg = cfg or load_config()
    base = cfg["acquisition"]["gdc_api"].rstrip("/")
    dest.parent.mkdir(parents=True, exist_ok=True)

    if _sha_ok(dest, md5):
        return dest

    tmp = dest.with_suffix(dest.suffix + ".part")
    last = None
    for attempt in range(1, RETRIES + 1):
        tmp.unlink(missing_ok=True)
        try:
            resp = _request("GET", f"{base}/data/{file_id}", session=session, stream=True)
            with open(tmp, "wb") as fh:
                for block in resp.iter_content(CHUNK):
                    if block:
                        fh.write(block)
            if md5 and not _sha_ok(tmp, md5):
                raise AcquisitionError(f"md5 mismatch for streamed file {file_id}")
            tmp.replace(dest)
            return dest
        except (requests.RequestException, OSError, AcquisitionError) as exc:
            last = f"{type(exc).__name__}: {exc}"
            tmp.unlink(missing_ok=True)
            if attempt < RETRIES:
                wait = BACKOFF * attempt
                print(f"[gdc] stream retry {attempt}/{RETRIES - 1} in {wait}s "
                      f"({last}) — {file_id}")
                time.sleep(wait)

    raise AcquisitionError(f"stream for {file_id} failed after {RETRIES} attempts: {last}")


def gdc_download_many(manifest: pd.DataFrame, out_dir: Path, max_samples: int | None = None,
                      cfg: dict | None = None) -> pd.DataFrame:
    """Download every file in a manifest, resumable and cached. Returns the manifest + local path.

    Honors max_samples (design decision D4) so a smoke run touches ~50 patients instead of
    the full cohort. Caps by distinct patient, not by file, since some patients have several.
    """
    cfg = cfg or load_config()
    out_dir = resolve_path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    work = manifest.copy()
    if max_samples:
        keep = work["submitter_id"].dropna().unique()[:max_samples]
        work = work[work["submitter_id"].isin(keep)]
        print(f"[gdc] max_samples={max_samples} -> {len(work)} files / {len(keep)} patients")

    from concurrent.futures import ThreadPoolExecutor, as_completed
    import threading

    workers = max(1, int(cfg.get("acquisition", {}).get("download_workers", 4)))
    thread_state = threading.local()
    paths: list[str | None] = [None] * len(work)
    total = len(work)
    cached = 0

    def download_one(position, row):
        dest = out_dir / f"{row.file_id}__{row.file_name}"
        was_cached = _sha_ok(dest, row.md5sum)
        try:
            if not hasattr(thread_state, "session"):
                thread_state.session = _session()
            gdc_download_file(
                row.file_id, dest, row.md5sum, session=thread_state.session, cfg=cfg
            )
            return position, str(dest), was_cached, None
        except AcquisitionError as exc:
            return position, None, was_cached, f"{row.file_id}: {exc}"

    print(f"[gdc] verifying/downloading with {workers} bounded workers")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(download_one, position, row): position
            for position, row in enumerate(work.itertuples(index=False))
        }
        completed = 0
        for future in as_completed(futures):
            position, local_path, was_cached, error = future.result()
            paths[position] = local_path
            cached += int(was_cached and local_path is not None)
            completed += 1
            if error:
                # One bad file must not abandon a multi-hour cohort download.
                print(f"[gdc] SKIP {error}")
            if completed % 50 == 0 or completed == total:
                print(f"[gdc] {completed}/{total} files ({cached} from cache)")

    work["local_path"] = paths
    ok = work["local_path"].notna().sum()
    print(f"[gdc] downloaded/verified {ok}/{total} files into {out_dir}")
    return work


def gdc_clinical(project: str = "TCGA-BRCA", cfg: dict | None = None) -> pd.DataFrame:
    """Per-patient clinical fields from GDC: age at diagnosis and pathologic stage.

    Encodes two verified API quirks:
      - `diagnoses.tumor_stage` and `demographic.gender` are REJECTED as unrecognized;
        the live field names are `ajcc_pathologic_stage` and `demographic.sex`.
      - A case may carry MULTIPLE diagnoses entries, some entirely null. Picking [0]
        blindly loses age for real patients, so choose the most complete entry.
    """
    cfg = cfg or load_config()
    base = cfg["acquisition"]["gdc_api"].rstrip("/")

    fields = ",".join([
        "submitter_id",
        "diagnoses.age_at_diagnosis",
        "diagnoses.ajcc_pathologic_stage",
        "diagnoses.ajcc_pathologic_m",
        "demographic.sex",
        "demographic.vital_status",
    ])
    filters = {
        "op": "in",
        "content": {"field": "project.project_id", "value": [project]},
    }

    sess = _session()
    rows: list[dict] = []
    start, page_size = 0, 500
    while True:
        resp = _request(
            "GET", f"{base}/cases", session=sess,
            params={"filters": json.dumps(filters), "size": page_size, "from": start,
                    "fields": fields, "format": "json", "sort": "submitter_id:asc"},
        )
        payload = resp.json()["data"]
        for case in payload["hits"]:
            diag = _best_diagnosis(case.get("diagnoses") or [])
            demo = case.get("demographic") or {}
            rows.append({
                "patient_id": case.get("submitter_id"),
                "age_at_diagnosis": diag.get("age_at_diagnosis"),
                "stage": diag.get("ajcc_pathologic_stage"),
                "ajcc_pathologic_m": diag.get("ajcc_pathologic_m"),
                "sex": demo.get("sex"),
                "vital_status": demo.get("vital_status"),
            })
        pag = payload["pagination"]
        start += pag["size"]
        if start >= pag["total"] or not payload["hits"]:
            break

    df = pd.DataFrame(rows)
    print(f"[gdc] clinical: {len(df)} cases, "
          f"{df['age_at_diagnosis'].notna().sum()} with age_at_diagnosis")
    return df


def _best_diagnosis(diagnoses: list[dict]) -> dict:
    """Pick the most informative diagnoses entry deterministically.

    Rank by count of non-null fields we care about, tie-broken by having an age. Blindly
    taking diagnoses[0] silently drops age/stage for cases whose first entry is all-null.
    """
    if not diagnoses:
        return {}
    keys = ("age_at_diagnosis", "ajcc_pathologic_stage", "ajcc_pathologic_m")

    def score(d: dict) -> tuple:
        filled = sum(d.get(k) is not None for k in keys)
        return (filled, d.get("age_at_diagnosis") is not None)

    return max(diagnoses, key=score)


# -------------------------------------------------------------------- cBioPortal


def cbioportal_clinical(study_id: str, attribute_ids: list[str],
                        cfg: dict | None = None) -> pd.DataFrame:
    """Fetch PATIENT-level clinical attributes for a study, one attribute per request.

    Uses GET /api/studies/{studyId}/clinical-data. The POST /api/clinical-data/fetch
    endpoint returns HTTP 200 with an empty body and must not be substituted here.
    """
    cfg = cfg or load_config()
    base = cfg["acquisition"]["cbioportal_api"].rstrip("/")
    sess = _session()

    frames: list[pd.DataFrame] = []
    for attr in attribute_ids:
        resp = _request(
            "GET", f"{base}/studies/{study_id}/clinical-data", session=sess,
            params={"clinicalDataType": "PATIENT", "attributeId": attr,
                    "pageSize": 10000, "projection": "SUMMARY"},
        )
        records = resp.json()
        if not records:
            print(f"[cbio] {study_id}: attribute {attr} returned 0 records")
            continue
        frame = pd.DataFrame([
            {"patient_id": r["patientId"], attr: r["value"]} for r in records
        ])
        frames.append(frame)
        print(f"[cbio] {study_id}: {attr} -> {len(frame)} patients")

    if not frames:
        raise AcquisitionError(
            f"{study_id}: none of {attribute_ids} returned data. The study's attribute "
            f"IDs may have changed; check /api/studies/{study_id}/clinical-attributes."
        )

    out = frames[0]
    for frame in frames[1:]:
        out = out.merge(frame, on="patient_id", how="outer")
    return out


def datahub_file(study_id: str, filename: str, cfg: dict | None = None,
                 dest: Path | None = None) -> Path:
    """Fetch a datahub flat file (e.g. data_rppa.txt) via the GitHub LFS mirror.

    cBioPortal's own S3 datahub returns 403 for both the tarball and direct file access;
    the LFS mirror serves byte-identical content and is the only working route.
    """
    cfg = cfg or load_config()
    mirror = cfg["acquisition"]["datahub_mirror"].rstrip("/")
    url = f"{mirror}/{study_id}/{filename}"

    dest = dest or resolve_path(cfg["acquisition"]["cache_dir"]) / study_id / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[cbio] cached {dest.relative_to(project_root())} "
              f"({dest.stat().st_size:,} bytes)")
        return dest

    resp = _request("GET", url, stream=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    with open(tmp, "wb") as fh:
        for block in resp.iter_content(CHUNK):
            if block:
                fh.write(block)
    tmp.replace(dest)

    # An LFS pointer is ~130 bytes of text; that means the mirror served metadata, not data.
    if dest.stat().st_size < 1000:
        head = dest.read_text(errors="replace")[:200]
        if "git-lfs" in head:
            dest.unlink(missing_ok=True)
            raise AcquisitionError(
                f"{url} returned an LFS pointer rather than file content. "
                f"Use the media.githubusercontent.com/media/... host."
            )
    print(f"[cbio] fetched {filename} ({dest.stat().st_size:,} bytes)")
    return dest


def gene_annotation(cfg: dict | None = None) -> pd.DataFrame:
    """GRCh38 gene coordinates for segment->gene mapping, as a cached parquet.

    Pinned to GENCODE v36 deliberately: that is the exact gene model GDC's STAR Counts
    files declare (`# gene-model: GENCODE v36`), so CNV gene symbols and expression gene
    symbols come from one reference instead of two that drift apart.
    """
    cfg = cfg or load_config()
    cache = resolve_path(cfg["acquisition"]["cache_dir"]) / "gencode_v36_genes.parquet"
    if cache.exists():
        return pd.read_parquet(cache)

    url = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/"
           "gencode.v36.basic.annotation.gtf.gz")
    gtf = cache.parent / "gencode.v36.basic.annotation.gtf.gz"
    gtf.parent.mkdir(parents=True, exist_ok=True)
    if not gtf.exists():
        print(f"[gencode] downloading v36 annotation ({url.rsplit('/', 1)[-1]})")
        resp = _request("GET", url, stream=True)
        tmp = gtf.with_suffix(gtf.suffix + ".part")
        with open(tmp, "wb") as fh:
            for block in resp.iter_content(CHUNK):
                if block:
                    fh.write(block)
        tmp.replace(gtf)

    import gzip
    import re

    rows = []
    gene_name_re = re.compile(r'gene_name "([^"]+)"')
    gene_type_re = re.compile(r'gene_type "([^"]+)"')
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            match = gene_name_re.search(parts[8])
            if not match:
                continue
            type_match = gene_type_re.search(parts[8])
            rows.append({
                "gene_name": match.group(1),
                "gene_type": type_match.group(1) if type_match else "unknown",
                "chrom": parts[0].replace("chr", ""),
                "start": int(parts[3]),
                "end": int(parts[4]),
            })

    genes = pd.DataFrame(rows)
    # Collapse duplicate symbols (same name on multiple contigs) to their widest span so
    # each gene maps to exactly one interval.
    genes = (genes.groupby(["gene_name", "gene_type", "chrom"], as_index=False)
                  .agg(start=("start", "min"), end=("end", "max")))
    genes = genes.drop_duplicates(subset="gene_name", keep="first")
    genes.to_parquet(cache, index=False)
    print(f"[gencode] {len(genes):,} genes cached -> {cache.name}")
    return genes


def fetch_all(max_samples: int | None = None, cfg: dict | None = None) -> dict:
    """Acquire every Phase 1 raw input. The only step in the pipeline that touches the network.

    Writes a manifest parquet per assay alongside the payloads so the preprocess_* scripts
    can map local files back to patients without re-querying the API.
    """
    cfg = cfg or load_config()
    acq = cfg["acquisition"]
    raw = resolve_path(cfg["paths"]["raw_dir"])
    if max_samples is None:
        max_samples = acq.get("max_samples")

    out: dict[str, object] = {}
    sample_type = acq.get("sample_type", "Primary Tumor")
    sample_filter = [{
        "op": "in",
        "content": {"field": "cases.samples.sample_type", "value": [sample_type]},
    }]

    print(f"\n[fetch] 1/5 CNV segments (Masked Copy Number Segment, DNAcopy; {sample_type})")
    cnv = gdc_query_files(
        "Masked Copy Number Segment", workflow_type="DNAcopy",
        extra_filters=sample_filter, cfg=cfg,
    )
    cnv["sample_type"] = sample_type
    cnv = gdc_download_many(cnv, raw / "cnv", max_samples=max_samples, cfg=cfg)
    cnv.to_parquet(raw / "cnv" / "_manifest.parquet", index=False)
    out["cnv_files"] = int(cnv["local_path"].notna().sum())

    print(f"\n[fetch] 2/5 RNA-Seq STAR Counts ({sample_type})")
    rna = gdc_query_files(
        "Gene Expression Quantification", workflow_type="STAR - Counts",
        extra_filters=sample_filter, cfg=cfg,
    )
    rna["sample_type"] = sample_type
    rna = gdc_download_many(rna, raw / "rnaseq", max_samples=max_samples, cfg=cfg)
    rna.to_parquet(raw / "rnaseq" / "_manifest.parquet", index=False)
    out["rnaseq_files"] = int(rna["local_path"].notna().sum())

    print("\n[fetch] 3/5 GDC clinical (age, stage)")
    gdc_clin = gdc_clinical(cfg=cfg)
    (raw / "clinical").mkdir(parents=True, exist_ok=True)
    gdc_clin.to_parquet(raw / "clinical" / "gdc_clinical.parquet", index=False)
    out["gdc_clinical"] = len(gdc_clin)

    print("\n[fetch] 4/5 cBioPortal clinical (DFS + subtype, then IHC receptors)")
    pancan = cbioportal_clinical(
        acq["studies"]["pancan"], ["DFS_STATUS", "DFS_MONTHS", "SUBTYPE"], cfg=cfg
    )
    pancan.to_parquet(raw / "clinical" / "pancan_clinical.parquet", index=False)
    out["pancan_clinical"] = len(pancan)

    # ER/PR/HER2 exist only in the legacy study; PanCanAtlas exposes none of them.
    legacy = cbioportal_clinical(
        acq["studies"]["legacy"], ["ER_STATUS_BY_IHC", "PR_STATUS_BY_IHC", "IHC_HER2"], cfg=cfg
    )
    legacy.to_parquet(raw / "clinical" / "legacy_clinical.parquet", index=False)
    out["legacy_clinical"] = len(legacy)

    print("\n[fetch] 5/5 RPPA proteomics (datahub LFS mirror)")
    rppa = datahub_file(acq["studies"]["pancan"], "data_rppa.txt", cfg=cfg)
    dest = raw / "proteomics" / "data_rppa.txt"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        dest.write_bytes(rppa.read_bytes())
    out["rppa_bytes"] = dest.stat().st_size

    print("\n[fetch] summary: " + ", ".join(f"{k}={v}" for k, v in out.items()))
    return out


def main():
    import argparse

    parser = argparse.ArgumentParser(description="BRCA Phase 1 data acquisition (all network I/O)")
    parser.add_argument("--check", action="store_true",
                        help="probe every endpoint without downloading the cohort")
    parser.add_argument("--fetch", action="store_true", help="download all Phase 1 raw inputs")
    parser.add_argument("--max-samples", type=int, default=None,
                        help="cap distinct patients (smoke runs); overrides config")
    args = parser.parse_args()

    cfg = load_config()
    acq = cfg["acquisition"]

    if args.fetch:
        try:
            fetch_all(max_samples=args.max_samples, cfg=cfg)
        except Exception:
            announce_next(__file__, succeeded=False)
            raise
        else:
            announce_next(__file__)
        return

    # Default: the cheap endpoint check.
    print("=" * 60)
    print("[gdc_client] endpoint check")

    status = _request("GET", f"{acq['gdc_api'].rstrip('/')}/status").json()
    print(f"  GDC status      : {status.get('status')} (data release {status.get('data_release','?')[:40]})")

    sample_type = acq.get("sample_type", "Primary Tumor")
    sample_filter = [{
        "op": "in",
        "content": {"field": "cases.samples.sample_type", "value": [sample_type]},
    }]
    cnv = gdc_query_files(
        "Masked Copy Number Segment", workflow_type="DNAcopy",
        extra_filters=sample_filter, cfg=cfg,
    )
    print(f"  CNV files       : {len(cnv)}")

    rna = gdc_query_files(
        "Gene Expression Quantification", workflow_type="STAR - Counts",
        extra_filters=sample_filter, cfg=cfg,
    )
    print(f"  RNA-Seq files   : {len(rna)}")

    dfs = cbioportal_clinical(acq["studies"]["pancan"], ["DFS_STATUS"], cfg=cfg)
    print(f"  PanCanAtlas DFS : {len(dfs)} patients")

    rppa = datahub_file(acq["studies"]["pancan"], "data_rppa.txt", cfg=cfg)
    print(f"  RPPA            : {rppa.stat().st_size:,} bytes")
    print("=" * 60)


if __name__ == "__main__":
    main()
