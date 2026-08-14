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
    resp = _request("GET", f"{base}/data/{file_id}", session=session, stream=True)
    with open(tmp, "wb") as fh:
        for block in resp.iter_content(CHUNK):
            if block:
                fh.write(block)
    tmp.replace(dest)

    if md5 and not _sha_ok(dest, md5):
        dest.unlink(missing_ok=True)
        raise AcquisitionError(f"md5 mismatch for {file_id}; deleted partial {dest.name}")
    return dest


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

    sess = _session()
    paths: list[str | None] = []
    total = len(work)
    cached = 0
    for i, row in enumerate(work.itertuples(index=False), start=1):
        dest = out_dir / f"{row.file_id}__{row.file_name}"
        was_cached = _sha_ok(dest, row.md5sum)
        try:
            gdc_download_file(row.file_id, dest, row.md5sum, session=sess, cfg=cfg)
            paths.append(str(dest))
            cached += int(was_cached)
        except AcquisitionError as exc:
            # One bad file must not abandon a multi-hour cohort download.
            print(f"[gdc] SKIP {row.file_id}: {exc}")
            paths.append(None)
        if i % 50 == 0 or i == total:
            print(f"[gdc] {i}/{total} files ({cached} from cache)")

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


def main():
    """Verify every endpoint this pipeline depends on, without downloading the cohort."""
    cfg = load_config()
    acq = cfg["acquisition"]
    print("=" * 60)
    print("[gdc_client] endpoint check")

    status = _request("GET", f"{acq['gdc_api'].rstrip('/')}/status").json()
    print(f"  GDC status      : {status.get('status')} (data release {status.get('data_release','?')[:40]})")

    cnv = gdc_query_files("Masked Copy Number Segment", workflow_type="DNAcopy", cfg=cfg)
    print(f"  CNV files       : {len(cnv)}")

    rna = gdc_query_files("Gene Expression Quantification", workflow_type="STAR - Counts", cfg=cfg)
    print(f"  RNA-Seq files   : {len(rna)}")

    dfs = cbioportal_clinical(acq["studies"]["pancan"], ["DFS_STATUS"], cfg=cfg)
    print(f"  PanCanAtlas DFS : {len(dfs)} patients")

    rppa = datahub_file(acq["studies"]["pancan"], "data_rppa.txt", cfg=cfg)
    print(f"  RPPA            : {rppa.stat().st_size:,} bytes")
    print("=" * 60)


if __name__ == "__main__":
    main()
