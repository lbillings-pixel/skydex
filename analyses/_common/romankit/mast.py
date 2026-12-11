"""MAST queries for Roman WFI products (astroquery >= 0.4.12, MastMissions(mission="roman")).

L1 ramps (_uncal.asdf), guide-window (_gw.asdf) and attitude (_face.asdf) files are on MAST only,
not on the public S3 bucket (checked 2026-12-11, including program 1083).

Typical use:
    t = query_exposures("r0108301*")                 # one row per exposure x detector
    p = product_list(t)                              # every file MAST serves for those rows (with sizes)
    download(p[p["filename"] == "..."], outdir)
"""
from __future__ import annotations

import time

from astropy.table import Table, unique, vstack

COLS = ["fileSetName", "productLevel", "optical_element", "exposure_time", "effective_exposure_time",
        "exposure_nresultants", "visit_id", "exposure_start_time", "exposure_end_time", "ma_table_name",
        "ma_table_number", "exposure_data_problem", "exposure_truncated"]


def _mm():
    from astroquery.mast import MastMissions
    return MastMissions(mission="roman")


def query_exposures(fileset_pattern: str, limit: int = 20000) -> Table:
    """Exposure-level rows whose fileSetName matches a wildcard pattern such as 'r0108301*'.
    Skycell (L3/L4 mosaic) rows, whose names start 'rPPPPP_p_', are dropped."""
    t = _mm().query_criteria(fileSetName=fileset_pattern, select_cols=COLS, limit=limit)
    keep = [not str(s).split("_")[1].startswith("p") if "_" in str(s) else True for s in t["fileSetName"]]
    return t[keep]


def product_list(rows: Table, batch: int = 100, pause: float = 0.5) -> Table:
    """All files MAST lists for the given dataset rows, de-duplicated by filename (reference files repeat)."""
    m = _mm()
    out = []
    for i in range(0, len(rows), batch):
        for attempt in range(4):
            try:
                out.append(m.get_product_list(rows[i:i + batch]))
                break
            except Exception:  # noqa: BLE001  (transient MAST errors)
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"MAST product list failed for rows {i}..{i + batch}")
        time.sleep(pause)
    return unique(vstack(out), keys="filename")


def download(products: Table, outdir: str):
    """Download the listed products (anonymous; all Roman commissioning data are PUBLIC)."""
    return _mm().download_products(products, download_dir=outdir, flat=True)
