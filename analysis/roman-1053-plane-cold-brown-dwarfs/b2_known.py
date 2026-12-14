"""B2 known-object checks for Stage A candidates (docs/prereg.md), through fetch.py, CfA mirrors only.

For each table a positive control runs first: a small box query near the first candidate returns stored rows; a cone at
one stored row's own position must return that row. A table whose control fails is reported "not checked" for every
candidate. Every raw reply is saved under <raw dir>.
  SIMBAD basic: cone 5 arcsec.  VizieR II/365/catwise (CatWISE2020) and II/316/gps6 (UKIDSS GPS DR6): cone 15 arcsec.
UltracoolSheet v2.1.0 (local file) is matched within 30 arcsec (it lists positions at various epochs).

Usage: python -I b2_known.py <loop tools dir> <stage csv (ra_A, dec_A)> <ultracoolsheet csv> <raw dir> <out csv>
"""
import csv
import io
import json
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/tap/sync"
TABLES = {"catwise": ('"II/365/catwise"', "RA_ICRS", "DE_ICRS", 15.0),
          "gps6": ('"II/316/gps6"', "RAJ2000", "DEJ2000", 15.0)}


def tap(url, q, raw: Path):
    full = url + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    try:
        b = fetch.get(full)
    except Exception as e:  # a failure is "not checked", never "no match"
        raw.with_suffix(".error.txt").write_text(f"{q}\n{type(e).__name__}: {e}")
        return None
    raw.write_bytes(b)
    raw.with_suffix(".query.txt").write_text(q)
    txt = b.decode("utf-8", "replace")
    if "<VOTABLE" in txt[:500].upper() or "ERROR" in txt[:300].upper():
        return None
    rows = list(csv.DictReader(io.StringIO(txt)))
    time.sleep(1.0)
    return rows


def cone(table, racol, decol, ra, dec, r):
    return (f"SELECT * FROM {table} WHERE 1=CONTAINS(POINT('ICRS',{racol},{decol}),"
            f"CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r / 3600:.7f}))")


def main():
    stage = pd.read_csv(sys.argv[2])
    ucs = pd.read_csv(sys.argv[3], low_memory=False)
    raw = Path(sys.argv[4]); raw.mkdir(parents=True, exist_ok=True)
    out = Path(sys.argv[5])
    ra0, dec0 = float(stage.ra_A.iloc[0]), float(stage.dec_A.iloc[0])
    control = {}
    # positive controls
    for key, (tab, rc, dc, _) in TABLES.items():
        q = (f"SELECT TOP 5 * FROM {tab} WHERE 1=CONTAINS(POINT('ICRS',{rc},{dc}),"
             f"BOX('ICRS',{ra0:.5f},{dec0:.5f},0.05,0.05))")
        rows = tap(VIZIER, q, raw / f"control_{key}_box.csv")
        ok = False
        if rows:
            r0 = rows[0]
            back = tap(VIZIER, cone(tab, rc, dc, float(r0[rc]), float(r0[dc]), 1.0), raw / f"control_{key}_cone.csv")
            ok = bool(back) and any(b.get(rc) == r0[rc] and b.get(dc) == r0[dc] for b in back)
        control[key] = ok
    q = (f"SELECT TOP 3 main_id, ra, dec FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         f"BOX('ICRS',{ra0:.5f},{dec0:.5f},0.1,0.1))")
    rows = tap(SIMBAD, q, raw / "control_simbad_box.csv")
    ok = False
    if rows:
        r0 = rows[0]
        back = tap(SIMBAD, f"SELECT main_id, ra, dec FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
                           f"CIRCLE('ICRS',{float(r0['ra']):.7f},{float(r0['dec']):.7f},{1 / 3600:.7f}))",
                   raw / "control_simbad_cone.csv")
        ok = bool(back) and any(b["main_id"] == r0["main_id"] for b in back)
    control["simbad"] = ok
    (raw / "controls.json").write_text(json.dumps(control, indent=1))
    res = []
    for i, s in stage.iterrows():
        rec = {"idx": i, "ra": s.ra_A, "dec": s.dec_A}
        sep = np.hypot((ucs.ra_j2000_formula - s.ra_A) * np.cos(np.radians(s.dec_A)), ucs.dec_j2000_formula - s.dec_A) * 3600
        j = int(np.nanargmin(sep.values))
        rec["ucs_nearest_arcsec"] = round(float(sep.iloc[j]), 2)
        rec["ucs_name"] = ucs.name.iloc[j] if sep.iloc[j] <= 30 else ""
        if control["simbad"]:
            rows = tap(SIMBAD, f"SELECT main_id, ra, dec, otype, sp_type FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
                               f"CIRCLE('ICRS',{s.ra_A:.7f},{s.dec_A:.7f},{5 / 3600:.7f}))", raw / f"c{i:03d}_simbad.csv")
            rec["simbad"] = "not checked" if rows is None else ("; ".join(f"{r['main_id']} [{r['otype']}] {r['sp_type']}" for r in rows) or "none")
        else:
            rec["simbad"] = "not checked (control failed)"
        for key, (tab, rc, dc, r) in TABLES.items():
            if not control[key]:
                rec[key] = "not checked (control failed)"
                continue
            rows = tap(VIZIER, cone(tab, rc, dc, s.ra_A, s.dec_A, r), raw / f"c{i:03d}_{key}.csv")
            if rows is None:
                rec[key] = "not checked"
                continue
            rec[key + "_n"] = len(rows)
            seps = [float(np.hypot((float(x[rc]) - s.ra_A) * np.cos(np.radians(s.dec_A)), float(x[dc]) - s.dec_A) * 3600) for x in rows]
            rec[key + "_nearest_arcsec"] = round(min(seps), 2) if seps else None
            rec[key] = "rows saved"
        res.append(rec)
    pd.DataFrame(res).to_csv(out, index=False)
    print(json.dumps(control), len(res), "candidates checked")


if __name__ == "__main__":
    main()
