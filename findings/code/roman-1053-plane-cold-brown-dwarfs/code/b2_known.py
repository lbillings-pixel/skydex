"""B2 known-object checks for Stage A candidates (docs/prereg.md), through fetch.py, CfA mirrors only.

For each table a positive control runs first: a small box query near the first candidate returns stored rows; a cone at
one stored row's own position must return that row. A table whose control fails is reported "not checked" for every
candidate. Every raw reply is saved under <raw dir>.
  SIMBAD basic (TAP): cone 5 arcsec.  VizieR II/365/catwise (CatWISE2020) and II/316/gps6 (UKIDSS GPS DR6): cone 15 arcsec
  through the CfA asu-tsv interface (the CfA VizieR TAP endpoints return 404). An asu-tsv reply counts only if it echoes the
  request (#INFO request=) and names the table; anything else is "not checked".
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
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TABLES = {"gps6": ("II/316/gps6", 15.0)}
IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"  # CatWISE2020 (amendment A7: CfA VizieR replies for II/365 were cut short)


def irsa(q, raw: Path):
    try:
        b = fetch.get(IRSA + "?" + urllib.parse.urlencode({"QUERY": q, "FORMAT": "csv"}), timeout=180)
    except Exception as e:
        raw.with_suffix(".error.txt").write_text(f"{q}\n{type(e).__name__}: {e}")
        return None
    raw.write_bytes(b); raw.with_suffix(".query.txt").write_text(q)
    txt = b.decode("utf-8", "replace")
    if not txt.startswith("ra,dec,"):
        return None
    time.sleep(1.0)
    return list(csv.DictReader(io.StringIO(txt)))


CW = "SELECT ra, dec, source_name, w1mpro_pm, w2mpro_pm, pmra, sigpmra, pmdec, sigpmdec FROM catwise_2020 WHERE "


def cw_cone(ra, dec, r):
    return CW + f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r / 3600:.7f}))=1"
# explicit columns: "-out.all" replies from the CfA mirror stopped after the column list (no rows) on 2026-12-14
OUTCOLS = {"II/365/catwise": "RA_ICRS DE_ICRS Name W1mproPM W2mproPM pmRA e_pmRA pmDE e_pmDE",
           "II/316/gps6": "RAICRS DEICRS UGPS Jmag e_Jmag Hmag e_Hmag Kmag1 e_Kmag1 Kmag2 cl"}


def asu(table, ra, dec, raw: Path, rs=None, box_arcmin=None):
    p = {"-source": table, "-c": f"{ra:.7f} {dec:+.7f}", "-out": OUTCOLS[table], "-out.max": "2000"}
    if rs is not None:
        p["-c.rs"] = f"{rs}"
    else:
        p["-c.bm"] = f"{box_arcmin}"
    full = VIZIER + "?" + urllib.parse.urlencode(p)
    try:
        b = fetch.get(full)
    except Exception as e:
        raw.with_suffix(".error.txt").write_text(f"{full}\n{type(e).__name__}: {e}")
        return None
    raw.write_bytes(b)
    txt = b.decode("utf-8", "replace")
    if "#INFO\trequest=" not in txt or table not in txt:
        return None
    if not any(l.startswith("---") for l in txt.splitlines()):
        return None  # no header separator: reply cut short, not an empty result
    lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
    time.sleep(1.0)
    if len(lines) < 3:
        return []
    hdr = lines[0].split("\t")
    rows = [dict(zip(hdr, l.split("\t"))) for l in lines[3:]]
    return rows


def radec_cols(row):
    ks = list(row)
    rc = next(k for k in ks if k.startswith("RA"))
    dc = next(k for k in ks if k.startswith("DE"))
    return rc, dc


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
    for key, (tab, _) in TABLES.items():
        rows = asu(tab, ra0, dec0, raw / f"control_{key}_box.tsv", box_arcmin=2)
        ok = False
        if rows:
            r0 = rows[len(rows) // 2]
            rc, dc = radec_cols(r0)
            back = asu(tab, float(r0[rc]), float(r0[dc]), raw / f"control_{key}_cone.tsv", rs=1)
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
    rows = irsa(cw_cone(ra0, dec0, 60), raw / "control_catwise_box.csv")
    ok = False
    if rows:
        r0 = rows[len(rows) // 2]
        back = irsa(cw_cone(float(r0["ra"]), float(r0["dec"]), 1), raw / "control_catwise_cone.csv")
        ok = bool(back) and any(b["source_name"] == r0["source_name"] for b in back)
    control["catwise"] = ok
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
        for key, (tab, r) in TABLES.items():
            if not control[key]:
                rec[key] = "not checked (control failed)"
                continue
            rows = asu(tab, s.ra_A, s.dec_A, raw / f"c{i:03d}_{key}.tsv", rs=r)
            if rows is None:
                rec[key] = "not checked"
                continue
            rec[key + "_n"] = len(rows)
            rc, dc = radec_cols(rows[0]) if rows else ("", "")
            seps = [float(np.hypot((float(x[rc]) - s.ra_A) * np.cos(np.radians(s.dec_A)), float(x[dc]) - s.dec_A) * 3600) for x in rows]
            rec[key + "_nearest_arcsec"] = round(min(seps), 2) if seps else None
            rec[key] = "rows saved"
        if control["catwise"]:
            rows = irsa(cw_cone(s.ra_A, s.dec_A, 15), raw / f"c{i:03d}_catwise.csv")
            if rows is None:
                rec["catwise"] = "not checked"
            else:
                seps = [float(np.hypot((float(x["ra"]) - s.ra_A) * np.cos(np.radians(s.dec_A)), float(x["dec"]) - s.dec_A) * 3600) for x in rows]
                rec["catwise_n"] = len(rows)
                if seps:
                    k = int(np.argmin(seps)); x = rows[k]
                    rec["catwise_nearest_arcsec"] = round(seps[k], 2)
                    rec["catwise_nearest"] = f"{x['source_name']} W1 {x['w1mpro_pm']} W2 {x['w2mpro_pm']} pm {x['pmra']},{x['pmdec']}"
                rec["catwise"] = "rows saved"
        else:
            rec["catwise"] = "not checked (control failed)"
        res.append(rec)
    pd.DataFrame(res).to_csv(out, index=False)
    print(json.dumps(control), len(res), "candidates checked")


if __name__ == "__main__":
    main()
