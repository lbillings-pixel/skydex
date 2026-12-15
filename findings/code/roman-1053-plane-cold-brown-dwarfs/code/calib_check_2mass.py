"""Diagnostic (added after Stage A, see prereg amendment A4): per-visit photometric offsets of the 1053 catalogues
against 2MASS (CfA VizieR mirror, II/246/out, AA quality, no contamination flags, 12 < J < 15.5), one cell per region
(the cell with most pairs). Reports median and MAD of m129 - J and m184 - H for both passes, and the J-H fit slope.

Usage: python -I calib_check_2mass.py <loop tools dir> <sel_1053 dir> <raw dir> <out csv>
"""
import io, sys, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
sel, raw, out = Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]); raw.mkdir(parents=True, exist_ok=True)
p = pd.read_parquet(sel / "pairs.parquet", columns=["cell","ra_A","dec_A","m129_A","m129_B","m184_A","m184_B","nbr_A","ext129_A"])
passes = pd.read_csv(sel / "passes.csv")
p["reg"] = p.cell.str[:6]
cells = p.groupby("reg").cell.agg(lambda s: s.value_counts().index[0])
res = []
for reg, cell in cells.items():
    s = p[(p.cell == cell) & (p.nbr_A == 0) & ~p.ext129_A]
    ra, dec = s.ra_A.median(), s.dec_A.median()
    f = raw / f"tmass_{cell}.tsv"
    if not f.exists():
        q = {"-source": "II/246/out", "-c": f"{ra:.5f} {dec:+.5f}", "-c.bm": "5x5", "-out.max": "unlimited",
             "-out": "RAJ2000 DEJ2000 Jmag e_Jmag Hmag e_Hmag Kmag e_Kmag Qflg Cflg", "-oc.form": "d"}
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
        f.write_bytes(fetch.get(url)); f.with_suffix(".url.txt").write_text(url)
    txt = f.read_text(encoding="utf-8")
    if "#INFO\trequest=" not in txt or "II/246" not in txt:
        res.append({"reg": reg, "cell": cell, "status": "not checked (no echo)"}); continue
    rows = [l for l in txt.splitlines() if l and not l.startswith("#")]
    t = pd.read_csv(io.StringIO("\n".join([rows[0]] + rows[3:])), sep="\t")
    for c in ["RAJ2000","DEJ2000","Jmag","Hmag","Kmag"]: t[c] = pd.to_numeric(t[c], errors="coerce")
    t = t[(t.Qflg.astype(str).str[:2] == "AA") & (t.Cflg.astype(str).str[:2] == "00") & t.Jmag.between(12, 15.5)].reset_index(drop=True)
    tr = cKDTree(np.c_[t.RAJ2000 * np.cos(np.radians(dec)) * 3600, t.DEJ2000 * 3600])
    d, i = tr.query(np.c_[s.ra_A * np.cos(np.radians(dec)) * 3600, s.dec_A * 3600])
    m = d < 0.5; ss = s[m].reset_index(drop=True); u = t.iloc[i[m]].reset_index(drop=True)
    pr = passes[passes.cell == cell].set_index("pass")
    rec = {"reg": reg, "cell": cell, "status": "ok", "n": len(ss), "JH_med": round(float((u.Jmag - u.Hmag).median()), 2),
           "v129_A": pr.loc["A", "v129"], "v129_B": pr.loc["B", "v129"], "v184_A": pr.loc["A", "v184"], "v184_B": pr.loc["B", "v184"]}
    for col, ref in [("m129_A", u.Jmag), ("m129_B", u.Jmag), ("m184_A", u.Hmag), ("m184_B", u.Hmag)]:
        dd = (ss[col] - ref).dropna()
        rec[col + "_med"] = round(float(dd.median()), 3) if len(dd) else None
        rec[col + "_mad"] = round(float((dd - dd.median()).abs().median()), 3) if len(dd) else None
    res.append(rec)
r = pd.DataFrame(res); r.to_csv(out, index=False); print(r.drop(columns=["cell"]).to_string())
