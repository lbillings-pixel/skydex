"""WISE brightness per visit, 2010 to 2024, for a list of positions (IRSA TAP; raw replies kept).
usage: wise.py <tools dir> <targets.csv: name,ra,dec> <out dir>"""
import sys, io, time, csv, json, urllib.parse
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, sys.argv[1])
import fetch
O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); T = list(csv.DictReader(open(sys.argv[2]))); R = 3.0 / 3600


def tap(q, f):
    if not f.exists():
        b = fetch.get("https://irsa.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"QUERY": q, "FORMAT": "csv", "MAXREC": "100000"}), timeout=300)
        if not b.lstrip()[:20].lower().startswith((b"ra,", b"mjd,")):
            raise RuntimeError(b[:300])
        f.write_bytes(b); time.sleep(1)
    return pd.read_csv(f)


rows = []
for t in T:
    n, a, d = t["name"].replace(" ", "_").replace("+", "p"), float(t["ra"]), float(t["dec"]); c = f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a:.6f},{d:.6f},{R:.6f}))=1"
    try:
        x = tap(f"SELECT ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1rchi2,w2rchi2,cc_flags,qual_frame,qi_fact,saa_sep,moon_masked,nb FROM neowiser_p1bs_psd WHERE {c}", O / f"neo_{n}.csv")
        y = tap(f"SELECT ra,dec,mjd,w1mpro_ep AS w1mpro,w1sigmpro_ep AS w1sigmpro,w2mpro_ep AS w2mpro,w2sigmpro_ep AS w2sigmpro,cc_flags,qi_fact,saa_sep,moon_masked,nb FROM allwise_p3as_mep WHERE {c}", O / f"mep_{n}.csv")
    except Exception as e:
        print(n, "FAILED", repr(e)[:300], flush=True); continue
    x = x[(x.qual_frame > 0) & (x.qi_fact > 0) & (x.saa_sep > 0)]; z = pd.concat([y, x], ignore_index=True).sort_values("mjd"); z = z[z.mjd.notna()]
    v = (z.mjd.diff() > 30).cumsum(); out = []
    for _, g in z.groupby(v):
        r = dict(name=t["name"], mjd=g.mjd.mean(), n=len(g), nb=int(g.nb.max()))
        for w in ("w1", "w2"):
            m = g[w + "mpro"][g[w + "sigmpro"].notna()]; r[w] = m.median() if len(m) >= 3 else np.nan; r["e" + w] = max(1.4826 * (m - m.median()).abs().median() / np.sqrt(len(m)), .02) if len(m) >= 3 else np.nan
        out.append(r)
    rows += out; o = pd.DataFrame(out)
    if len(o):
        print("%-28s visits %2d  W1 %s  W2 %s" % (t["name"], len(o), " ".join("%.1f" % q for q in o.w1), " ".join("%.1f" % q for q in o.w2)), flush=True)
    else:
        print(t["name"], "no WISE source within 3 arcsec", flush=True)
pd.DataFrame(rows).to_csv(O / "visits.csv", index=False); print("DONE", len(T))
