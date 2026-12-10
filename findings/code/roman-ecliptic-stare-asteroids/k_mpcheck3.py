"""MPChecker (code 289 = geocentric positions, checked identical to code 500) objects missing from the JPL Roman-centred
list: project each into Roman's view for distances 1.2-5 au, keep those that can land on the stare's footprint, and
compare their motion with the unmatched tracks. Usage: python -I k_mpcheck3.py <mpcheck_wide.html>"""
import re, sys, html, numpy as np, pandas as pd
sys.path.insert(0, "tools"); from hz import vectors
txt = re.sub(r"<[^>]+>", "", html.unescape(open(sys.argv[1], encoding="latin-1").read()))
pat = re.compile(r"^(.{25})\s*(\d\d) (\d\d) (\d\d\.\d)\s+([+-]\d\d) (\d\d) (\d\d)\s+([\d.]+)\s+\S+\s+\S+\s+(\d+)([+-])\s+(\d+)([+-])\s+(\d+)([od])(.*)$")
def key(s):
    m = re.search(r"(\d{4} [A-Z]{2}\d*)", s)
    if m: return m[1].replace(" ", "")
    m = re.search(r"\((\d+)\)", s); return m[1] if m else s.strip()
J = pd.read_csv("k/jpl_roman.csv").name; JK = set(J.map(key)) | set(J.str.extract(r"^(\d+)")[0].dropna())
rows = []
for L in txt.splitlines():
    m = pat.match(L)
    if not m or key(m[1]) in JK: continue
    ra = 15 * (int(m[2]) + int(m[3]) / 60 + float(m[4]) / 3600); de = (-1 if m[5][0] == "-" else 1) * (abs(int(m[5])) + int(m[6]) / 60 + int(m[7]) / 3600)
    mra = int(m[9]) * (1 if m[10] == "+" else -1); mde = int(m[11]) * (1 if m[12] == "+" else -1)
    rows.append(dict(name=m[1].strip(), ra=ra, dec=de, V=float(m[8]), rate=np.hypot(mra, mde), pa=np.degrees(np.arctan2(mra, mde)) % 360, arc=m[13] + m[14], note=m[15].strip()[:30]))
M = pd.DataFrame(rows)
t = 61313.97; RG = np.array(vectors("@399", [t + 2400000.5], units="AU-D", ttype="UT")[0][:3])
unit = lambda r, d: np.array([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))])
DU = pd.concat([pd.read_csv("k/out2/detections_unmatched.csv"), pd.read_csv("k/out2/detections_known.csv")])
box = (DU.ra_deg.min(), DU.ra_deg.max(), DU.dec_deg.min(), DU.dec_deg.max())
C = pd.read_csv("k/out2/catalog.csv"); U = C[C.status == "unmatched"]
out = []
for r in M.itertuples():
    on = []
    for D in np.linspace(1.2, 5.0, 39):
        p = D * unit(r.ra, r.dec) - RG; p /= np.linalg.norm(p); ra2, de2 = np.degrees(np.arctan2(p[1], p[0])) % 360, np.degrees(np.arcsin(p[2]))
        if box[0] <= ra2 <= box[1] and box[2] <= de2 <= box[3]: on.append((D, ra2, de2))
    if not on: continue
    mid = on[len(on) // 2]
    cand = U[((U.rate_arcsec_h - r.rate).abs() < 3) & ((U.pa_deg - r.pa).abs() < 15)]
    out.append(dict(name=r.name, V=r.V, rate=round(r.rate, 1), pa=round(r.pa), arc=r.arc, D_on_field=f"{on[0][0]:.1f}-{on[-1][0]:.1f}", note=r.note,
                    similar_unmatched=" ".join(f"{c.oid}({c.rate_arcsec_h:.1f}\"/h,V{c.V_est})" for c in cand.itertuples())))
O = pd.DataFrame(out); print(f"{len(M)} MPChecker objects not in the JPL list; {len(O)} could land on the stare's footprint (box) for some distance 1.2-5 au:")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120); print(O.to_string(index=False)); O.to_csv("k/mpcheck_missing_onfield.csv", index=False)
