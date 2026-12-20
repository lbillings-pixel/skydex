"""Target and control lists: Renson Ap stars with 200-s TESS data and no 2-min/20-s data, their TIC numbers and QLP files.
usage: targets.py <loop/tools> <renson.tsv> <target_list_dir> <holdsworth2021.txt> <out_dir>   (metadata only, no flux)
"""
import json, math, re, sys, urllib.parse
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402
TL, OUT = Path(sys.argv[3]), Path(sys.argv[5]); LAST = 111


def hms(s, k):
    a = s.split(); v = abs(float(a[0])) + float(a[1]) / 60 + (float(a[2]) if len(a) > 2 else 0) / 3600
    return (-v if a[0][0] == "-" else v) * k


def xyz(ra, de):
    ra, de = np.radians(ra), np.radians(de)
    return np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]


def chord(arcsec):
    return 2 * math.sin(math.radians(arcsec / 3600) / 2)


def mast(service, params, cache, data=None, page=5000):
    p = OUT / cache
    if not p.exists():
        rows, n = [], 1
        while True:
            q = {"service": service, "params": params, "format": "json", "pagesize": page, "page": n, "removenullcolumns": False}
            if data is not None:
                q["data"] = data
            r = json.loads(fetch.get("https://mast.stsci.edu/api/v0/invoke", data=("request=" + urllib.parse.quote(json.dumps(q))).encode(),
                                     headers={"Content-Type": "application/x-www-form-urlencoded"}, timeout=300))
            if r.get("status") != "COMPLETE":
                raise RuntimeError(f"{cache}: {r.get('status')} {str(r.get('msg'))[:300]}")
            rows += r["data"]
            if len(r["data"]) < page:
                break
            n += 1
        p.write_text(json.dumps(rows), "utf8")
    return json.loads(p.read_text("utf8"))


L = [l.split("\t") for l in Path(sys.argv[2]).read_text("utf8").splitlines() if l and l[0] != "#"]
S = []
for l in L[3:]:
    r = dict(zip(L[0], l)); sp = r.get("SpType", "")
    if not re.search(r"Si|Sr|Cr|Eu", sp) or not r["RAJ2000"].strip():
        continue
    S.append(dict(renson=r["Seq"].strip(), name=r.get("Name", "").strip(), hd=r.get("HD", "").strip(), sp=sp.strip(),
                  doubt=r["n_Seq"].strip(), V=r["Vmag"].strip(), ra=hms(r["RAJ2000"], 15), dec=hms(r["DEJ2000"], 1), cool=bool(re.search("Sr|Cr|Eu", sp))))
P = xyz(np.array([s["ra"] for s in S]), np.array([s["dec"] for s in S])); n = len(S)
short = np.zeros(n, bool); ffi = np.zeros(n, int)
for p in sorted(TL.glob("*.csv")):
    cad, s = p.stem.split("_"); s = int(s)
    if s > LAST:
        continue
    X = np.array([[float(v) for v in l.split(",")[4:6]] for l in p.read_text().splitlines() if l and l[0] not in "#T"])
    if not len(X):
        continue
    d = cKDTree(xyz(X[:, 0], X[:, 1])).query(P)[0]; short |= d < chord(15)
    if cad == "2m" and s >= 56:
        ffi += d < chord(1440)
T = [s for s, a, b in zip(S, short, ffi) if not a and b]
print("Renson Si/Sr/Cr/Eu", n, "targets (never short cadence, near a sector 56+ target)", len(T), "cool", sum(t["cool"] for t in T))
x = mast("Mast.Tic.Crossmatch", {"raColumn": "ra", "decColumn": "dec", "radius": 0.00417}, "tic.json",
         {"fields": [{"name": "id", "type": "int"}, {"name": "ra", "type": "float"}, {"name": "dec", "type": "float"}],
          "data": [{"id": i, "ra": t["ra"], "dec": t["dec"]} for i, t in enumerate(T)]})

by = {}
for r in x:
    by.setdefault(r["id_"], []).append(r)
out = []
for i, t in enumerate(T):
    c = [r for r in by.get(i, []) if r["objType"] == "STAR" and r["Tmag"] is not None and r["disposition"] in (None, "")]
    if not c:
        t["why"] = "no TIC star"; continue
    b = min(c, key=lambda r: r["Tmag"])
    V = float(t["V"]) if t["V"] else None
    if V is not None and abs(b["Tmag"] - V) > 1.5:
        t["why"] = f"brightest TIC star Tmag {b['Tmag']:.1f} against V {V}"; continue
    oth = sum(10 ** (-0.4 * (r["Tmag"] - b["Tmag"])) for r in c if r is not b)
    out.append(dict(t, tic=int(b["MatchID"]), Tmag=b["Tmag"], Teff=b["Teff"], gaia=b["GAIA"], sep=round(b["dstArcSec"], 2), blend15=round(oth, 4)))
seen = {}
for t in out:
    seen.setdefault(t["tic"], t)
out = list(seen.values())
print("targets with a TIC star", len(out), "cool", sum(t["cool"] for t in out), "dropped", len(T) - len(out), [t["why"] for t in T if "why" in t][:8])
txt = Path(sys.argv[4]).read_text("utf8")
known = []
for m in re.finditer(r"^\s*4\.([13])\.\d+\s+TIC (\d+)", txt, re.M):
    if int(m[2]) not in known:
        known.append(int(m[2]))
print("controls (Holdsworth 2021 sections 4.1 new, 4.3 known)", len(known))


def sectors(stars, tag):
    """Sectors 56+ with full-frame images at the position (TESScut sector service; QLP files may be missing for some)."""
    p = OUT / f"sectors_{tag}.json"; d = json.loads(p.read_text()) if p.exists() else {}
    for i, (tic, ra, dec) in enumerate(stars):
        if str(tic) not in d:
            r = json.loads(fetch.get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra:.5f}&dec={dec:.5f}&radius=0", timeout=60))
            d[str(tic)] = sorted({int(v["sector"]) for v in r["results"]})
        if i % 50 == 49 or i == len(stars) - 1:
            p.write_text(json.dumps(d)); print(tag, i + 1, flush=True)
    return {int(k): [v for v in q if v >= 56] for k, q in d.items()}


kx = mast("Mast.Catalogs.Filtered.Tic", {"columns": "ID,ra,dec,Tmag", "filters": [{"paramName": "ID", "values": [str(k) for k in known]}]}, "known_tic.json")
qk = sectors([(int(r["ID"]), r["ra"], r["dec"]) for r in kx], "known")
qt = sectors([(t["tic"], t["ra"], t["dec"]) for t in out], "targets")
for t in out:
    t["sectors"] = qt.get(t["tic"], [])
json.dump(out, open(OUT / "targets.json", "w"), indent=0); json.dump({str(k): qk.get(k, []) for k in known}, open(OUT / "controls.json", "w"), indent=0)
N = [len(t["sectors"]) for t in out]
print("targets with sector 56+ images", sum(v > 0 for v in N), "cool", sum(t["cool"] and len(t["sectors"]) > 0 for t in out), "files", sum(N), "cool files", sum(len(t["sectors"]) for t in out if t["cool"]),
      "stars with >=2 sectors", sum(v > 1 for v in N), "controls with QLP", sum(bool(v) for v in qk.values()), "files", sum(map(len, qk.values())), "max sector", max(max(v) for v in qt.values()))
