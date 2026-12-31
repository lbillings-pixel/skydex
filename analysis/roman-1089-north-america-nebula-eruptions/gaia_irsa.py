"""Gaia DR3 stars of the field with a proper motion above 50 mas/yr from IRSA (gaia_dr3_source), in overlapping boxes that cover the Roman footprint; raw replies kept, restartable.
Checked star by star against the boxes the Cape Town VizieR copy delivered (gaia_pm.py). usage: gaia_irsa.py <tools dir> <MAST listing json> <raw dir> <Cape Town raw dir> <out csv>"""
import sys, csv, io, json, math, time, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
C = ["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "phot_g_mean_mag", "phot_rp_mean_mag", "ruwe"]; N = ["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "g", "rp", "ruwe"]
O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); A, D = [], []
for r in json.load(open(sys.argv[2])):
    if r["productLevel"] == "1, 2, 4" and r["optical_element"] == "F213":
        v = list(map(float, r["s_region"].split("ICRS")[1].split())); A += v[::2]; D += v[1::2]
m = .03; a0, a1, d0, d1 = min(A) - m / .7, max(A) + m / .7, min(D) - m, max(D) + m; na, nd = math.ceil((a1 - a0) / .5), math.ceil((d1 - d0) / .8); sa, sd = (a1 - a0) / na, (d1 - d0) / nd; S = {}; print(f"footprint RA {min(A):.3f} {max(A):.3f} Dec {min(D):.3f} {max(D):.3f}; {na} x {nd} boxes", flush=True)
for i in range(na):
    for j in range(nd):
        f = O / f"g_{i}_{j}.csv"; ra, de = a0 + (i + .5) * sa, d0 + (j + .5) * sd; w = sa * math.cos(math.radians(de - sd / 2)) * 1.02
        if not f.exists():
            t0 = time.time(); q = f"SELECT {','.join(C)} FROM gaia_dr3_source WHERE CONTAINS(POINT('ICRS',ra,dec),BOX('ICRS',{ra:.5f},{de:.5f},{w:.5f},{sd * 1.02:.5f}))=1 AND (pmra*pmra+pmdec*pmdec)>2500"
            b = fetch.get("https://irsa.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "100000", "QUERY": q}), timeout=300)
            if not b.startswith(b"source_id,") or b.count(b"\n") < 2:
                (O / f"bad_{i}_{j}.txt").write_bytes(b); raise SystemExit(f"BAD REPLY {i} {j}: {b[:200]}")
            f.write_bytes(b); print(i, j, b.count(b"\n") - 1, round(time.time() - t0, 1), "s", flush=True); time.sleep(1)
        S.update({r["source_id"]: r for r in csv.DictReader(io.StringIO(f.read_text()))})
Path(sys.argv[5]).write_text(",".join([*N, "ref_epoch"]) + "\n" + "\n".join(",".join([r[c] for c in C] + ["2016.0"]) for r in S.values()) + "\n"); V = {}
for f in Path(sys.argv[4]).glob("v_*.tsv"):
    T = [l.split("\t") for l in f.read_text("utf-8", "replace").splitlines() if l and l[0] != "#"]; H = [x.strip() for x in T[0]] if T else []; V.update({r[H.index("Source")].strip(): (float(r[H.index("RA_ICRS")]), float(r[H.index("DE_ICRS")]), float(r[H.index("pmRA")]), float(r[H.index("pmDE")])) for r in T[3:]})
inside = {k: v for k, v in V.items() if a0 < v[0] < a1 and d0 < v[1] < d1}; miss = [k for k in inside if k not in S]; df = max(abs(float(S[k]["pmra"]) - v[2]) + abs(float(S[k]["pmdec"]) - v[3]) for k, v in inside.items() if k in S)
print("DONE", len(S), "stars, above 100 mas/yr", sum(math.hypot(float(r["pmra"]), float(r["pmdec"])) > 100 for r in S.values()), "| Cape Town stars inside", len(inside), "missing here", len(miss), "largest motion difference", df)
