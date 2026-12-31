"""UKIDSS GPS DR11PLUS sources with a K detection, small boxes over the Roman mosaic; raw replies kept, restartable, 1 s apart.
usage: getukidss.py <tools dir> <MAST listing json> <out dir> [max boxes]"""
import sys, json, math, time, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch

SD, SR = 0.10, 0.14
C = ("sourceID,ra,dec,epoch,priOrSec,frameSetID,jAperMag3,jAperMag3Err,jppErrBits,hAperMag3,hAperMag3Err,hppErrBits,"
     "k_1AperMag3,k_1AperMag3Err,k_1ppErrBits,k_1Class,k_1Ell,k_1Xi,k_1Eta,k_1AperMag1,k_1AperMag4,"
     "k_2AperMag3,k_2AperMag3Err,k_2ppErrBits,k_2Class,k_2Ell,k_2Xi,k_2Eta,k_2AperMag1,k_2AperMag4,muRa,muDec,sigMuRa,sigMuDec")
R = [r for r in json.load(open(sys.argv[2])) if r["productLevel"] == "1, 2, 4" and r["optical_element"] == "F213"]
O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); lim = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
box = set()
for r in R:
    v = list(map(float, r["s_region"].split("ICRS")[1].split())); a, d = v[::2], v[1::2]
    for j in range(math.floor(min(d) / SD), math.floor(max(d) / SD) + 1):
        for i in range(math.floor(min(a) / SR), math.floor(max(a) / SR) + 1):
            box.add((j, i))
box = sorted(box); print(len(box), "boxes,", sum((O / f"b_{j}_{i}.csv").exists() for j, i in box), "here", flush=True)
n = rows = 0; t0 = time.time()
for j, i in box:
    f = O / f"b_{j}_{i}.csv"
    if f.exists():
        continue
    if n >= lim:
        break
    q = (f"SELECT {C} FROM UKIDSSDR11PLUS.gpsSource WHERE ra>={i*SR:.4f} AND ra<{(i+1)*SR:.4f} AND dec>={j*SD:.4f} AND dec<{(j+1)*SD:.4f} "
         "AND (k_1AperMag3>0 OR k_2AperMag3>0)")
    t1 = time.time()
    b = fetch.get("http://tap.roe.ac.uk/wsa/sync?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "200000", "QUERY": q}), timeout=180)
    head = b[:400].decode("utf-8", "replace")
    if "sourceID" not in head.splitlines()[0]:
        (O / f"bad_{j}_{i}.txt").write_bytes(b); print("BAD REPLY", j, i, head[:200], flush=True); raise SystemExit(2)
    k = b.count(b"\n") - 1
    if k >= 199999:
        print("ROW LIMIT", j, i, flush=True); raise SystemExit(2)
    p = f.with_suffix(".tmp"); p.write_bytes(b); p.replace(f); n += 1; rows += k
    if n <= 5 or n % 50 == 0:
        print(n, f.name, k, "rows", round(time.time() - t1, 1), "s; total", rows, round((time.time() - t0) / n, 1), "s each", flush=True)
    time.sleep(1)
print("DONE" if n < lim else "LIMIT", n, rows, flush=True)
