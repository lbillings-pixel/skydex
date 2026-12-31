"""Date of each K epoch of every UKIDSS GPS frame set of the field: gpsMergeLog (which image is K epoch 1, 2) and Multiframe (when it was taken). Raw replies kept.
usage: getkdates.py <tools dir> <box dir> <out csv>"""
import sys, csv, io, glob, time, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
B, O = Path(sys.argv[2]), Path(sys.argv[3])


def ask(q, f, first):
    p = O.parent / f
    if not p.exists():
        b = fetch.get("http://tap.roe.ac.uk/wsa/sync?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "100000", "QUERY": q}), timeout=180)
        if first.lower() not in b[:300].decode("utf-8", "replace").splitlines()[0].lower():
            (O.parent / ("bad_" + f)).write_bytes(b); raise SystemExit("BAD REPLY " + b[:400].decode("utf-8", "replace"))
        p.write_bytes(b); time.sleep(1)
    return [{k.strip().lower(): v.strip() for k, v in r.items()} for r in csv.DictReader(io.StringIO(p.read_text("utf-8", "replace")))]


used = set()
for f in glob.glob(str(B / "b_*.csv")):
    used |= {r["frameSetID"].strip() for r in csv.DictReader(open(f))}
used = sorted(used); L = {}
for i in range(0, len(used), 60):
    for r in ask(f"SELECT frameSetID,ra,dec,k_1mfID,k_1eNum,k_2mfID,k_2eNum FROM UKIDSSDR11PLUS.gpsMergeLog WHERE frameSetID IN ({','.join(used[i:i + 60])})", f"mergelog_{i}.csv", "frameSetID"):
        L[r["framesetid"]] = r
ids = sorted({int(r[k]) for r in L.values() for k in ("k_1mfid", "k_2mfid") if int(r[k]) > 0}); M = {}
for i in range(0, len(ids), 60):
    for r in ask(f"SELECT multiframeID,mjdObs,fileName FROM UKIDSSDR11PLUS.Multiframe WHERE multiframeID IN ({','.join(map(str, ids[i:i + 60]))})", f"multiframe_{i}.csv", "multiframeID"):
        M[int(r["multiframeid"])] = r
y = lambda k: f"{2000 + (float(M[int(k)]['mjdobs']) - 51544.5) / 365.25:.4f}" if int(k) in M else ""
with open(O, "w", newline="") as h:
    w = csv.writer(h); w.writerow(["fs", "ra", "dec", "y1", "y2", "mf1", "mf2"]); [w.writerow([s, r["ra"], r["dec"], y(r["k_1mfid"]), y(r["k_2mfid"]), r["k_1mfid"], r["k_2mfid"]]) for s, r in sorted(L.items())]
print("DONE frame sets used", len(used), "found", len(L), "K images", len(ids), "dated", len(M), "| only epoch 1:", sum(int(r["k_1mfid"]) > 0 and int(r["k_2mfid"]) <= 0 for r in L.values()), "| only epoch 2:", sum(int(r["k_2mfid"]) > 0 and int(r["k_1mfid"]) <= 0 for r in L.values()))
