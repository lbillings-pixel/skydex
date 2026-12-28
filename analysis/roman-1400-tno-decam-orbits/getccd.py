"""Fetch the planned DECam detectors: one request per exposure for all the detectors any object needs (primary header + those), controls' exposures first,
then split into one file per detector. Restartable. usage: getccd.py <loop/tools> <plan.json> <out dir> [object id ...]"""
import collections, json, sys, time, urllib.error
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch
P = json.load(open(sys.argv[2])); out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True); ctl = ["R1400-S084", "R1400-K004"]; A = collections.defaultdict(set); F = set(); only = sys.argv[4:]
for i, v in P.items():
    if len({int(r["utc"] - .2) for r in v}) < 5 or (only and i not in only): continue  # fewer than 5 nights: not testable by the rules
    for r in v: A[r["md5"]].add(r["hdu"]); F |= {r["md5"]} if i in ctl else set()
def split(b):
    """the file's header-data units as byte strings"""
    u, i = [], 0
    while i < len(b):
        j, h = i, {}
        while True:
            k = b[j:j + 2880].decode("latin1"); j += 2880; c = [k[q:q + 80] for q in range(0, 2880, 80)]; h.update({x[:8].strip(): x[10:].split("/")[0].strip() for x in c if x[8:10] == "= "})
            if any(x.rstrip() == "END" for x in c): break
            if j >= len(b): raise ValueError("truncated header")
        n = int(h.get("NAXIS", 0)); s = 0
        if n:
            s = abs(int(h["BITPIX"])) // 8
            for q in range(1, n + 1): s *= int(h[f"NAXIS{q}"])
            s += int(h.get("PCOUNT", 0))
        e = j + (s + 2879) // 2880 * 2880
        if e > len(b): raise ValueError("truncated data")
        u.append(b[i:e]); i = e
    return u
todo = sorted(A, key=lambda m: (m not in F, m)); print(len(todo), "exposures,", sum(map(len, A.values())), "detectors", flush=True); t0, n, bad = time.time(), 0, []
for m in todo:
    need = sorted(h for h in A[m] if not (out / f"{m}_{h}.fits.fz").exists())
    if not need: continue
    f = out / "bundle" / f"{m}.fits"
    try: fetch.download(f"https://astroarchive.noirlab.edu/api/retrieve/{m}/?hdus=" + ",".join(map(str, [0] + need)), f); u = split(f.read_bytes()); assert len(u) == len(need) + 1, (len(u), need)
    except (urllib.error.HTTPError, ValueError, AssertionError) as e:
        bad.append([m, need, repr(e)[:200]]); print("BAD", m, repr(e)[:200], flush=True); f.unlink(missing_ok=True)
        if len(bad) > 20: raise SystemExit("too many failures")
        continue
    for h, x in zip(need, u[1:]): t = out / f"{m}_{h}.part"; t.write_bytes(u[0] + x); t.replace(out / f"{m}_{h}.fits.fz")
    f.unlink(); n += 1
    if n % 20 == 0: print(n, "exposures", round((time.time() - t0) / n, 1), "s each", flush=True)
json.dump(bad, open(out.parent / f"{Path(sys.argv[2]).stem}_bad.json", "w")); print("DONE", n, "bad", len(bad))
