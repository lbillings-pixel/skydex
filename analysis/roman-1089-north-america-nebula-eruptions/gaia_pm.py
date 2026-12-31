"""Gaia DR3 stars of the field with a proper motion above 50 mas/yr from the Cape Town VizieR copy (I/355), in tiles; raw replies kept, restartable.
A tile counts only if the reply carries the position echo and at least one row. usage: gaia_pm.py <tools dir> <raw dir> <out csv> [max tiles]"""
import sys, time, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
C = {"Source": "source_id", "RA_ICRS": "ra", "DE_ICRS": "dec", "pmRA": "pmra", "pmDE": "pmdec", "Plx": "parallax", "e_Plx": "parallax_error", "Gmag": "g", "RPmag": "rp", "RUWE": "ruwe"}
O = Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); L = []; n = 0; lim = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
for i in range(12):
    for j in range(5):
        f = O / f"v_{i}_{j}.tsv"; a, d = 311.8 + i * .5, 42.3 + j * .84
        if not f.exists():
            if n >= lim:
                raise SystemExit("limit")
            t0 = time.time(); q = [("-source", "I/355/gaiadr3"), ("-out", ",".join(C)), ("-out.max", "20000"), ("-c", f"{a + .25:.3f} {d + .42:.3f}"), ("-c.bd", "0.40x0.88"), ("PM", ">50")]  # overlapping boxes; the RA and Dec range form comes back empty without an error
            for w in (60, 180, 0):  # an empty or bare reply is asked for again, twice at most
                b = fetch.get("https://vizier.idia.ac.za/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=300)
                if b"#INFO\t-c=" in b:
                    break
                print("bare reply", i, j, len(b), "bytes; waiting", w, "s", flush=True); time.sleep(w)
            if b"#INFO\t-c=" not in b or not any(l[:1].isdigit() for l in b.decode("utf-8", "replace").splitlines()):
                (O / f"bad_{i}_{j}.txt").write_bytes(b); print("BAD REPLY (no position echo or no rows)", i, j, flush=True); raise SystemExit(2)
            f.write_bytes(b); n += 1; print("time", round(time.time() - t0, 1), flush=True); time.sleep(1)
        T = [l.split("\t") for l in f.read_text("utf-8", "replace").splitlines() if l and l[0] != "#"]; h = [x.strip() for x in T[0]] if T else []; r = [[x.strip() for x in q] for q in T[3:]]; print(i, j, len(r), flush=True)
        L += [[q[h.index(c)] for c in C] + ["2016.0"] for q in r]
u = {q[0]: q for q in L}; Path(sys.argv[3]).write_text(",".join([*C.values(), "ref_epoch"]) + "\n" + "\n".join(",".join(q) for q in u.values()) + "\n"); print("DONE", len(u))
