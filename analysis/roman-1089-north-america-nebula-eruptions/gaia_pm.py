"""Gaia DR3 stars of the field with a proper motion above 50 mas/yr from the Cape Town VizieR copy (I/355), in overlapping boxes; raw replies kept, restartable.
A reply counts only if it carries the position echo (and, for a whole tile, at least one row); a box that stays empty is asked for again in quarters.
(The RA and Dec range form of the query comes back empty without an error: centre and size are used.) usage: gaia_pm.py <tools dir> <raw dir> <out csv>"""
import sys, time, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
C = {"Source": "source_id", "RA_ICRS": "ra", "DE_ICRS": "dec", "pmRA": "pmra", "pmDE": "pmdec", "Plx": "parallax", "e_Plx": "parallax_error", "Gmag": "g", "RPmag": "rp", "RUWE": "ruwe"}
O = Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); L = []


def ask(name, ra, de, w, h, depth=0):
    """rows of one box; w, h in degrees on the sky"""
    f = O / f"v_{name}.tsv"
    if not f.exists():
        q = [("-source", "I/355/gaiadr3"), ("-out", ",".join(C)), ("-out.max", "20000"), ("-c", f"{ra:.4f} {de:.4f}"), ("-c.bd", f"{w:.3f}x{h:.3f}"), ("PM", ">50")]
        for wait in (30, 0):
            t0 = time.time(); b = fetch.get("https://vizier.idia.ac.za/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=300); ok = b"#INFO\t-c=" in b and (depth > 0 or any(l[:1].isdigit() for l in b.decode("utf-8", "replace").splitlines()))
            print(name, len(b), "bytes", round(time.time() - t0, 1), "s", "" if ok else "BARE", flush=True); time.sleep(1 if ok else wait)
            if ok:
                break
        if not ok:
            if depth >= 3:
                raise SystemExit(f"BAD REPLY {name}: stays empty in small boxes too")
            c = .25 * w / __import__("math").cos(__import__("math").radians(de)); return [r for k, (a, d) in enumerate(((-1, -1), (-1, 1), (1, -1), (1, 1))) for r in ask(f"{name}_{k}", ra + a * c, de + d * h / 4, w / 2 * 1.04, h / 2 * 1.04, depth + 1)]
        f.write_bytes(b)
    T = [l.split("\t") for l in f.read_text("utf-8", "replace").splitlines() if l and l[0] != "#"]
    if len(T) < 4:
        return []
    head = [x.strip() for x in T[0]]; return [[q[head.index(c)].strip() for c in C] + ["2016.0"] for q in T[3:]]


for i in range(12):
    for j in range(5):
        r = ask(f"{i}_{j}", 311.8 + i * .5 + .25, 42.3 + j * .84 + .42, .40, .88); print(i, j, len(r), flush=True); L += r
u = {q[0]: q for q in L}; Path(sys.argv[3]).write_text(",".join([*C.values(), "ref_epoch"]) + "\n" + "\n".join(",".join(q) for q in u.values()) + "\n"); print("DONE", len(u))
