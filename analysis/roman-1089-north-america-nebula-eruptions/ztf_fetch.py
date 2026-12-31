"""ZTF light curves (IRSA, all releases so far) within 1.5 arcsec of each target, one request per target; raw replies kept, restartable.
usage: ztf_fetch.py <tools dir> <targets.csv: name,ra,dec> <out dir>"""
import sys, csv, time, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); n = 0
for i, t in enumerate(csv.DictReader(open(sys.argv[2]))):
    f = O / f"z_{i}.csv"
    if f.exists():
        continue
    b = fetch.get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?" + urllib.parse.urlencode({"POS": f"CIRCLE {float(t['ra']):.6f} {float(t['dec']):.6f} {1.5 / 3600:.6f}", "BAD_CATFLAGS_MASK": "32768", "FORMAT": "CSV"}), timeout=300)
    if not b.startswith(b"oid,"):
        (O / f"bad_{i}.txt").write_bytes(b); print("BAD REPLY", t["name"], b[:200], flush=True); continue
    f.write_bytes(b); n += 1; print(i, t["name"], b.count(b"\n") - 1, "rows", flush=True); time.sleep(1)
print("DONE", n)
