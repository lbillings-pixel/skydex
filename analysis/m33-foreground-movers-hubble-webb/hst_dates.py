"""All public Hubble exposures that contain each star of the first count (CADC CAOM2 table service). usage: hst_dates.py <tools dir> <first_count.json> <out dir>"""
import csv
import io
import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch

O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True)
for c in json.load(open(sys.argv[2])):
    q = ("SELECT o.observationID, o.proposal_id, o.instrument_name, p.energy_bandpassName, p.time_bounds_lower, p.time_exposure, p.productID FROM caom2.Plane AS p JOIN caom2.Observation AS o ON p.obsID = o.obsID "
         f"WHERE o.collection = 'HST' AND INTERSECTS(CIRCLE('ICRS', {c['ra']:.6f}, {c['dec']:.6f}, 0.00005), p.position_bounds) = 1")
    f = O / f"hst_{c['row']}.csv"
    if not f.exists(): f.write_bytes(fetch.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync?" + urllib.parse.urlencode({"LANG": "ADQL", "FORMAT": "csv", "QUERY": q}), timeout=300))
    t = f.read_text(); R = list(csv.DictReader(io.StringIO(t))); print(c["type"], c["row"], "planes", len(R)); S = {}
    if not R: print(t[:300])
    for r in R:
        k = {x.lower(): v for x, v in r.items()}
        if not k["time_bounds_lower"]: continue
        S.setdefault((k["proposal_id"], k["instrument_name"], k["energy_bandpassname"]), set()).add(round(float(k["time_bounds_lower"]), 1))
    for k, v in sorted(S.items(), key=lambda z: min(z[1])): print("   ", *k, [round(2000 + (m - 51544.5) / 365.25, 3) for m in sorted(v)][:8])
