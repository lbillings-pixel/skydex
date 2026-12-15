"""B2 (reported only): Gaia DR3 sources with G < 16 within 60 arcsec of BPS CS 22959-0126, ESA TAP, raw reply kept.
Usage: python -I gaia_neighbours.py <loop/tools> <raw .csv> <out .json>"""
import csv
import io
import json
import math
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import fetch  # noqa: E402

SID, RA, DEC = 6438147116190958720, 284.70563, -64.76200
q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, phot_rp_mean_mag FROM gaiadr3.gaia_source "
     f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, {60/3600})) AND phot_g_mean_mag < 16")
url = "https://gea.esac.esa.int/tap-server/tap/sync?" + urllib.parse.urlencode(
    {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
b = fetch.get(url, timeout=300)
Path(sys.argv[2]).write_bytes(b)
rows = list(csv.DictReader(io.StringIO(b.decode("utf-8"))))
assert any(int(r["source_id"]) == SID for r in rows), "positive control: the star itself must be returned"
out = []
for r in rows:
    dra = (float(r["ra"]) - RA) * math.cos(math.radians(DEC)) * 3600
    ddec = (float(r["dec"]) - DEC) * 3600
    out.append({"source_id": int(r["source_id"]), "sep_arcsec": round(math.hypot(dra, ddec), 1),
                "G": round(float(r["phot_g_mean_mag"]), 2),
                "RP": round(float(r["phot_rp_mean_mag"]), 2) if r["phot_rp_mean_mag"] else None})
out.sort(key=lambda x: x["sep_arcsec"])
json.dump({"query": q, "sources": out}, open(sys.argv[3], "w", encoding="utf-8"), indent=1)
for o in out:
    print(o)
