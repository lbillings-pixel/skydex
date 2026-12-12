"""Positive controls for the rotation analysis: published rotation periods of the known asteroids in the sample.

Queries JPL SBDB (physical parameters: rot_per, its reference, H, albedo and diameter where present) for every
published track matched to a known asteroid. Results go into the pre-registration (docs/04_prereg_rotation.md
section 2) before any light curve exists.

Usage: python -I rot_controls.py <published_catalog.csv> <out dir> <cache dir>
"""
import json
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests

URL = "https://ssd-api.jpl.nasa.gov/sbdb.api"
HDR = {"User-Agent": "skydex-analysis/0.1"}


def designation(name):
    """'58170 (1990 SB5)' -> '58170'; '(2013 PH38)' -> '2013 PH38'; a bare provisional designation such as '2021 QS12' stays whole
    (its leading year must not be read as a number)."""
    m = re.match(r"\s*(\d+)\s*\(", str(name))
    return m.group(1) if m else str(name).strip().strip("()").strip()


def query(sstr, cache):
    f = cache / (re.sub(r"[^A-Za-z0-9]", "_", sstr) + ".json")
    if f.exists():
        return json.load(open(f))
    for k in range(5):
        r = requests.get(URL, params={"sstr": sstr, "phys-par": "1"}, headers=HDR, timeout=60)
        if r.status_code == 200:
            j = r.json()
            json.dump(j, open(f, "w"))
            time.sleep(1.0)
            return j
        time.sleep(15 * (k + 1))
    raise RuntimeError(f"SBDB failed for {sstr}: {r.status_code}")


def main():
    pub, out, cache = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    cache.mkdir(parents=True, exist_ok=True)
    P = pd.read_csv(pub)
    K = P[(P.tier == "pixel-confirmed") & P.known_name.notna()]
    rows = []
    for r in K.itertuples():
        d = designation(r.known_name)
        j = query(d, cache)
        full = j.get("object", {}).get("fullname", "")
        if d not in full:
            raise RuntimeError(f"SBDB returned {full!r} for {d!r}")
        phys = {p["name"]: p for p in j.get("phys_par", [])}
        g = lambda k, f="value": phys.get(k, {}).get(f)  # noqa: E731
        rows.append({"oid": r.oid, "known_name": r.known_name, "sstr": d, "mag_mean_AB": r.mag_mean,
                     "rot_per_h": g("rot_per"), "rot_per_ref": g("rot_per", "ref"), "rot_per_notes": g("rot_per", "notes"),
                     "H": g("H"), "albedo": g("albedo"), "diameter_km": g("diameter"), "diameter_ref": g("diameter", "ref")})
    R = pd.DataFrame(rows)
    R.to_csv(out / "rot_known_sbdb_phys.csv", index=False)
    C = R[R.rot_per_h.notna()]
    print(f"{len(R)} known objects queried; {len(C)} with a published rotation period")
    print(C[["oid", "known_name", "mag_mean_AB", "rot_per_h", "rot_per_ref"]].to_string(index=False))
    print("with albedo/diameter:", int(R.albedo.notna().sum()), int(R.diameter_km.notna().sum()))


if __name__ == "__main__":
    main()
