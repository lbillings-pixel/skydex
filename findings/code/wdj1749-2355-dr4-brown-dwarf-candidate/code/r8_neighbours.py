"""R8 (descriptive): DR4 gaia_source rows within 5 arcsec of each target (the target included)."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import tap  # noqa: E402

T = {4068499305485306240: (267.398880, -23.917465), 591040864898749312: (139.012040, 10.185906),
     4466388790929771904: (248.674763, 17.609310), 6404417771644764160: (334.953641, -65.491328),
     2394366515727615104: (355.811114, -16.995863)}
os.makedirs("short_period/out", exist_ok=True)
rows = []
for sid, (ra, dec) in T.items():
    f = f"short_period/out/cone_{sid}.csv"
    if not os.path.exists(f):
        tap.sync(f"SELECT * FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
                 f"CIRCLE('ICRS', {ra}, {dec}, {5 / 3600}))", f)
    d = pd.read_csv(f)
    d["target"] = sid
    d["sep_arcsec"] = ((d.ra - ra) ** 2 * __import__("numpy").cos(__import__("numpy").radians(dec)) ** 2
                       + (d.dec - dec) ** 2) ** 0.5 * 3600
    rows.append(d)
    print(sid, len(d), "sources within 5 arcsec", flush=True)
pd.concat(rows).to_csv("short_period/out/r8_cones.csv", index=False)
