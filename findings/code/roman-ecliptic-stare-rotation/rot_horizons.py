"""Rotation results (stage R6, section 7.2): heliocentric distance r, Roman-centred distance Delta and phase angle
of the 54 known objects from JPL Horizons (observer Roman, 500@-211) at the middle of the 13.85 h stare.
Reads no photometry. Writes outputs/rotation_results/known_horizons.csv.

Usage: python -I rot_horizons.py <rot_known_sbdb_phys.csv> <k_exposures.csv> <out.csv>
"""
import sys
import time
from pathlib import Path

import pandas as pd
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "_common"))
from romankit import horizons  # noqa: E402


def main():
    K = pd.read_csv(sys.argv[1])
    E = pd.read_csv(sys.argv[2])
    t0 = Time(E.start.min(), scale="utc")
    t1 = Time(E.start.max(), scale="utc") + E.exptime.iloc[-1] / 86400
    jd = float((t0.jd + t1.jd) / 2)
    rows = []
    for r in K.itertuples():
        s = str(r.sstr).strip()
        cmd = f"{s};" if s.isdigit() else f"DES={s};"
        try:
            ln = horizons.observer(cmd, [jd], quantities="19,20,24")[0]
            # CSV: date, (solar/lunar flags), r, rdot, delta, deldot, S-T-O
            v = [x for x in ln[1:] if x not in ("", "*", "C", "N", "A", "m")]
            num = []
            for x in v:
                try:
                    num.append(float(x))
                except ValueError:
                    pass
            rows.append({"oid": r.oid, "sstr": s, "jd_mid": jd, "r_au": num[0], "Delta_au": num[2], "phase_deg": num[4]})
        except Exception as e:  # noqa: BLE001
            rows.append({"oid": r.oid, "sstr": s, "jd_mid": jd, "error": str(e)[:200]})
        time.sleep(0.3)
    out = Path(sys.argv[3])
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False)
    D = pd.DataFrame(rows)
    print(len(D), "objects;", int(D.get("error", pd.Series(dtype=str)).notna().sum()), "errors")


if __name__ == "__main__":
    main()
