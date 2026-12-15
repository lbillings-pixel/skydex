"""B2b (amendment A8, added after the prior-claim check found Gaia DR3 sources about 1.9 arcsec from two survivors at rounded
positions): Gaia DR3 (I/355/gaiadr3, CfA VizieR asu-tsv) cone 5 arcsec around each surviving source at full precision,
positions moved from Gaia epoch 2016.0 to the Roman epoch with Gaia proper motions where given. A T dwarf at F129 ~ 20 has
G ~ 24 or fainter (G - J > 4), far below Gaia's limit, so a Gaia source within 0.5 arcsec rejects (an optical veto like V1).
Positive control: a box near the first survivor; one stored row must come back from a 1 arcsec cone at its own position.

Usage: python -I b2b_gaia.py <fetch tools dir> <stageB csv> <b3 csv (roman_epoch)> <raw dir> <out csv>
"""
import sys
import time
import urllib.parse
from pathlib import Path

import numpy as np
import pandas as pd

URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
COLS = "Source,RA_ICRS,DE_ICRS,Gmag,pmRA,pmDE,Plx"


def q(fetch, ra, dec, raw, rs=None, bm=None):
    p = {"-source": "I/355/gaiadr3", "-c": f"{ra:.7f} {dec:+.7f}", "-out": COLS, "-out.max": "500"}
    p["-c.rs" if rs else "-c.bm"] = str(rs or bm)
    for attempt in range(2):
        try:
            b = fetch.get(URL + "?" + urllib.parse.urlencode(p), timeout=180)
            break
        except Exception as e:
            raw.with_suffix(f".error{attempt}.txt").write_text(f"{type(e).__name__}: {e}")
            b = None
            time.sleep(5)
    if b is None:
        return None
    raw.write_bytes(b)
    t = b.decode("utf-8", "replace")
    lines = t.splitlines()
    if "#INFO\trequest=" not in t or "I/355" not in t or not any(l.startswith("---") for l in lines):
        return None
    data = [l for l in lines if l and not l.startswith("#")]
    hdr = data[0].split("\t")
    time.sleep(1)
    return [dict(zip(hdr, l.split("\t"))) for l in data[3:]]


def main():
    sys.path.insert(0, sys.argv[1])
    import fetch
    sb = pd.read_csv(sys.argv[2])
    ep = float(pd.read_csv(sys.argv[3]).roman_epoch.median())
    raw = Path(sys.argv[4]); raw.mkdir(parents=True, exist_ok=True)
    s = sb[sb.survives].reset_index(drop=True)
    box = q(fetch, s.ra_A[0], s.dec_A[0], raw / "control_box.tsv", rs=60)
    ok = False
    if box:
        r0 = box[len(box) // 2]
        back = q(fetch, float(r0["RA_ICRS"]), float(r0["DE_ICRS"]), raw / "control_cone.tsv", rs=1)
        ok = bool(back) and any(b["Source"] == r0["Source"] for b in back)
    rows = []
    for _, r in s.iterrows():
        rec = {"idx": int(r.idx), "tier": int(r.tier), "m129_A": round(r.m129_A, 2), "control_ok": ok}
        g = q(fetch, r.ra_A, r.dec_A, raw / f"c{int(r.idx):03d}_gaia.tsv", rs=5) if ok else None
        rad = 5
        if ok and g is None:
            # an empty 5 arcsec reply cannot be told from a cut-short one; a 20 arcsec cone with rows proves the query works
            g, rad = q(fetch, r.ra_A, r.dec_A, raw / f"c{int(r.idx):03d}_gaia_20as.tsv", rs=20), 20
        rec["cone_arcsec"] = rad
        if g is None:
            rec["gaia"] = "not checked"; rows.append(rec); continue
        best = None
        for x in g:
            ra, de = float(x["RA_ICRS"]), float(x["DE_ICRS"])
            try:
                pra, pde = float(x["pmRA"]), float(x["pmDE"])
            except ValueError:
                pra = pde = 0.0
            dt = ep - 2016.0
            ra += pra * dt / 3.6e6 / np.cos(np.radians(de)); de += pde * dt / 3.6e6
            sep = float(np.hypot((ra - r.ra_A) * np.cos(np.radians(r.dec_A)), de - r.dec_A) * 3600)
            if best is None or sep < best[0]:
                best = (sep, x["Source"], x["Gmag"], x.get("Plx", ""))
        rec["n_gaia_cone"] = len(g)
        if best:
            rec.update({"gaia_sep": round(best[0], 2), "gaia_source": best[1], "gaia_G": best[2], "gaia_plx": best[3]})
        rec["reject_gaia"] = bool(best and best[0] <= 0.5)
        rec["gaia"] = "match within 0.5 arcsec" if rec["reject_gaia"] else "none within 0.5 arcsec"
        rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(sys.argv[5], index=False)
    print("control ok:", ok)
    print(out.to_string())


if __name__ == "__main__":
    main()
