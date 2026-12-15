"""Control follow-up: what are the 1062 Stage A selections that are not Cao et al. candidates?
Matches this run's 1062 stageA.csv to Cao et al.'s stageA_all.csv (all their stage-A sources with outcome and the
failed stage-B tests) and catalog.csv (their final list), within 0.5 arcsec. Purity of the three-band selection
against the six-band one is the fraction of our selections that Cao kept.

Usage: python -I purity_1062.py <sel_1062 dir> <cao stageA_all.csv> <cao catalog.csv> <out csv>
"""
import json
import sys

import numpy as np
import pandas as pd


def nearest(ra, dec, t):
    s = np.hypot((t.ra.values - ra) * np.cos(np.radians(dec)), t.dec.values - dec) * 3600
    j = int(np.argmin(s))
    return j, float(s[j])


def main():
    ours = pd.read_csv(sys.argv[1] + "/stageA.csv")
    sa = pd.read_csv(sys.argv[2]); sa = sa[sa.field == "edfs1062"].reset_index(drop=True)
    cat = pd.read_csv(sys.argv[3]); cat = cat[cat.field == "edfs1062"].reset_index(drop=True)
    btests = [c for c in sa.columns if c.startswith("B") and c[1:].isdigit()]
    rows = []
    for _, o in ours.iterrows():
        j, s = nearest(o.ra_A, o.dec_A, sa)
        k, s2 = nearest(o.ra_A, o.dec_A, cat)
        r = {"ra": o.ra_A, "dec": o.dec_A, "m129": round(o.m129_A, 2), "c_A": round(o.c_A, 2), "c_B": round(o.c_B, 2),
             "in_cao_final": s2 <= 0.5, "in_cao_stageA": s <= 0.5}
        if s <= 0.5:
            x = sa.iloc[j]
            r.update({"cao_outcome": x.outcome, "cao_failed": ",".join(b for b in btests if str(x[b]) == "False"),
                      "cao_m_f106": x.m_f106, "cao_m_f158": x.m_f158, "cao_type": x.type_best, "cao_note": str(x.note)[:160]})
        rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(sys.argv[4], index=False)
    summ = {"ours": len(res), "in_cao_final": int(res.in_cao_final.sum()), "in_cao_stageA_only": int((res.in_cao_stageA & ~res.in_cao_final).sum()),
            "not_in_cao_stageA": int((~res.in_cao_stageA).sum()),
            "purity_vs_cao_final": round(float(res.in_cao_final.mean()), 3)}
    print(json.dumps(summ, indent=1))
    print(res[~res.in_cao_final].drop(columns=["ra", "dec"]).to_string())


if __name__ == "__main__":
    main()
