"""Positive control on program 1062 (docs/prereg.md): PC1 the known T7 WISEA J035231.80-491059.4 is selected;
PC2 recall of the Cao et al. edfs1062 candidates that have F129 S/N >= 10 in both passes here.
Positions of both come from Cao et al.'s catalog.csv (Roman positions; Skydex origin/main 6f902bfe).

Usage: python -I control_1062.py <select out dir for 1062> <cao catalog.csv> <out json>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def sep_arcsec(ra1, dec1, ra2, dec2):
    return np.hypot((ra1 - ra2) * np.cos(np.radians(dec2)), dec1 - dec2) * 3600.0


def main():
    odir, cao_path, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    pairs = pd.read_parquet(odir / "pairs.parquet")
    stage = pd.read_csv(odir / "stageA.csv")
    cao = pd.read_csv(cao_path)
    cao = cao[cao.field == "edfs1062"].reset_index(drop=True)
    rules = ["D1", "D2", "Q1", "Q2", "K1", "K2", "V1"]
    rows = []
    for _, r in cao.iterrows():
        sp = sep_arcsec(pairs.ra_A.values, pairs.dec_A.values, r.ra, r.dec)
        j = int(np.argmin(sp)) if len(sp) else -1
        rec = {"name": r["name"], "status": r.status, "cao_m_f129": r.m_f129, "nearest_pair_arcsec": float(sp[j]) if j >= 0 else None}
        if j >= 0 and sp[j] <= 0.5:
            p = pairs.iloc[j]
            rec.update({"in_pairs": True, "m129_A": p.m129_A, "c_A": p.c_A, "c_B": p.c_B, "sig_c_A": p.sig_c_A,
                        "failed_A": [k for k in rules if not p[f"{k}_A"]], "failed_B": [k for k in rules if not p[f"{k}_B"]]})
        else:
            rec["in_pairs"] = False
        ss = sep_arcsec(stage.ra_A.values, stage.dec_A.values, r.ra, r.dec) if len(stage) else np.array([])
        rec["selected"] = bool(len(ss) and ss.min() <= 0.5)
        rows.append(rec)
    res = pd.DataFrame(rows)
    known = res[res.status == "known"]
    newc = res[res.status != "known"]
    elig = newc[newc.in_pairs]
    summary = {
        "PC1_known_T7": known.to_dict("records"),
        "PC1_pass": bool(len(known) and known.selected.all()),
        "PC2_cao_edfs1062_total": int(len(newc)),
        "PC2_with_both_pass_SN10_pair": int(len(elig)),
        "PC2_selected": int(elig.selected.sum()),
        "PC2_recall": round(float(elig.selected.mean()), 3) if len(elig) else None,
        "PC2_failed_rule_counts_A": pd.Series([k for f in elig[~elig.selected].failed_A for k in f]).value_counts().to_dict() if len(elig) else {},
        "stageA_total_1062": int(len(stage)),
        "stageA_not_in_cao": int(sum(1 for _, s in stage.iterrows()
                                     if sep_arcsec(cao.ra.values, cao.dec.values, s.ra_A, s.dec_A).min() > 0.5)) if len(stage) else 0,
    }
    res.to_csv(out.with_suffix(".csv"), index=False)
    out.write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
