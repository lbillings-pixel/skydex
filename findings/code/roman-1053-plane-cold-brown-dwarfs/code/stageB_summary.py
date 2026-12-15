"""Combine Stage A (A5) and the Stage B tests into one table: B0 and B0b (post hoc, amendment A6), B1 (visual judgements file
plus automated edge distance), B2 (SIMBAD, UltracoolSheet, CatWISE; GPS not checked), B3 (CatWISE motion). A source
survives if no test rejects it. Tier 1-2 survivors are the candidates the claim wording covers; tier 3 is listed only.

Usage: python -I stageB_summary.py <sel dir> <work dir> <out csv> <out json>
"""
import json
import sys
from pathlib import Path

import pandas as pd


def main():
    sel, w, out, outj = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
    s = pd.read_csv(sel / "stageA.csv").reset_index().rename(columns={"index": "idx"})
    b0 = pd.read_csv(w / "b0_tmass_colour.csv")[["idx", "J_H", "d184_vs_H", "reject_B0"]]
    b0b = pd.read_csv(w / "b0b_aper_colour.csv")[["idx", "c_ap_A", "c_ap_B", "dpsf129_A", "reject_B0b"]]
    j = pd.read_csv(w / "b1_1053" / "b1_judgements.csv")
    auto = pd.read_csv(w / "b1_1053" / "b1_auto.csv")
    edge = auto.groupby("idx").nan_dist_pix.min().rename("b1_min_nan_dist_pix").reset_index()
    b2 = pd.read_csv(w / "b2_known.csv")
    b2 = b2[["idx", "ucs_nearest_arcsec", "simbad", "gps6", "catwise_nearest_arcsec"]]
    b3 = pd.read_csv(w / "b3_motion.csv")[["idx", "b3"]]
    b4 = pd.read_csv(w / "b4_f184_morph_1053.csv")[["idx", "ext184_A", "ext184_B", "fwhm184_ratio_A", "fwhm184_ratio_B", "reject_B4"]]
    t = s[["idx", "tier", "cell", "ra_A", "dec_A", "m129_A", "m129_B", "m184_A", "c_A", "c_B", "sig_c_A", "m062_A"]]
    for x in (b0, b0b, j, edge, b2, b3, b4):
        t = t.merge(x, on="idx", how="left")
    t["reject_B2"] = (t.ucs_nearest_arcsec <= 30) | ~t.simbad.isin(["none"])
    t["reject_B3"] = False  # B3 cannot reject: a moving counterpart would identify the source, not refute a dwarf
    t["survives"] = ~(t.reject_B0 | t.reject_B0b | t.b1_reject.astype(bool) | t.reject_B2)
    t["survives_final"] = t.survives & ~t.reject_B4  # amendment A9 (post hoc): F184 extended in either visit rejects
    t.to_csv(out, index=False)  # unrounded (positions need full precision)
    summ = {"stageA": int(len(t)), "stageA_by_tier": t.tier.value_counts().sort_index().to_dict(),
            "rejected_B0": int(t.reject_B0.sum()), "rejected_B0b": int(t.reject_B0b.sum()),
            "rejected_B1": int(t.b1_reject.astype(bool).sum()), "rejected_B2_known": int(t.reject_B2.sum()),
            "rejected_any": int((~t.survives).sum()),
            "survivors_by_tier": t[t.survives].tier.value_counts().sort_index().to_dict(),
            "survivors_tier12_idx": t[t.survives & (t.tier <= 2)].idx.tolist(),
            "survivors_tier3_idx": t[t.survives & (t.tier == 3)].idx.tolist(),
            "b1_only_rejections": int((t.b1_reject.astype(bool) & ~t.reject_B0 & ~t.reject_B0b).sum()),
            "gps6": "not checked (all sources)",
            "rejected_B4_total": int(t.reject_B4.sum()), "rejected_B4_among_survivors": int((t.survives & t.reject_B4).sum()),
            "survivors_final": int(t.survives_final.sum())}
    Path(outj).write_text(json.dumps(summ, indent=1, default=str))
    pd.set_option("display.width", 250)
    print(t[["idx", "tier", "cell", "m129_A", "c_A", "c_B", "reject_B0", "reject_B0b", "b1_reject", "reject_B2", "b3", "survives"]].to_string())
    print(json.dumps(summ, indent=1, default=str))


if __name__ == "__main__":
    main()
