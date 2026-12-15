"""R1 noise-resampling recall and R2 chance two-pass rate (docs/prereg.md), from pairs.parquet of select.py.

R1: the empirical pass-to-pass noise of real isolated point sources is applied to a simulated T dwarf.
  - crowding factor (per F129 bin): fraction of F129 sources with S/N >= 10 in pass A that are matched in pass B and
    pass Q1 and Q2 (point-like, no neighbour within the blend radius) in both passes;
  - colour recall (per F129 bin, per true colour c): for a source of true F129 = m, F184 = m - c, each pass's measured
    magnitudes get noise drawn from the empirical (m_A - m_B)/sqrt(2) of isolated sources in the same magnitude bin
    (F129 noise from the F129 bin, F184 noise from the F184 bin); per-pass S/N and sigma_c come from the median
    catalogue S/N at that magnitude; the D2, K1, K2 rules are applied in both passes.
  - Assumes F184 detection is complete wherever S/N >= 5 is met (optimistic near the limit) -- reported as a caveat.
R2: per F129 bin, among isolated two-pass sources, single-pass pass rates p_A, p_B of K1&K2&V1; expected chance
  two-pass count = sum of N p_A p_B, compared with the observed two-pass count in the same sample.

Usage: python -I recall.py <analysis dir> <select out dir> <out prefix>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 1053
NDRAW = 2000
BINS = np.arange(16.0, 25.51, 0.5)


def main():
    adir, odir, pre = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    R = json.loads((adir / "RULES.json").read_text())
    p = pd.read_parquet(odir / "pairs.parquet")
    rng = np.random.default_rng(SEED)
    iso = p[p.Q1_A & p.Q1_B & p.Q2_A & p.Q2_B]
    det = iso[p.loc[iso.index, "D1_A"] & p.loc[iso.index, "D1_B"]]
    m129 = (det.m129_A + det.m129_B) / 2
    m184 = (det.m184_A + det.m184_B) / 2
    d129 = (det.m129_A - det.m129_B) / np.sqrt(2)
    d184 = (det.m184_A - det.m184_B) / np.sqrt(2)
    sn129 = (det.sn129_A + det.sn129_B) / 2
    sn184 = (det.sn184_A + det.sn184_B) / 2
    b129 = np.digitize(m129, BINS)
    b184 = np.digitize(m184, BINS)

    def noise(b_arr, d_arr, b, n):
        pool = d_arr[(b_arr == b) & np.isfinite(d_arr)].values
        if len(pool) < 30:
            return None
        return rng.choice(pool, size=n) * rng.choice([-1, 1], size=n)

    def med_sn(b_arr, sn_arr, b):
        v = sn_arr[b_arr == b]
        return float(np.median(v)) if len(v) >= 30 else np.nan

    # S/N extrapolation for F184 bins fainter than any detected star: S/N scales as 10**(-0.4 dm) (background-limited)
    sn184_by_bin = {b: med_sn(b184, sn184, b) for b in range(1, len(BINS))}
    rows = []
    allA = p  # every S/N>=10 F129 source in pass A matched in pass B (pairs already requires the match)
    for b in range(1, len(BINS)):
        lo, hi = BINS[b - 1], BINS[b]
        inbin = allA[(allA.m129_A >= lo) & (allA.m129_A < hi)]
        crowd = float((inbin.Q1_A & inbin.Q1_B & inbin.Q2_A & inbin.Q2_B).mean()) if len(inbin) else np.nan
        rec = {"f129_lo": lo, "f129_hi": hi, "n_pairs": int(len(inbin)), "crowding_factor": round(crowd, 4) if crowd == crowd else None}
        n129 = noise(b129, d129, b, NDRAW)
        s129 = med_sn(b129, sn129, b)
        for c in R["recall_true_c"]:
            m184t = (lo + hi) / 2 - c
            b84 = int(np.digitize([m184t], BINS)[0])
            n184 = noise(b184, d184, b84, NDRAW) if 1 <= b84 < len(BINS) else None
            s184 = sn184_by_bin.get(b84, np.nan) if 1 <= b84 < len(BINS) else np.nan
            if n129 is None or (n184 is None) or not np.isfinite(s129) or not np.isfinite(s184):
                rec[f"colour_recall_c{c}"] = None
                continue
            ok = np.ones(NDRAW, bool)
            for _ in "AB":
                e129 = noise(b129, d129, b, NDRAW)
                e184 = noise(b184, d184, b84, NDRAW)
                cm = c + e129 - e184
                sig = 1.0857 * np.sqrt(1 / s129 ** 2 + 1 / s184 ** 2)
                ok &= (s129 >= R["snr_f129_min"]) & (s184 >= R["snr_f184_min"])
                ok &= (cm < R["k1_c_max"]) & (cm + 2 * sig < R["k2_c_plus_2sig_max"])
            rec[f"colour_recall_c{c}"] = round(float(ok.mean()), 4)
            rec[f"total_recall_c{c}"] = round(float(ok.mean()) * crowd, 4) if crowd == crowd else None
        rows.append(rec)
    r1 = pd.DataFrame(rows)
    r1.to_csv(str(pre) + "_R1.csv", index=False)
    # R2
    two =det[det.D2_A & det.D2_B]
    pa = two.K1_A & two.K2_A & two.V1_A
    pb = two.K1_B & two.K2_B & two.V1_B
    bb = np.digitize(two.m129_A, BINS)
    exp, obs = 0.0, int((pa & pb).sum())
    per = []
    for b in np.unique(bb):
        m = bb == b
        n = int(m.sum())
        ra, rb = float(pa[m].mean()), float(pb[m].mean())
        exp += n * ra * rb
        per.append({"bin": int(b), "n": n, "p_A": ra, "p_B": rb, "expected": n * ra * rb, "observed": int((pa & pb)[m].sum())})
    r2 = {"isolated_two_pass_sources": int(len(two)), "single_pass_A": int(pa.sum()), "single_pass_B": int(pb.sum()),
          "expected_chance_two_pass": round(exp, 3), "observed_two_pass_same_sample": obs, "per_bin": per}
    Path(str(pre) + "_R2.json").write_text(json.dumps(r2, indent=1))
    print(r1.to_string()); print(json.dumps({k: v for k, v in r2.items() if k != "per_bin"}, indent=1))


if __name__ == "__main__":
    main()
