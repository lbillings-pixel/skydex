"""Checks the WDJ174935.61-235500.63 entry against the bundled outputs (stdlib only).
Usage: python3 verify.py <attachments dir> <entry .md>
Epoch-level fits come from code/vet_short.py and code/posthoc_1749.py (they need the DR4 epoch files); this script
checks the entry text against their outputs and recomputes the derived quantities."""
import csv
import json
import math
import os
import sys

att, md = sys.argv[1], sys.argv[2]
text = " ".join(open(md, encoding="utf-8").read().split())
fails = 0
SID = "4068499305485306240"


def check(label, ok, detail):
    global fails
    fails += not ok
    print(("PASS " if ok else "FAIL ") + f"{label}: {detail}")


def t(s):
    return " ".join(s.split()) in text


def rows(name):
    return list(csv.DictReader(open(os.path.join(att, name), encoding="utf-8")))


f = float
v = {r["source_id"]: r for r in rows("vet_short.csv")}
s = v[SID]
ph = json.load(open(os.path.join(att, "posthoc_1749.json"), encoding="utf-8"))
dr4 = rows("dr4_nss_two_body_orbit_row.csv")[0]

check("all five vetted", len(v) == 5, f"{len(v)} stars")
check("survivor", s["survives_R1_R6"] == "True" and sum(r["survives_R1_R6"] == "True" for r in v.values()) == 2,
      "WDJ1749 and the DD control pass R1-R6")
dd = v["4466388790929771904"]
check("DD control", dd["survives_R1_R6"] == "True" and int(dd["R6_rank_DR4P"]) == 1 and f(dd["R2_dchi2"]) > 100
      and t("PG 1632+177 passes every test"), f"dchi2 {f(dd['R2_dchi2']):.1f}, rank {dd['R6_rank_DR4P']}")
three = [r for k, r in v.items() if k not in (SID, "4466388790929771904")]
check("three fail R6", all(r["R6_pass"] == "False" for r in three) and t("Three fail the period search"),
      ", ".join(f"rank {r['R6_rank_DR4P']} FAP {f(r['R6_FAP']):.3g}" for r in three))
check("distance and G", round(1000 / f(s["plx"]), 1) == 26.6 and round(f(s["G"]), 1) == 15.4
      and t("(DAZ, 26.6 pc, G = 15.4)"), f"{1000 / f(s['plx']):.2f} pc, G {f(s['G']):.2f}")
check("DR4 orbit", round(f(dr4["period"]), 2) == 13.07 and round(f(dr4["semi_major_axis"]), 2) == 0.17
      and round(f(dr4["significance"]), 1) == 5.8 and dr4["rv_used"] == "0"
      and t("P = 13.07 d, circular, a0 = 0.17 mas") and t("significance 5.8"),
      f"P {f(dr4['period']):.3f}, a0 {f(dr4['semi_major_axis']):.3f}, sig {f(dr4['significance']):.2f}")
check("R1 exact", abs(f(s["R1_chi2_imposed"]) - f(s["R1_chi2_free"])) < 0.01, f"{s['R1_chi2_imposed']} = {s['R1_chi2_free']}")
check("R2", round(f(s["a0_ours"]), 2) == 0.16 and round(f(s["a0_ours_err"]), 2) == 0.03 and round(f(s["R2_dchi2"]), 1) == 31.2
      and t("a0 = 0.16 ± 0.03 mas (dchi2 = 31.2"), f"a0 {f(s['a0_ours']):.3f} +- {f(s['a0_ours_err']):.3f}, dchi2 {f(s['R2_dchi2']):.1f}")
check("R3/R4/R5", math.floor(100 * f(s["R3_min_frac"])) == 71 and round(100 * f(s["R4_scan_frac"])) == 38
      and round(f(s["R5_p"]), 2) == 0.34 and t("at least 71% of dchi2") and t("only 38% as much") and t("(p = 0.34)"),
      f"{f(s['R3_min_frac']):.3f}, {f(s['R4_scan_frac']):.3f}, {f(s['R5_p']):.3f}")
check("R6 period search", int(s["R6_n_peaks"]) == 1175 and round(f(s["R6_best_P"]), 2) == 13.08
      and round(f(s["R6_second_P"]), 2) == 17.27 and round(f(s["R6_FAP"]), 4) == 0.0015
      and round(f(s["R6_best_dchi2"]), 1) == 32.8 and round(f(s["R6_second_dchi2"]), 1) == 32.3
      and t("Among 1175 peaks") and t("(dchi2 32.3 vs 32.8)") and t("analytic false-alarm probability of 0.0015"),
      f"{s['R6_n_peaks']} peaks; {f(s['R6_best_P']):.3f} ({f(s['R6_best_dchi2']):.1f}), "
      f"{f(s['R6_second_P']):.3f} ({f(s['R6_second_dchi2']):.1f}); FAP {f(s['R6_FAP']):.4f}")
ph2 = json.load(open(os.path.join(att, "posthoc2_1749.json"), encoding="utf-8"))
fe, fc = ph2["fap_egrid"], ph2["fap_circular"]
emp = [fe["gauss_FAP"], fe["signflip_FAP"], fe["perm_FAP"]]
check("empirical FAP", fe["nsim"] == 1000 and abs(fe["real_max"] - f(s["R6_best_dchi2"])) < 1e-6
      and round(min(emp), 3) == 0.007 and round(max(emp), 3) == 0.008 and max(emp) < 0.01
      and 4 < sum(emp) / 3 / fe["analytic_FAP"] < 6 and t("false-alarm probability of 0.007-0.008")
      and t("about five times the analytic value") and t("probability of about 0.008"),
      f"gauss {emp[0]:.4f} signflip {emp[1]:.4f} perm {emp[2]:.4f}; analytic {fe['analytic_FAP']:.4f}")
ec = {(r["P0"], r["e"]): r for r in ph2["ecc_profile"]}
c13, c17 = ec[(13.0695, 0.0)], ec[(17.267, 0.0)]
check("circular periods", round(c13["dchi2"], 1) == 31.3 and round(c17["dchi2"], 1) == 26.1
      and fc["top_peaks"][0][0] < 13.1 and t("dchi2 31.3; 17.27 d 26.1") and t("dchi2 31.3 vs 26.1"),
      f"13 d {c13['dchi2']:.2f}, 17 d {c17['dchi2']:.2f}; circular-scan best {fc['top_peaks'][0][0]:.3f} d")
e13, e17 = ec[(13.0695, 0.75)], ec[(17.267, 0.75)]
check("eccentric tie", round(e13["dchi2"], 1) == 33.7 and round(e17["dchi2"], 1) == 33.7 and t("(33.7 vs 33.7 at e = 0.75)"),
      f"{e13['dchi2']:.2f} vs {e17['dchi2']:.2f}")
gain = [ec[(P0, 0.95)]["dchi2"] - ec[(P0, 0.0)]["dchi2"] for P0 in (13.0695,)]
check("e unconstrained", 2 <= gain[0] <= 3 and t("At 13.07 d the fit improves by only 2-3 in chi2 from e = 0 to 0.95"),
      f"13 d gain e 0 -> 0.95: {gain[0]:.2f} (17 d: {ec[(17.267, 0.95)]['dchi2'] - c17['dchi2']:.2f}, from a worse start)")
m075 = [ec[(P0, e)]["m_MJ"] for P0 in (13.0695, 17.267) for e in (0.0, 0.3, 0.5, 0.6, 0.7, 0.75)]
m09 = min(ec[(P0, 0.9)]["m_MJ"] for P0 in (13.0695, 17.267))
check("mass vs e", round(f(s["m_MJ"])) == 29 and round(f(s["m_MJ_hi"]) - f(s["m_MJ"])) == 6
      and round(c13["m_MJ_lo"]) == 23 and round(c13["m_MJ_hi"]) == 36 and round(min(m075)) == 29
      and round(max(m075)) == 55 and m09 > 80 and t("29 ± 6 M_J") and t("29-55 M_J up to e = 0.75 (either period)")
      and t("29-55 M_J for e up to 0.75") and t("over 80 M_J, a low-mass star, for e of 0.9 or more")
      and t("23-36 M_J (1 sigma)"),
      f"circular {f(s['m_MJ']):.1f} ({f(s['m_MJ_lo']):.1f}-{f(s['m_MJ_hi']):.1f}); e<=0.75 {min(m075):.1f}-{max(m075):.1f}; e=0.9 >= {m09:.1f}")
check("RV amplitude", round(c13["K_kms"], 1) == 3.6 and round(e13["K_kms"]) == 9 and round(ec[(13.0695, 0.9)]["K_kms"]) == 21
      and t("3.6 km/s × sin i") and t("(9 km/s at e = 0.75)") and t("21 km/s at e = 0.9"),
      f"{c13['K_kms']:.2f}, {e13['K_kms']:.2f}, {ec[(13.0695, 0.9)]['K_kms']:.2f} km/s")
inc = f(dr4["inclination"])
check("RV at DR4 inclination", round(inc) == 106 and round(c13["K_kms"] * math.sin(math.radians(inc)), 1) == 3.4
      and t("about 3.4 km/s at DR4's inclination of 106°"), f"i {inc:.1f}, K sin i {c13['K_kms'] * math.sin(math.radians(inc)):.2f}")
check("solution type", dr4["solution_type"] == "OrbitalAlternative" and t("this OrbitalAlternative solution"),
      dr4["solution_type"])
sw = ph2["spectral_window"]
check("no window peak at beat", round(sw["beat_d"]) == 54 and sw["W_at_beat"] < sw["median"]
      and t("no peak at their 54 d beat"), f"W(54 d) {sw['W_at_beat']:.3f} vs median {sw['median']:.3f}")
check("other peaks", round(fe["top_peaks"][2][0], 2) == 1.05 and round(fe["top_peaks"][2][1], 1) == 30.4
      and round(fe["top_peaks"][3][0], 2) == 1.25 and round(fe["top_peaks"][3][1], 1) == 29.5
      and t("Peaks at 1.05 d (dchi2 30.4) and 1.25 d (29.5) are close behind"), f"{fe['top_peaks'][2:4]}")
n_tested = sum(1 for k, r in v.items() if k != "4466388790929771904")
pany = 1 - (1 - sum(emp) / 3) ** n_tested
check("trials", n_tested == 4 and round(pany, 2) == 0.03 and t("Four orbits were put through the period search")
      and t("about 0.03 across the four orbits tested"), f"{n_tested} orbits, P(any) {pany:.3f}")
gt = ph2["ecc_profile"]
pref = all(ec[(17.267, e)]["dchi2"] > ec[(13.0695, e)]["dchi2"] for e in (0.8, 0.85, 0.9, 0.95))
check("17 d above e 0.8", pref and abs(e13["dchi2"] - e17["dchi2"]) < 1 and t("17.27 d is slightly preferred above e = 0.8"),
      "17.27 d better at e = 0.8-0.95")
wd = rows("wd_s40_row.csv")[0]
check("WD parameters", round(f(wd["gaia_mass"]), 2) == 0.57 and round(f(wd["gaia_logg"]), 2) == 7.96
      and round(f(wd["gaia_teff"])) == 7255 and abs(f(wd["gaia_mass"]) - f(s["m_wd"])) < 1e-6
      and t("log g 7.96, T_eff 7255 K"), f"M {wd['gaia_mass']}, logg {wd['gaia_logg']}, Teff {wd['gaia_teff']}")
nb = rows("neighbours_5arcsec.csv")
others = sorted((r for r in nb if r["source_id"] != SID), key=lambda r: f(r["sep_arcsec"]))
cut = [r for r in others if f(r["phot_g_mean_mag"]) < f(s["G"]) + 5]
w = ph2["window_18x12"]
check("neighbours and window", len(others) == 4 and round(f(others[0]["sep_arcsec"]), 2) == 1.56
      and round(f(others[0]["phot_g_mean_mag"]), 1) == 20.7 and len(cut) == 2
      and sorted(round(f(r["sep_arcsec"]), 1) for r in cut) == [4.5, 4.9] and len(w) == 4
      and all(x["in_window_18x12"] == 0 and x["in_window_1px_margin"] == 0 for x in w)
      and round(ph2["window_corner_arcsec"], 1) == 1.2 and ph["n_transits"] == 70
      and t("Four sources of G = 20.1-20.7") and t("The two at 4.5 and 4.9 arcsec are within 5 magnitudes")
      and t("18 × 12 pixel measurement window (about 1.2 arcsec to the corner) on any of the 70 transits")
      and t("(G = 20.7 at 1.56 arcsec)"),
      f"within 5 mag: {[(round(f(r['sep_arcsec']), 2), round(f(r['phot_g_mean_mag']), 2)) for r in cut]}; "
      f"in window (18x12, +1 px): {[x['in_window_1px_margin'] for x in w]}; corner {ph2['window_corner_arcsec']:.2f}\"")
check("AL-close cut", round(ph["dchi2_13d_without_ALclose_third"], 1) == 29.6 and t("leaves dchi2 = 29.6"),
      f"{ph['dchi2_13d_without_ALclose_third']:.2f}")
nbt = [r for r in nb if r["source_id"] == SID][0]
check("RUWE, multi-peak", round(f(nbt["ruwe"]), 2) == 1.00 and int(f(nbt["ipd_frac_multi_peak"])) == 0
      and t("RUWE is 1.00"), f"ruwe {nbt['ruwe']}, ipd_frac_multi_peak {nbt['ipd_frac_multi_peak']}")
print(("PASS" if fails == 0 else "FAIL") + f": {fails} failed")
sys.exit(1 if fails else 0)
