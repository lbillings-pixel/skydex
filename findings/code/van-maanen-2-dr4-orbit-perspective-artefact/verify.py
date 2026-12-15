"""Checks the van Maanen 2 entry's numbers against the bundled outputs (stdlib only).
Usage: python3 verify.py <attachments dir> <entry .md>
Recomputes the perspective acceleration from the DR4 rows; the chi2 values come from vm2_orbit_test.py,
persp_test.py and vm2_check.py (code/), which need the DR4 epoch files to rerun."""
import csv
import json
import math
import os
import sys

att, md = sys.argv[1], sys.argv[2]
text = " ".join(open(md, encoding="utf-8").read().split())
fails = 0


def check(label, ok, detail):
    global fails
    fails += not ok
    print(("PASS " if ok else "FAIL ") + f"{label}: {detail}")


def t(s):
    return " ".join(s.split()) in text


row = next(csv.DictReader(open(os.path.join(att, "vm2_dr4_nss_multiple_orbits.csv"), encoding="utf-8")))
rv = [r for r in csv.DictReader(open(os.path.join(att, "all_source_rvs_vm2_eggr199.csv"), encoding="utf-8"))
      if r["source_id"] == "2552928187080872832"][0]
f = float
plx, pmra, pmdec = f(row["parallax"]), f(row["pmra"]), f(row["pmdec"])
mu = math.hypot(pmra, pmdec)
vr = f(rv["radial_velocity_single"])
persp = 2 * vr * (plx / 1000 / 206264.806) / 4.74047 * mu
ax, ay = f(row["acceleration_ra"]), f(row["acceleration_dec"])
acc = math.hypot(ax, ay)
ang = math.degrees(math.acos((ax * pmra + ay * pmdec) / mu / acc))

check("DR4 solution", row["solution_type"] == "OrbitalAlternativeJerk" and row["rv_used"] == "3"
      and round(f(row["period"]), 2) == 6.24 and round(f(row["semi_major_axis"]), 2) == 0.27
      and t("6.24 d orbit of a0 = 0.27 mas") and t("rv_used = 3"),
      f"{row['solution_type']}, rv_used {row['rv_used']}, P {f(row['period']):.3f}, a0 {f(row['semi_major_axis']):.3f}")
check("distance", round(1000 / plx, 1) == 4.3 and t("(4.3 pc)"), f"{1000 / plx:.2f} pc")
check("RVS velocity invalid", round(vr, 1) == 902.5 and round(f(rv["radial_velocity_single_error"]), 1) == 3.9
      and rv["radial_velocity_single_is_valid"].lower() == "false" and t("+902.5 ± 3.9 km/s, flagged invalid"),
      f"{vr} +- {rv['radial_velocity_single_error']}, valid={rv['radial_velocity_single_is_valid']}")
check("per-transit RVS spread", rv["rv_nb_transits"] == "41" and round(f(rv["rv_min"])) == -927
      and round(f(rv["rv_max"])) == 963 and t("41 per-transit velocities range from -927 to +963 km/s"),
      f"n {rv['rv_nb_transits']}, {rv['rv_min']} .. {rv['rv_max']}")
check("perspective vs DR4 acceleration", round(persp, 2) == 1.27 and round(acc, 2) == 1.33 and round(ang) == 3
      and t("1.27 mas/yr² against the proper motion") and t("1.33 mas/yr², 3° from the proper-motion direction"),
      f"perspective {persp:.3f}, DR4 {acc:.3f} mas/yr^2, {ang:.1f} deg from PM")

o = json.load(open(os.path.join(att, "vm2_orbit_test.json"), encoding="utf-8"))
check("transits", int(o["n"]) == 81 and t("chi2 (81 transits)"), f"n {o['n']}")
check("correction, no orbit", round(o["M5"], 1) == 211.9 and o["M5"] == o["M9_plxrate_only_freeacc_noorbit"]
      and t("Correction, no orbit | 211.9"), f"{o['M5']} (parallax part only: {o['M9_plxrate_only_freeacc_noorbit']})")
check("correction, free orbit = DR4 orbit", round(o["M6"], 1) == 80.1 and round(o["M6_a0"], 3) == 0.266
      and round(o["M4"], 1) == 80.1 and abs(o["M6_a0"] - o["DR4_a0"]) < 0.002
      and o["M10_plxrate_only_freeacc_freeorbit"] == o["M6"],
      f"free {o['M6']} a0 {o['M6_a0']}, imposed {o['M4']}, DR4 a0 {o['DR4_a0']}")
check("no correction", round(o["M8"], 1) == 98.3 and t("No correction, no orbit | 98.3"), f"{o['M8']}")
# same model as the 'correction, free orbit' row minus the correction: chi2 and a0 from ONE fit (M11)
check("no correction, free orbit", round(o["M11_nocorr_freeacc_freeorbit"], 1) == 72.7 and round(o["M11_a0"], 2) == 0.10
      and round(o["M11_a0_err"], 2) == 0.03 and round(o["M11_a0_null_p95"], 2) == 0.07
      and t("No correction, orbit free at DR4's period | 72.7 | 0.10 ± 0.03 mas") and t("below 0.07 mas")
      and t("0.10 ± 0.03 mas"), f"{o['M11_nocorr_freeacc_freeorbit']}, a0 {o['M11_a0']} +- {o['M11_a0_err']} "
      f"(noise 95%: {o['M11_a0_null_p95']:.3f})")
vc = open(os.path.join(att, "vm2_check_output.txt"), encoding="utf-8").read()
check("own noise floor", "[pipeline] dchi2 orbit 7.0 (p=0.136); orbit+acc+jerk vs acc+jerk 6.0 (p=0.196)" in vc
      and t("this orbit is not significant"), "orbit+acc+jerk vs acc+jerk: dchi2 6.0, p 0.20 (own mask and floor)")
check("parallax term alone", round(o["M12_vr_from_plx_term_noorbit"]) == -208 and round(o["M12_vr_err"]) == 102
      and t("-208 ± 102 km/s"), f"{o['M12_vr_from_plx_term_noorbit']:.1f} +- {o['M12_vr_err']:.1f}")
with open(os.path.join(att, "vm2_period_scan.csv"), encoding="utf-8") as fh:
    n_scan = sum(1 for _ in fh) - 1
check("period scan", n_scan == 14857 and abs(o["scan_with_best_P"] - 6.24) < 0.01 and o["scan_with_rank_near_DR4P"] == 1
      and round(o["scan_with_best_chi2"], 1) == 83.3 and round(o["scan_with_top3_chi2"][1], 1) == 96.6
      and o["scan_without_rank_near_DR4P"] == 2 and int(o["scan_without_n_peaks"]) == 1770
      and round(o["scan_without_chi2_near_DR4P"], 1) == 70.1 and round(o["scan_without_best_chi2"], 1) == 66.9
      and round(o["scan_without_best_P"], 2) == 2.23 and round(o["scan_without_median_chi2"], 1) == 87.0
      and t("scan of 14,857 periods") and t("(chi2 83.3; next peak 96.6)")
      and t("second-best of 1770 peaks (70.1, behind 66.9 at 2.23 d; median 87.0)"),
      f"{n_scan} periods; with: best {o['scan_with_best_P']:.3f} d ({o['scan_with_best_chi2']:.1f}); without: DR4 P "
      f"peak rank {o['scan_without_rank_near_DR4P']} of {o['scan_without_n_peaks']}, best {o['scan_without_best_P']:.2f} d")
pt = list(csv.DictReader(open(os.path.join(att, "persp_test.csv"), encoding="utf-8")))
vm2 = [r for r in pt if r["star"].startswith("van Maanen 2")][0]
check("fitted correction velocity", round(f(vm2["vr_fit_full"]), 1) == 902.4 and round(f(vm2["vr_err_full"]), 1) == 4.1
      and abs(f(vm2["vr_fit_full"]) - vr) < f(vm2["vr_err_full"]) and t("+902.4 ± 4.1 km/s"),
      f"{vm2['vr_fit_full']} +- {vm2['vr_err_full']} vs RVS {vr}")
eg = [r for r in pt if r["star"].startswith("1711005951573009792")][0]
check("EGGR 199 control", f(eg["chi2_imposed"]) > 20 * f(eg["chi2_free"]) and f(eg["chi2_imposed_vr+746"]) < f(eg["chi2_free"])
      and abs(f(eg["vr_fit"]) - 746.3) < 2 * f(eg["vr_err"]), f"imposed {eg['chi2_imposed']} -> {eg['chi2_imposed_vr+746']} "
      f"(free {eg['chi2_free']}), v_r fit {eg['vr_fit']} +- {eg['vr_err']}")
mo = list(csv.DictReader(open(os.path.join(att, "mo_control.csv"), encoding="utf-8")))
check("OrbitalAlternativeJerk control", len(mo) == 4 and all(abs(f(r["imposed_full"]) - f(r["free13"])) < 0.5 for r in mo)
      and t("four slower OrbitalAlternativeJerk solutions"), f"{len(mo)} sources, imposed = free")
print(("PASS" if fails == 0 else "FAIL") + f": {fails} failed")
sys.exit(1 if fails else 0)
