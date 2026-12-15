"""Recompute the headline numbers of gaia-dr4-polluted-white-dwarf-companion-limits from the bundled tables and check
them against the entry text. Standard library only.
Usage: python3 -I verify.py <attachments folder> <entry .md>"""
import csv
import json
import os
import sys

att, md = sys.argv[1], sys.argv[2]
text = open(md, encoding="utf-8").read()
fails = 0


def rows(name):
    with open(os.path.join(att, name), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check(label, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + label + ": " + detail)
    fails += 0 if ok else 1


def in_text(s):
    return s in text


truthy = lambda v: str(v).strip().lower() in ("true", "1")

# sample
st = [r for r in rows("s40_stars.csv") if truthy(r["ok"])]
nP = sum(truthy(r["polluted"]) for r in st)
nN = len(st) - nP
check("stars searched", len(st) == 1067 and in_text("1067"), f"{len(st)} searched")
check("polluted / unpolluted", nP == 118 and nN == 949 and in_text("118") and in_text("949"), f"P {nP}, N {nN}")

# calibration
res = json.load(open(os.path.join(att, "s40_results.json"), encoding="utf-8"))
k0 = res["K0"]
check("K0 tail excess", k0["exceed_p99"] == 69 and abs(k0["expected"] - 9.49) < 0.01 and not k0["passed"]
      and in_text("69 stars") and in_text("9.5 expected"), f"{k0['exceed_p99']} vs {k0['expected']:.2f}, passed={k0['passed']}")

# detections and vetting
vm = rows("s40_vet_manual.csv")
check("detections", len(vm) == 30 and sum(truthy(r["polluted"]) for r in vm) == 1 and in_text("Thirty stars"),
      f"{len(vm)} detections, {sum(truthy(r['polluted']) for r in vm)} polluted")
pol = [r for r in vm if truthy(r["polluted"])][0]
check("polluted detection is K4", pol["verdict"] == "contamination (K4)" and pol["name"] in text,
      f"{pol['name']}: {pol['verdict']}, ipd_multi {pol['ipd_multi']}")
sub = [r for r in vm if r["cls"] == "candidate substellar companion"]
check("rule-labelled substellar", [r["name"] for r in sub] == ["WDJ184257.75-110853.18"] and in_text(sub[0]["name"]),
      ",".join(r["name"] for r in sub))
nss = [r for r in vm if r["nss"]]
check("DR4 NSS among detections", len(nss) == 20 and in_text("Twenty have DR4"), f"{len(nss)}")

# K5 agreement
k5 = rows("s40_k5.csv")
best = {}
for r in k5:
    if truthy(r["detected"]) and r["P_dr4"]:
        sig = float(r["significance"] or 0)
        if r["source_id"] not in best or sig > float(best[r["source_id"]]["significance"] or 0):
            best[r["source_id"]] = r
agree = sum(abs(float(r["P_blind"]) / float(r["P_dr4"]) - 1) < 0.05 and abs(float(r["a0_ours_at_P"]) /
            float(r["a0_dr4"]) - 1) < 0.05 for r in best.values())
check("period and a0 agree with DR4", agree == 15 and in_text("For the 15 recovered"), f"{agree} of {len(best)} orbits")

# limits
lim = rows("s40_limits.csv")
uP = [float(r["UL95_P"]) for r in lim]
uN = [float(r["UL95_N"]) for r in lim]
uNd = [float(r["UL95_N_withDD"]) for r in lim]
rr = [r["rr_p"] for r in lim if r["rr_p"]] + [r["rr_p_withDD"] for r in lim if r["rr_p_withDD"]]
check("UL polluted range", round(100 * min(uP), 1) == 2.7 and round(100 * max(uP)) == 27 and in_text("2.7-27%"),
      f"{100 * min(uP):.2f}-{100 * max(uP):.2f}%")
check("UL unpolluted range", round(100 * min(uN), 1) == 0.3 and round(100 * max(uN), 1) == 5.3 and in_text("0.3-5.3%"),
      f"{100 * min(uN):.2f}-{100 * max(uN):.2f}% (with DD counted max {100 * max(uNd):.2f}%)")
check("exposure excludes detected stars", all(float(r["sum_c_N_noDD"]) < float(r["sum_c_N"]) for r in lim),
      "sum c (noDD) below the all-star sum in every cell")
To, Tc = res["T_orb"], res["T_curv"]
a = [(float(r["dorb"]) > To and float(r["dorb_rs"]) > To) or (float(r["dcurv"]) > Tc and float(r["dcurv_rs"]) > Tc) for r in st]
b = [float(r["dorb_rs"]) > To or float(r["dcurv_rs"]) > Tc for r in st]
check("fallback rule changes nothing", a == b and sum(b) == 30 and in_text("gives the same 30 detections"),
      f"raw-and-rescaled {sum(a)}, rescaled-only {sum(b)}")
check("polluted counts zero", all(int(r["k_P_in_cells_noDD"]) == 0 and int(r["k_P_in_cells"]) == 0 for r in lim),
      "k_P = 0 in all cells")
check("rate-ratio p", all(abs(float(p) - 1) < 1e-9 for p in rr) and in_text("p = 1"), f"{len(rr)} tests, all p = 1")
tight = min(lim, key=lambda r: float(r["UL95_P"]))
check("tightest polluted cell", tight["a_bin"].startswith("[1.0") and tight["m_bin"] == "[13, 80)"
      and in_text("2.7% at 1-3 au, 13-80 M_J"), f"{tight['a_bin']} {tight['m_bin']}")

# van Maanen 2 (details in the separate entry)
s = [r for r in st if r["source_id"] == "2552928187080872832"][0]
check("vM2 blind search", round(float(s["dorb"]), 1) == 8.0 and in_text("dchi2 8.0"), f"dorb {float(s['dorb']):.2f}")
s1842 = [r for r in rows("s40_vetting.csv") if r["source_id"] == "4107012041007171456"][0]
v1842 = [r for r in vm if r["source_id"] == "4107012041007171456"][0]
acc1842 = (float(v1842["acc_along"]) ** 2 + float(v1842["acc_across"]) ** 2) ** 0.5
check("WDJ1842 fit", float(s1842["e"]) == 0.95 and round(float(s1842["a0"]), 1) == 0.6 and round(float(s1842["a0_err"]), 1) == 5.2
      and round(acc1842, 2) == 0.09 and round(float(v1842["acc_err"]), 2) == 0.02 and in_text("a0 0.6 ± 5.2 mas")
      and in_text("0.09 ± 0.02"), f"e {s1842['e']}, a0 {float(s1842['a0']):.2f} +- {float(s1842['a0_err']):.2f}, acc {acc1842:.3f}")
check("rule-labelled substellar wording", in_text('"candidate substellar companion" label') and not in_text("none substellar"),
      "label kept in text")

print(f"{'FAIL' if fails else 'PASS'}: {fails} failed")
sys.exit(1 if fails else 0)
