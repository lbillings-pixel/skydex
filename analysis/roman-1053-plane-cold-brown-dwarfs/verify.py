"""Recompute the headline numbers of the roman-1053-plane-cold-brown-dwarfs entry from its attachments (stdlib only).

Usage: python verify.py <attachments dir> <entry.md>
Prints PASS/FAIL per number; exits 1 on any FAIL.
"""
import csv
import json
import math
import sys
from pathlib import Path


def rows(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def tier(a, b):
    m = max(float(a), float(b))
    return 1 if m <= -0.90 else (2 if m <= -0.55 else 3)


def main():
    att, entry = Path(sys.argv[1]), Path(sys.argv[2]).read_text(encoding="utf-8")
    o53, o62 = att / "outputs" / "search_1053", att / "outputs" / "control_1062_a5"
    checks = []

    def chk(name, text):
        checks.append((name, text in entry, text))

    cut = json.loads((o53 / "cutflow.json").read_text())
    sa = rows(o53 / "stageA.csv")
    tiers = [tier(r["c_A"], r["c_B"]) for r in sa]
    chk("cells searched", f"{cut['cells_searched']:,} sky cells")
    chk("Stage A count and tiers", f"Stage A {len(sa)} (tiers {tiers.count(1)}/{tiers.count(2)}/{tiers.count(3)})")
    sb = rows(o53 / "stageB.csv")
    surv = [r for r in sb if r["survives"] == "True"]
    c12 = [r for r in surv if int(r["tier"]) <= 2]
    chk("survivors", f"-> {len(surv)} survive kill tests -> {len(c12)} tier 1-2 candidates")
    chk("claim count", f"{len(c12)} point sources in the Roman program 1053")
    for r in c12:
        chk(f"candidate position {r['cell']}", f"| {float(r['ra_A']):.5f} | {float(r['dec_A']):+.5f} | {r['cell']} |")
    area = cut["cells_searched"] * (5000 * 0.055 / 3600) ** 2
    chk("area upper bound", f"<= {area:.2f} deg2")
    c62 = json.loads((o62 / "control_1062_a5.json").read_text())
    t7 = c62["PC1_known_T7"][0]
    checks.append(("PC1 known T7 selected", bool(c62["PC1_pass"]) and t7["selected"], "PC1_pass"))
    chk("PC1 colours", f"c = {round(t7['c_A'], 2)} / {round(t7['c_B'], 2)}")
    chk("PC2", f"{c62['PC2_selected']} of {c62['PC2_with_both_pass_SN10_pair']} recoverable")
    pur = rows(o62 / "purity_1062_a5.csv")
    pt = {}
    for t in (1, 2, 3):
        sel = [r for r in pur if tier(r["c_A"], r["c_B"]) == t]
        pt[t] = (sum(r["in_cao_final"] == "True" for r in sel), len(sel))
    chk("1062 tier purity", f"tier 1 {pt[1][0]}/{pt[1][1]}, tier 2 {pt[2][0]}/{pt[2][1]}, tier 3 {pt[3][0]}/{pt[3][1]}")
    r2 = json.loads((o53 / "recall_1053_a5_R2.json").read_text())
    chk("R2", f"expected {r2['expected_chance_two_pass']} vs {r2['observed_two_pass_same_sample']} Stage A")
    # clustering in 280m12 recomputed from calib_cells (searched cells) and survivors
    cal = rows(o53 / "calib_cells.csv")
    searched = [r["cell"][:6] for r in cal if r["status"].startswith("ok")]
    n = len(surv)
    k = sum(r["cell"].startswith("280m12") for r in surv)
    lam = n * searched.count("280m12") / len(searched)
    p = 1 - sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(k))
    chk("280m12 clustering", f"{k} of {n} survivors in region 280m12 ({searched.count('280m12')} of {len(searched)} cells; expected {round(lam, 2)}, Poisson p = {round(p, 4)})")
    # blue tail ratio from per-cell locus table
    loc = rows(o53 / "locus_cells.csv")
    vals = sorted(float(r["blue_frac_both"]) for r in loc)
    m = len(vals)
    med = vals[m // 2] if m % 2 else 0.5 * (vals[m // 2 - 1] + vals[m // 2])
    bf = {r["cell"]: float(r["blue_frac_both"]) for r in loc}
    ratios = [bf[r["cell"]] / med for r in c12]
    chk("blue tail ratio", f"{round(min(ratios))}-{round(max(ratios))} times")
    j = rows(o53 / "b1" / "b1_judgements.csv")
    nrej = sum(r["b1_reject"] == "True" for r in j)
    edge = sum(r["b1_reject"] == "True" and "edge" in r["b1_reason"] for r in j)
    chk("B1 rejections", f"B1 rejects {nrej} ({edge} at sky-cell edges")
    bad = 0
    for name, ok, text in checks:
        print(("PASS" if ok else "FAIL"), name, "" if ok else f"(expected text: {text!r})")
        bad += not ok
    print(f"{len(checks) - bad} PASS, {bad} FAIL")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
