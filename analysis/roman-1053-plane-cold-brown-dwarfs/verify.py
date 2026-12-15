"""Recompute the headline numbers of the roman-1053-plane-cold-brown-dwarfs entry (null result) from its attachments.
Stdlib only. Usage: python verify.py <attachments dir> <entry.md>. Prints PASS/FAIL per number; exits 1 on any FAIL.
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


def T(x):
    return str(x).strip() == "True"


def main():
    att, entry = Path(sys.argv[1]), " ".join(Path(sys.argv[2]).read_text(encoding="utf-8").split())  # YAML folds long lines
    o53, o62 = att / "outputs" / "search_1053", att / "outputs" / "control_1062_a5"
    checks = []

    def chk(name, text):
        checks.append((name, text in entry, text))

    cut = json.loads((o53 / "cutflow.json").read_text())
    area = cut["cells_searched"] * (5000 * 0.055 / 3600) ** 2
    chk("cells, area, pairs", f"{cut['cells_searched']:,} Roman program 1053 Galactic-plane sky cells (at most {area:.2f} deg2")
    chk("two-visit pairs", f"{cut['sn_ok_pairs']:,} sources matched between two visits")
    sa = rows(o53 / "stageA.csv")
    ti = [tier(r["c_A"], r["c_B"]) for r in sa]
    chk("Stage A count and tiers", f"Stage A {len(sa)} (tiers {ti.count(1)}/{ti.count(2)}/{ti.count(3)})")
    j = rows(o53 / "b1" / "b1_judgements.csv")
    b1 = sum(T(r["b1_reject"]) for r in j)
    edge = sum(T(r["b1_reject"]) and "edge" in r["b1_reason"] for r in j)
    blend = sum(T(r["b1_reject"]) and "blend" in r["b1_reason"] for r in j)
    chk("B1 rejections", f"image check rejects {b1} ({edge} sky-cell edge, {blend} blend)")
    b4 = rows(o53 / "b4_f184_morph_1053.csv")
    rej4 = {int(r["idx"]) for r in b4 if T(r["reject_B4"])}
    rej1 = {int(r["idx"]) for r in j if T(r["b1_reject"])}
    chk("B4 rejections", f"the F184 extended flag rejects the other {len(rej4 - rej1)}")
    survivors = len(sa) - len(rej1 | rej4)
    checks.append(("no survivors (B1 or B4 rejects every Stage A source)", survivors == 0, "survivors == 0"))
    chk("survivor count in entry", f"survivors {survivors}")
    b0 = {int(r["idx"]) for r in rows(o53 / "b0_tmass_colour.csv") if T(r["reject_B0"])}
    fw = [float(r[k]) for r in b4 if T(r["reject_B4"]) and int(r["idx"]) not in b0 for k in ("fwhm184_ratio_A", "fwhm184_ratio_B")]
    fws = [float(r[k]) for r in b4 if T(r["reject_B4"]) and int(r["idx"]) in b0 for k in ("fwhm184_ratio_A", "fwhm184_ratio_B")]
    both = all(T(r["ext184_A"]) and T(r["ext184_B"]) for r in b4 if T(r["reject_B4"]))
    chk("F184 flag and FWHM ranges", f"flagged extended in the F184 catalogue in {'both visits' if both else 'at least one visit'} "
        f"(catalogue FWHM {min(fw):.1f}-{max(fw):.1f} times field stars, {min(fws):.1f}-{max(fws):.1f} for the {len(b0)} bright stars rejected by the 2MASS test)")
    c62 = json.loads((o62 / "control_1062_a5.json").read_text())
    t7 = c62["PC1_known_T7"][0]
    b462 = rows(o62 / "b4_f184_morph_1062.csv")
    t7row = [r for r in b462 if abs(float(r["c_A"]) - t7["c_A"]) < 0.006 and abs(float(r["c_B"]) - t7["c_B"]) < 0.006]
    checks.append(("PC1 T7 selected and kept by B4", bool(c62["PC1_pass"]) and len(t7row) == 1 and not T(t7row[0]["reject_B4"]), "T7 kept"))
    chk("PC1 colours", f"c = {round(t7['c_A'], 2)} / {round(t7['c_B'], 2)}")
    chk("T7 F184 ratio", f"is not flagged ({float(t7row[0]['fwhm184_ratio_A']):.1f}x)")
    chk("PC2", f"{c62['PC2_selected']} of {c62['PC2_with_both_pass_SN10_pair']} recoverable")
    pur = rows(o62 / "purity_1062_a5.csv")
    pt = {}
    for t in (1, 2, 3):
        sel = [r for r in pur if tier(r["c_A"], r["c_B"]) == t]
        pt[t] = (sum(T(r["in_cao_final"]) for r in sel), len(sel))
    chk("1062 tier purity", f"tier 1 {pt[1][0]}/{pt[1][1]}, tier 2 {pt[2][0]}/{pt[2][1]}, tier 3 {pt[3][0]}/{pt[3][1]}")
    lost = sum(T(b["reject_B4"]) and T(p["in_cao_final"]) for b, p in zip(b462, pur))
    chk("B4 on 1062", f"removes {sum(T(b['reject_B4']) for b in b462)} sources not in, and {lost} in, the final candidate list of Cao et al.")
    r1 = [r for r in rows(o53 / "recall_1053_a5_R1.csv") if r["total_recall_c-0.9"] not in ("", "nan", "NaN")]
    col = min(float(r["colour_recall_c-0.9"]) for r in r1)
    tot = [float(r["total_recall_c-0.9"]) for r in r1]
    lo, hi = min(float(r["f129_lo"]) for r in r1), max(float(r["f129_hi"]) for r in r1)
    chk("recall", f"at least {round(col, 2)} at F129 {lo:.0f}-{hi:.1f} but {round(min(tot), 2)}-{round(max(tot), 2)} after crowding")
    r4 = [r for r in rows(o53 / "recall_1053_a5_R1.csv") if r["total_recall_c-0.56"] not in ("", "nan", "NaN")]
    c4 = [float(r["colour_recall_c-0.56"]) for r in r4]; t4 = [float(r["total_recall_c-0.56"]) for r in r4]
    chk("T4 recall", f"colour recall is only {min(c4):.2f}-{max(c4):.2f} ({min(t4):.2f}-{max(t4):.2f} with crowding)")
    bl = json.loads((o53 / "b4_loss_1053.json").read_text())

    def pct(d):
        f = [l / n for n, l in zip(d["n"], d["lost"]) if n]
        return 100 * min(f), 100 * max(f), 100 * sum(d["lost"]) / sum(d["n"])
    a_, r_ = pct(bl["all_cells"]), pct(bl["region_294p21"])
    chk("B4 point-source loss", f"it removes {a_[0]:.1f}-{a_[1]:.1f}% per F129 bin (1 mag; 21-22.5 last) over 16-22.5 across all {bl['cells_used']:,} cells")
    chk("B4 point-source loss overall and 294p21", f"({a_[2]:.1f}% overall), and {r_[0]:.1f}-{r_[1]:.1f}% in the {bl['cells_294p21']} cells of region 294p21 ({r_[2]:.1f}% overall")
    cl = rows(o53 / "cell_lb.csv")
    L = [float(r["l"]) for r in cl]; B = [float(r["b"]) for r in cl]
    chk("cell l/b range", f"(median source position) l = {min(L):.1f}-{max(L):.1f} deg, b = {min(B):.1f} to {max(B):+.1f} deg")
    chk("cells without two visits and abs-unchecked", f"the {cut['cells_with_passes'] - cut['cells_searched']} cells excluded by calibration and the {cut['cells_skipped_no_visits']} without two visits; "
        f"the absolute 2MASS check of the first visit in {sum(r['status'] == 'ok (abs unchecked)' for r in rows(o53 / 'calib_cells.csv'))} searched cells")
    checks.append(("images labelled rejected", entry.count("(rejected;") >= 3 and "rejected because its F184 catalogue entry" in entry, "labels and caption say rejected"))
    checks.append(("cell_lb covers every searched cell", len(cl) == cut["cells_searched"], "len(cell_lb) == cells_searched"))
    chk("B4 either-visit rule", "reject if the F184 catalogue entry is flagged extended in either visit")
    cal = rows(o53 / "calib_cells.csv")
    searched = [r["cell"][:6] for r in cal if r["status"].startswith("ok")]
    sb = rows(o53 / "stageB.csv")
    passed = [r for r in sb if T(r["survives"])]
    k = sum(r["cell"].startswith("280m12") for r in passed)
    lam = len(passed) * searched.count("280m12") / len(searched)
    p = 1 - sum(math.exp(-lam) * lam ** i / math.factorial(i) for i in range(k))
    chk("280m12 clustering", f"{k} of the {len(passed)} sources that passed the image and 2MASS checks were in region 280m12 ({searched.count('280m12')} of {len(searched)} cells; Poisson p = {round(p, 4)})")
    bad = 0
    for name, ok, text in checks:
        print(("PASS" if ok else "FAIL"), name, "" if ok else f"(expected text: {text!r})")
        bad += not ok
    print(f"{len(checks) - bad} PASS, {bad} FAIL")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
