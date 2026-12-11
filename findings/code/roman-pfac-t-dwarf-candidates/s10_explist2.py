"""S10 per-exposure list for 515 and 764 (for the page): every prism exposure whose undispersed position of the target is on a
detector (pre-flight), whether it was used, and why not. Used / SUSPECT / off-array come from the files; the other reasons are
the rule outcomes recorded in pf/PLAN.md S10 (cross-checked against the exposure lists at each stage).
Usage (from the roman-survey folder): python -I pf/spec2/post/explist2.py > pf/spec2/post/explist_s10.txt"""
import re
S2 = "pf/spec2"
WHY = {  # rule outcomes, pf/PLAN.md amendment S10 and its notes
    "515": {"0007_wfi12": "trace model: left out of the SCA12 g07 group (with it the blue-edge fit fails the geometry rule); flux rule 0.63 in the 3-exposure group",
            "0010_wfi12": "flux rule (S4): 0.44 of its group", "0011_wfi12": "width rule (S2)"},
    "764": {"0002_wfi17": "S1 rule 3 after tile fit: outside the hull of the trace-model stars, 1 check star",
            "0003_wfi17": "S1 rule 3 after tile fit: outside the hull of the trace-model stars, 1 check star",
            "0005_wfi17": "S1 rule 3 after tile fit: outside the hull of the trace-model stars, 1 check star",
            "0006_wfi17": "S1 rule 3 after tile fit: outside the hull of the trace-model stars, 1 check star",
            "0004_wfi17": "width rule (S2, doubled image); flux rule 0.43",
            "0007_wfi18": "trace model: SCA18 g07 group fails the geometry rule (leave-one-out a 1.67 px)",
            "0008_wfi18": "trace model: SCA18 g07 group fails the geometry rule (leave-one-out a 1.67 px)",
            "0009_wfi18": "trace model: SCA18 g07 group fails the geometry rule (leave-one-out a 1.67 px)",
            "0010_wfi18": "flux rule (S4): 0.54 of its group", "0011_wfi18": "width rule (S2)"}}
names = lambda f: [l.split(":")[0].split("/")[-1][:-4] for l in open(f, encoding="utf-8").read().split() if l.strip()]
for tag in ("515", "764"):
    pf = open(f"{S2}/preflight_{tag}.txt", encoding="utf-8").read()
    blocks = re.findall(r"^(r01\S+)\s+eng_q (\S+).*?on array (True|False)", pf, re.M | re.S)
    allx, mid, fin = names(f"{S2}/specs_{tag}_all.txt"), names(f"{S2}/specs_{tag}.txt"), names(f"{S2}/specs_{tag}_final.txt")
    print(f"== {tag}")
    cnt = {}
    for e, q, on in blocks:
        prog = "1088" if e.startswith("r01088") else "1084"; key = e.split("_", 1)[1].replace("_prism", "")
        if e in fin: why = "USED"
        elif q != "OK": why = f"pipeline flag {q} (S1)"
        elif on == "False": why = "trace and blank apertures run off the array (pre-flight)"
        else:
            why = WHY[tag][key]
            # consistency: trace-model drops are absent from the all-list; width/flux drops are in all but not mid; rule 3 in mid but not final
            if why.startswith("trace model"): assert e not in allx, e
            elif why.startswith("S1 rule 3"): assert e in mid and e not in fin, e
            else: assert e in allx and e not in mid, e
        c = cnt.setdefault(prog, [0, 0]); c[0] += 1; c[1] += why == "USED"
        print(f"  {prog} {e}  {why}")
    assert sorted(fin) == sorted(e for e, _, _ in blocks if e in fin)
    for p, (n, u) in sorted(cnt.items(), reverse=True):
        print(f"program {p}: {n} detector-exposures cover {tag}, {u} used")
