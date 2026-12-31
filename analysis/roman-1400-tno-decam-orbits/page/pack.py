"""Compact tables for the page from the committed result files (100 MB): every chance search with its best 2025 score, and every path of a search that reaches 8.0 in 2024 (the limits are 9.4 and 10.0). verify.py works from these alone.
usage: pack.py <results dir> <objects.csv of the first page> <page dir> <docs/prereg.md> <output dir>"""
import csv, json, re, shutil, sys
from pathlib import Path
R, MAIN, PG, PRE, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5]); OUT.mkdir(parents=True, exist_ok=True); J = lambda n: json.loads((R / n).read_text("utf8")); ids = J("R1400-D014_limits.json")["ids"]; f = lambda x, n=4: "" if x is None else f"{x:.{n}g}" if n > 6 else f"{x:.{n}f}"
def write(n, head, rows):
    with open(OUT / n, "w", newline="", encoding="utf8") as h: w = csv.writer(h, lineterminator="\n"); w.writerow(head.split()); w.writerows(rows)
    print(n, len(rows), "rows", (OUT / n).stat().st_size)
def peak(i, kind, value, k, c):
    a, b = c["d25"], c["d24"]; band = [f(a["bands"].get(x, [0, 0])[m] + b["bands"].get(x, [0, 0])[m], 3) if "bands" in a and "bands" in b else "" for x in "gri" for m in (0, 1)]
    return [i, kind, value, k, f(c["score"]), a["nights"], a["positive"], f(a["amp"]), f(a["info"]), f(b["score"]), b["nights"], b["positive"], f(b["without_best"]), f(b["amp"]), f(b["info"]), f(c["roman"]), *band]
S, P, PL, N, G, T = [], [], [], [], [], []
for i in ids:
    for kind, n25, n24 in (("shift", "null25", "null24"), ("shift_a17", "null25_a17", "null24_a17")):
        for r in J(f"{i}_{n25}.json")["res"]: S.append([i, kind, f(r["shift"]), f(r["best"], 6)])
        for r in J(f"{i}_{n24}.json")["res"]: P += [peak(i, kind, f(r["shift"]), k, c) for k, c in enumerate(r["peaks"]) if c["d24"]["score"] >= 8]
    for n, r in enumerate(J(f"{i}_shuffle25.json")["res"]): S.append([i, "shuffle", n, f(r["best"], 6)]); P += [peak(i, "shuffle", n, k, c) for k, c in enumerate(r["peaks"]) if c["d24"]["score"] >= 8]
    P += [peak(i, "own", "", k, c) for k, c in enumerate(J(f"{i}_open24.json")["peaks"])]
    for dm in ("0.0", "0.5"):
        pk = {r["k"]: r["peaks"] for r in J(f"{i}_plant24_dm{dm}.json")["res"]}
        for r in J(f"{i}_judge24_dm{dm}.json")["res"]:
            row = [i, dm, r["k"]]
            for w in ("shifts15", "A17"): k = r["kept"][w]; row += [len(r["passed"][w]), "" if k is None else f(max(r["off"][w]), 3), "" if k is None else f(pk[r["k"]][k]["score"])]
            PL.append(row)
acc = [z["id"] for z in J("ranges.json")]; O = {r["id"]: r for r in csv.DictReader(open(MAIN))}; orb = []; row = lambda i, F: [i, O[i]["mag_median"], F["epoch_mjd_tdb"], *map(repr, F["p"]), *(repr(x) for r in F["B"] for x in r), *(repr(F["C"][m][n]) for m in range(6) for n in range(m, 6)), *(f(F[f"s{y}"]["score"], 6) for y in (2025, 2024))]
TG = [r["id"] for r in O.values() if r["group"] == "accepted" and r["set"] in ("search", "development") and float(r["mag_median"]) < 25 and r["id"] != "R1400-S084"]; assert len(TG) == 23 and set(ids) <= set(TG)
for z in J("ranges.json"):
    i = z["id"]; F = J(f"{i}_final.json"); orb.append(row(i, F)); q = J(f"{i}_nights.json")
    N += [[i, r["season"], r["night"], *(f(r["elements"][k], 9) for k in "aeiq"), f(max(r["moved"]))] for r in q["res"]]
    for k in "aeiq": v = z["ranges"][k]; G.append([i, k, f(z["joint"][k], 10), *(f(x, 9) for x in v["fit95"]), *([""] * 2 if not v["planted"] else (f(x, 9) for x in v["planted"])), z["planted_right"]])
orb.append(row("R1400-S084", J("R1400-S084_final.json"))); N23 = {m[1]: int(m[2] or 0) for m in re.finditer(r"^(R1400-\w+) .*?(?:nights (\d+) bands|no detectors)", (R / "coverage_2023.txt").read_text("utf8"), re.M)}; write("targets.csv", "id AB tested nights_2023", [[i, O[i]["mag_median"], "yes" if i in ids else "no", N23.get(i, "") if i in acc else ""] for i in sorted(TG)])
RV = []
for i in ("D026", "D044", "S126"):  # note A30
    q = J(f"R1400-{i}_reversed.json"); b = q["peaks2024"][0]; RV += [[q["id"], 2024, "own", "", f(b["score"]), f(b["from_joint_orbit"])], [q["id"], 2025, "own", "", f(q["s2025"]["score"]), f(q["s2025"]["from_joint_orbit"])]] + [[q["id"], y, "shifted", f(r["shift"]), f(r["score"]), ""] for y in (2024, 2025) for r in q[f"shifted{y}"]]
write("reversed.csv", "id season kind shift score from_joint_orbit_arcsec", RV)
for i in ("R1400-D032", "R1400-D044", "R1400-S146"):
    s, p, t = J(f"{i}_shift23.json"), J(f"{i}_plant23.json"), J(f"{i}_test23.json"); T += [[i, "shifted", f(r["shift"]), f(r["score"]), r["nights"], r["positive"], f(r["amp"]), f(r["info"])] for r in s["res"]]; T += [[i, "planted", f(r["shift"]), f(r["score"]), r["nights"], r["positive"], f(r["amp"]), f((r["expected"] / 10 ** (-.4 * r["dm"])) ** 2)] for r in p["res"]]; o = t["own"]; T.append([i, "own", f(max(s["region"])), f(o["score"]), o["nights"], o["positive"], f(o["amp"]), f(o["info"])])
write("searches.csv", "id kind value best_2025", S); write("peaks.csv", "id kind value rank s25 nights25 positive25 amp25 info25 s24 nights24 positive24 s24_without_best_night amp24 info24 roman g_num g_den r_num r_den i_num i_den", P); write("planted.csv", "id mag_fainter k passed_registered off_registered s25_registered passed_a17 off_a17 s25_a17", PL)
write("orbits.csv", "id AB epoch_mjd_tdb p1 p2 p3 p4 p5 p6 b11 b12 b13 b21 b22 b23 b31 b32 b33 " + " ".join(f"c{m}{n}" for m in range(1, 7) for n in range(m, 7)) + " final2025 final2024", orb); write("nights.csv", "id season night a e i q moved_arcsec", N); write("ranges.csv", "id element joint fit_lo fit_hi planted_lo planted_hi planted_n", G); write("test2023.csv", "id kind value score nights positive amp info", T)
for n in ("parent_compare.json", "shuffle25.json", "shufflewho.json", "controls_compare.json", "known_objects.json", "known_own_dates.json", "amp24.txt", "clipcheck.json", "nightshare.json", "times.json", "verdicts.json", "mpc_files.json", "neptune_a.json"): shutil.copyfile(R / n, OUT / n)
shutil.copyfile(PG / "template.md", OUT / "template.md"); shutil.copyfile(PG / "verify.py", OUT / "verify.py"); shutil.copyfile(PRE, OUT / "prereg.md"); print("files", len(list(OUT.iterdir())), "bytes", sum(x.stat().st_size for x in OUT.iterdir()))
