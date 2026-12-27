"""Recompute the page's numbers from the attached tables and compare the page with them line by line.
usage: verify.py <attachments> <entry.md>   (Python 3, no packages, < 5 s)
Recomputed: colour cuts and the size, significance and band agreement of each motion (candidates.csv, RULES2.json, sigma2.json), motions per year, image reviews
(judge*.txt with img_key*.json), false-motion rate (eval.json), star leak and forecast totals (from the tile and type values in the run's result files).
Not recomputed: photometry, blending and empty-place rules, the forecast models themselves; these need the code branch and the catalogues."""
import csv, json, math, sys
from pathlib import Path
A = Path(sys.argv[1]) if len(sys.argv) > 1 else None; bad = 0
def ok(c, what):
    global bad
    bad += not c; print("PASS" if c else "FAIL", what)
def interp(x, xs, ys):
    if x <= xs[0]: return ys[0]
    for i in range(1, len(xs)):
        if x <= xs[i]: return ys[i - 1] + (ys[i] - ys[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1])
    return ys[-1]
def values(A, check=lambda c, w: None):
    J = lambda f: json.loads((A / f).read_text("utf8")); F = lambda r, k: float(r[k]) if r[k] else math.nan; C = list(csv.DictReader(open(A / "candidates.csv", encoding="utf8"))); R, SG, EV, LK, TL, FC, CT, PH, ST = (J(f) for f in ("RULES2.json", "sigma2.json", "eval.json", "leak.json", "tiles.json", "forecast.json", "controls.json", "photometry.json", "status.json"))
    sig = lambda b, m: max(interp(m, SG[b]["m"], SG[b]["s"]), .035); n = len(C); w = dict(colour=0, motion=0, pm=0); ns = {}
    for r in C:
        m = {b: F(r, b) for b in ("f087", "f106", "f129", "f146", "f213")}; e = {b: F(r, b + "_err") for b in m}; t = lambda a, b: math.sqrt(e[a] ** 2 + e[b] ** 2 + .02 ** 2); c1, c2 = m["f129"] - m["f146"], m["f106"] - m["f129"]; S = 1.0857
        g = c1 < R["k1_f129_f146_max"] + .002 and c1 + 2 * t("f129", "f146") < R["k1_plus_2sigma_max"] + .002 and c2 > R["k2_f106_f129_min"] and c2 - 2 * t("f106", "f129") > R["k2_minus_2sigma_min"] and e["f129"] < S / 8 and e["f146"] < S / 8 and e["f106"] < S / 5
        g &= (m["f087"] if m["f087"] == m["f087"] else PH["f087_3sigma_limit"]) - m["f129"] > R["k3_f087_f129_min"]; g &= not (m["f213"] == m["f213"] and e["f213"] < S / 3 and m["f129"] - m["f213"] >= R["k4_f129_f213_max"]); jh = F(r, "J_eso") - 1.192 - F(r, "H_eso") + 1.605; g &= not jh - 3.2 * (.02 + .1 * 10 ** (.4 * (m["f129"] - 23.6))) >= R["k5_video_j_h_vega_minus_2sigma_max"]; w["colour"] += not g
        o = {b: (F(r, f"dra_{b}_arcsec"), F(r, f"ddec_{b}_arcsec")) for b in "JHY"}; s = {b: sig(b, F(r, b + "_eso")) for b in o}; d = {b: math.hypot(*o[b]) for b in o}; other = [b for b in "HY" if d[b] == d[b]]; ns[r["name"]] = d["J"] / s["J"]
        h = d["J"] >= .30 and d["J"] >= 5 * s["J"] and other and all(d[b] >= 3 * s[b] and math.dist(o[b], o["J"]) <= 3 * math.hypot(s[b], s["J"]) + .002 for b in other) and F(r, "J_eso") < R["video_j_eso_max"]; w["motion"] += not h
        w["pm"] += abs(d["J"] / F(r, "years") * 1000 - F(r, "pm_mas_yr")) > 1
    check(w["colour"] == 0, f"all {n} candidates pass the colour cuts"); check(w["motion"] == 0, f"all {n} candidates pass the size, significance and band rules of the motion test"); check(w["pm"] == 0, "motions per year")
    K1, K2 = J("img_key.json"), J("img_key2.json"); V = lambda f: {l.split("|")[0]: l.split("|")[1:4] for l in (A / f).read_text("utf8").splitlines() if l.strip()}; V1, V2 = V("judge.txt"), V("judge2.txt"); check(set(V1) == set(K1) and set(V2) == set(K2), "every item was judged")
    kinds = lambda K, V, k: [V[i][2] for i in K if K[i]["kind"] == k]; mc, sc = kinds(K1, V1, "moving control"), kinds(K1, V1, "still control"); mc2, sc2 = kinds(K2, V2, "moving control"), kinds(K2, V2, "still control"); byv = {K1[i]["vid"]: V1[i] for i in K1}; byv2 = {K2[i]["vid"]: V2[i] for i in K2}
    fin = {int(r["video_row"]): byv2.get(int(r["video_row"]), byv[int(r["video_row"])]) for r in C}; moved = sum(v[2] == "moved" for v in fin.values()); unsure = [r["name"] for r in C if fin[int(r["video_row"])][2] == "cannot tell"]; check(not any("no" in v[:2] or v[2] == "not moved" for v in fin.values()), "no candidate was judged absent or still"); check(len(unsure) == 1 and moved + 1 == n, "one candidate could not be decided")
    a = EV["A_compact"]["0-24.2"]; check(abs(a["all"] / a["tested"] - a["rate"]) < 1e-5, "false-motion rate"); jv = sorted(F(r, "J_eso") - 1.192 for r in C); pm = [F(r, "pm_mas_yr") for r in C]; M = J("gate1.json")["M_J"]; M = [min(M[k] for k in ("T4", "T5", "T6", "T7")), max(M[k] for k in ("T4", "T5", "T6", "T7"))]; D = lambda j, x: 10 ** ((j - x) / 5 + 1)
    e4 = sum(TL["expected_T4plus"]); f = {k.split()[0]: v for k, v in FC.items() if isinstance(v, dict) and "total" in v}; rng = [FC[k]["total"] for k in ("height 200 pc", "height 400 pc", "Best+2021 densities")]; cor = FC["3 thick disc = corrected"]
    check(abs(sum(cor["by_type"].values()) - cor["total"]) < .4 and abs(sum(cor["by_tile_w_c_e"]) - cor["total"]) < .1, "corrected forecast adds up"); check(abs(e4 - TL["expected_total"]) < .02, "forecast by tile adds up"); col = LK["galaxies"]; check(sum(col["pass_colour"]) == 0, "no compact galaxy passes the colour cuts")
    lk = LK["SUMMARY"]; check(abs(sum(lk["star_leak"][:4]) - lk["star_leak"][4]) < .003, "star leak adds up"); weak = [r for r in C if r["weak"]]; edge = [34.9625, 36.0375]; check([sum(F(r, "ra_deg_video") < edge[0] for r in C), sum(edge[0] <= F(r, "ra_deg_video") < edge[1] for r in C), sum(F(r, "ra_deg_video") >= edge[1] for r in C)] == TL["found"], "counts by tile")
    T4s = sum(LK["T_planted"][f"T{t}"]["both"] for t in range(4, 10)); T4f = sum(LK["T_planted"][f"T{t}"]["in_field"] for t in range(4, 10)); d_ = CT["direction"]; t2 = CT["shellqs_T2"]; check(t2["moved"] and not t2["passes_cuts"], "known T2 dwarf: moves, and is rejected by the colour cuts")
    nm = lambda r: r["name"]; row = lambda r: f'| {nm(r)} | {F(r, "J_eso") - 1.192:.2f} | {F(r, "f129"):.2f} | {F(r, "f106") - F(r, "f129"):.2f} | {F(r, "f129") - F(r, "f146"):.2f} | {r["pm_ra_mas_yr"]} | {r["pm_dec_mas_yr"]} | {r["pm_err_mas_yr"]} | {F(r, "years"):.1f} | {ns[nm(r)]:.1f} |'
    find = lambda s: next(r for r in C if s in r["weak"]); faint = [r for r in C if "faint limit" in r["weak"]]; check(len(faint) == 2 and len(weak) == 4, "four weak candidates"); check({round(ns[nm(r)], 1) for r in faint} == {5.3}, "the two faintest are at 5.3 sigma")
    near = lambda ra, de: min(C, key=lambda r: math.hypot(F(r, "ra_deg_2026_95") - ra, F(r, "dec_deg_2026_95") - de)); v23, gold = near(34.253863, -4.676594), near(36.65805, -4.106899)
    return dict(area=J("gate1.json")["area_J"], n=n, jlo=f"{jv[0]:.1f}", jhi=f"{jv[-1]:.1f}", pmlo=f"{min(pm):.0f}", pmhi=f"{max(pm):.0f}", moved=moved, unsure=unsure[0], nmc=len(mc), mcok=mc.count("moved"), nsc=len(sc), scbad=sc.count("moved"), nmc2=len(mc2), mc2ok=mc2.count("moved"), nsc2=len(sc2), sc2bad=sc2.count("moved"), bigm=sum(K1[i]["kind"] == "moving control" and K1[i]["offset"] > .5 for i in K1),
        fm=f'{100 * a["rate"]:.2f}', fmu=f'{100 * a["upper95"]:.2f}', fmn=a["all"], fmt=f'{a["tested"]:,}', leak=f'{lk["star_leak"][4]:.2f}', leaku=f'{LK["LIMIT"]["leak_95pct_upper"]:.2f}', ngal=f'{sum(col["compact_galaxies"]):,}', real=sum(LK["check_red_side_movers"]["real"]), model=f'{sum(LK["check_red_side_movers"]["model"]):.0f}', exp0=f'{lk["T4plus_expected"][4]:.1f}', exp4=f"{e4:.1f}", exp6=f'{cor["total"]:.1f}', e6lo=f"{min(rng):.0f}", e6hi=f"{max(rng):.0f}", s1=f'{FC["1 J detection"]["total"]:.1f}', s2=f'{FC["2 velocities"]["total"]:.1f}',
        surv=f"{100 * T4s / T4f:.0f}", along=d_["along"], against=d_["against"], dn=f"{D(jv[0], M[1]):.0f}-{D(jv[0], M[0]):.0f}", df=f"{D(jv[-1], M[1]):.0f}-{D(jv[-1], M[0]):.0f}", tw=TL["found"][0], tc=TL["found"][1], te=TL["found"][2], xw=f'{cor["by_tile_w_c_e"][0]:.1f}', xc=f'{cor["by_tile_w_c_e"][1]:.1f}', xe=f'{cor["by_tile_w_c_e"][2]:.1f}', w_t2=nm(find("nearer T2")), w_a=nm(faint[0]), w_b=nm(faint[1]), t2off=f'{math.hypot(*t2["offset_J"]):.2f}', v23=nm(v23), gold=nm(gold), nother=n - 2, table="\n".join(row(r) for r in C), **ST)
if __name__ == "__main__":
    page = Path(sys.argv[2]).read_text("utf8"); v = values(A, ok); want = (A / "template.md").read_text("utf8").format_map(v).rstrip("\n").split("\n"); got = page.rstrip("\n").split("\n"); fence = [i for i, l in enumerate(got) if l == "---"][:2]; wf = [i for i, l in enumerate(want) if l == "---"][:2]
    for part, g, q in (("front matter", got[:fence[1]], want[:wf[1]]), ("body", got[fence[1]:], want[wf[1]:])):
        diff = [(x, y) for x, y in zip(g, q) if x != y]; ok(not diff and len(g) == len(q), f"{part}: {len(q)} lines agree with the tables"); [print("   page: ", x[:160], "\n   table:", y[:160]) for x, y in diff[:5]]
    ok(sum(l.startswith("| J02") for l in got) == v["n"], "one table row per candidate"); print("failed:", bad); sys.exit(bad > 0)
