"""Recompute the page's numbers from the attached tables. usage: verify.py <attachments> <entry.md>   (standard library, < 5 s)
Every number is computed here from the tables (not read from the run's own summary), put into the page's template, and the page must then agree
with it line by line, front matter and body apart. Not recomputed: the area (area.txt), the planted-asteroid totals (asteroid_counts.txt), offsets of known objects (known.csv holds the predicted places) places of known objects outside the images (nearby.csv, from JPL Horizons and published orbits), the signal, thresholds and recoveries of the image test (forced.csv; from forced.py and the images), the commit hashes, and plain text."""
import csv
import json
import math
import re
import sys
from pathlib import Path
from statistics import median

A, page = Path(sys.argv[1]), Path(sys.argv[2]).read_text("utf8"); rd = lambda f: list(csv.DictReader(open(A / f, encoding="utf8"))); J = lambda f: json.loads((A / f).read_text("utf8")); F = float; bad = 0


def ok(c, what):
    global bad
    bad += not c; print("PASS" if c else "FAIL", what)


O, D, PL, AS, CT, K = rd("objects.csv"), rd("detections.csv"), rd("planted.csv"), rd("asteroids.csv"), rd("controls.csv"), {k["name"]: k for k in rd("known.csv")}; PR, ST, IN, EX = J("prior.json"), J("status.json"), J("interim.json"), J("example.json"); by = {}
for d in D: by.setdefault(d["id"], []).append(d)
# 1. objects.csv against the single detections: counts, epochs, arc, motion, magnitude, and the acceptance rule
w = dict(n=0, ep=0, arc=0, rate=0, mag=0, rule=0)
for r in O:
    d = by[r["id"]]; t = [F(x["mjd_utc_mid"]) for x in d]; m = sum(t) / len(t); s2 = sum((x - m) ** 2 for x in t); a0, d0 = F(r["ra_deg"]), F(r["dec_deg"]); c = math.cos(math.radians(d0))
    ve = sum((x - m) * (F(q["ra_deg"]) - a0) for x, q in zip(t, d)) / s2 * 150 * c; vn = sum((x - m) * (F(q["dec_deg"]) - d0) for x, q in zip(t, d)) / s2 * 150; ep = {(q["exposure"][8:11], re.search(r"f\d{3}", q["exposure"])[0]) for q in d}
    w["n"] += len(d) != int(r["n_det"]); w["ep"] += len(ep) != int(r["n_epochs"]); w["arc"] += abs(max(t) - min(t) - F(r["arc_days"])) > .002; w["rate"] += math.hypot(ve - F(r["rate_ra_arcsec_h"]), vn - F(r["rate_dec_arcsec_h"])) > .02; w["mag"] += abs(median(F(q["mag_ab"]) for q in d) - F(r["mag_median"])) > .0002
    good = len(d) >= 6 and len(ep) >= 3 and F(r["chi2_per_dof"]) < 4.5 and F(r["dist_lo_au"]) >= 8; strong = len(ep) >= 4 or len(d) >= 8; w["rule"] += not (good and (strong != (r["group"] == "provisional"))); w["rule"] += (r["group"] == "accepted") and F(r["worst_leave_one_out_sigma"] or 0) > 3
for k, q in (("n", "detections per object"), ("ep", "epochs per object"), ("arc", "arc lengths"), ("rate", "motions"), ("mag", "magnitudes"), ("rule", "acceptance rule and leave-one-out")): ok(w[k] == 0, f"{len(O)} objects: {q}")
ok(all((F(r["ra_deg"]) >= 36.6) == (r["set"] == "development") for r in O), "tuning strip is RA above 36.6"); ok(len({x["exposure"] + x["ra_deg"] + x["dec_deg"] for x in D}) == len(D), "no detection used twice")
# 2. values for the page
g = lambda s, k: sum(r["set"] == s and r["group"] == k for r in O); S = [r for r in O if r["group"] == "accepted" and r["set"] == "search"]; rule = lambda s: sum(r["set"] == s and r["group"] != "provisional" for r in O); dist = [F(r["dist_best_au"]) for r in S]; arcs = [F(r["arc_days"]) for r in S]; word = {1: "one", 2: "two", 3: "three"}
three = [r["id"] for r in S if r["n_epochs"] == "3"]; ok(sum(30 <= x < 50 for x in dist) > .7 * len(dist), "mostly 30-50 au"); ok(all(4 <= int(r["n_epochs"]) <= 6 for r in S if r["id"] not in three), "otherwise 4 to 6 epochs"); mags = [F(r["mag_median"]) for r in S]; ok(median(int(r["n_det"]) for r in S) == round(median(int(r["n_det"]) for r in S)), "median number of detections is whole")
acc = lambda p: int(p["n_det"]) >= 6 and (int(p["n_det"]) >= 8 or int(p["n_epochs"]) >= 4) and p["chi2_per_dof"] != "" and F(p["chi2_per_dof"]) < 4.5; P4 = [p for p in PL if int(p["epochs_covered_twice"]) >= 4]
rate = lambda a, b: round(100 * sum(acc(p) for p in P4 if a <= F(p["mag_F087"]) < b) / sum(a <= F(p["mag_F087"]) < b for p in P4)); astr = lambda s: sum(a["set"] == s and int(a["n_det"]) >= 6 and (int(a["n_det"]) >= 8 or int(a["n_epochs"]) >= 4) and F(a["chi2_per_dof"]) < 4.5 and F(a["dist_lo_au"]) >= 8 for a in AS); ok(all(a["n_epochs"] == "3" for a in AS if int(a["n_det"]) >= 6 and (int(a["n_det"]) >= 8 or int(a["n_epochs"]) >= 4) and F(a["chi2_per_dof"]) < 4.5 and F(a["dist_lo_au"]) >= 8), "the accepted planted asteroid has 3 epochs")
key = J("review_key2.json"); v = {n: l.split()[0] for l in (A / "review_round2.txt").read_text().splitlines() if l.strip() for n in l.split()[1:]}; k1 = J("review_key1.json"); v1 = {n: l.split()[0] for l in (A / "review_round1.txt").read_text().splitlines() if l.strip() for n in l.split()[1:]}; real = [n for n in key if key[n]["kind"] == "real"]
ok(set(v) == set(key) and all((v[n] == "MOVING") == (n in real) for n in key), "round 2: all real cases moved, no decoy"); ok(set(v1) == set(k1) and all((v1[n] == "MOVING") == (k1[n]["kind"] == "real") for n in k1), "round 1 verdicts were right too")


def held(s, fF, fP, bright, groups=("accepted", "known", "failed")):  # bright: 0 all, 1 brighter than AB 26, 2 the rest
    q = [(fF * int(r["heldout_F106_exposures"]) + fP * int(r["heldout_pass73_exposures"]), fF * int(r["heldout_F106_seen"]) + fP * int(r["heldout_pass73_seen"])) for r in O if r["group"] in groups and r["set"] in s and (not bright or (F(r["mag_median"]) < 26) == (bright == 1))]; q = [x for x in q if x[0] >= 2]; return sum(x[1] > 0 for x in q), len(q)


of = lambda x: f"{x[0]} of {x[1]}"; s1, d1 = ("search",), ("development",); two = [r for r in O if int(r["heldout_F106_exposures"]) + int(r["heldout_pass73_exposures"]) >= 2]; hf = sum(int(r["heldout_false_places"]) for r in two); ok(sum(int(r["heldout_false_seen"]) for r in two) == 0, "no detection at the false places"); ok(all(int(r["heldout_F106_seen"]) <= int(r["heldout_F106_exposures"]) and int(r["heldout_pass73_seen"]) <= int(r["heldout_pass73_exposures"]) for r in O), "seen not above looked at")
kn = {r["known"].split(" = ")[0].split(" (")[0]: r for r in O if r["known"]}; ok(set(kn) - {"J022540.9-044643"} == set(K), "known objects in both tables"); rng = lambda k: f"{F(kn[k]['dist_lo_au']):.1f}-{F(kn[k]['dist_hi_au']):.1f}"
for k, q in K.items(): off = math.hypot((F(q["our_ra_deg"]) - F(q["predicted_ra_deg"])) * math.cos(math.radians(F(q["our_dec_deg"]))), F(q["our_dec_deg"]) - F(q["predicted_dec_deg"])) * 3600; ok(abs(off - F(q["offset_arcsec"])) < .1, f"{k}: offset"); ok(not q["orbit_distance_au"] or F(kn[k]["dist_lo_au"]) <= F(q["orbit_distance_au"]) <= F(kn[k]["dist_hi_au"]), f"{k}: distance of its orbit inside our range")
area = re.search(r"any epochs >= 3 epochs: development ([\d.]+), search ([\d.]+)", (A / "area.txt").read_text()); ac = (A / "asteroid_counts.txt").read_text(); far = sorted(S, key=lambda r: -F(r["dist_lo_au"]))[:2]; oo = lambda k: F(K[k]["offset_arcsec"]); a8 = held(s1, 1, 1, 0); b8 = held(s1, 1, 1, 1); i = IN["all, both sets"]; n5 = re.search(r"Development set: ([\d,]+)", ac)[1]
V = dict(n_new=len(S), n_dev=g("development", "accepted"), dmin=round(min(dist)), dmax=round(max(dist)), arc0=f"{min(arcs):.1f}", arc1=f"{max(arcs):.1f}", three_word=word[len(three)], hw=round(100 * median((F(r["dist_hi_au"]) - F(r["dist_lo_au"])) / 2 / F(r["dist_best_au"]) for r in S)), mmed=f"{median(mags):.1f}", hs_seen=a8[0], hs_n=a8[1], hs_bseen=b8[0], hs_b=b8[1], rev_real=len(real), rev_dec=len(key) - len(real) - 1, today=PR["date"], ex_id=EX["id"], area_s=area[2], area_d=area[1],
         k_n=len(kn), vg=round(oo("2025 VG39")), c_acc=sum(int(c["accepted"]) for c in CT), c_n=len(CT), p_ok=rate(22.5, 26.5), p_faint=rate(26.5, 27), hf_seen=0, hf_n=f"{hf:,}", rule_s=rule("search"), rule_d=rule("development"), kc_sources=PR["sources"], kc_result=PR["result"], kn_s=g("search", "known"), kn_d=g("development", "known"), fail_s=g("search", "failed"), fail_d=g("development", "failed"), prov_s=g("search", "provisional"), prov_d=g("development", "provisional"), ndet_med=round(median(int(r["n_det"]) for r in S)), id3=" and ".join(three), b50=sum(F(r["dist_lo_au"]) > 50 for r in S),
         xb_o=oo("XMM35B"), xb_d=K["XMM35B"]["orbit_distance_au"], xb_r=rng("XMM35B"), xa_o=oo("XMM38A"), xa_d=K["XMM38A"]["orbit_distance_au"], xa_r=rng("XMM38A"), xd_o=oo("XMM40D"), xd_d=K["XMM40D"]["orbit_distance_au"], xd_r=rng("XMM40D"), tp_o=oo("2015 TP362"), tp_r=rng("2015 TP362"), rz_o=oo("2017 RZ137"), rz_r=rng("2017 RZ137"), jo_r=rng("J022540.9-044643"), vg_r=rng("2025 VG39"),
         a_n=f"{1500 * ac.count('with 6+'):,}", a_acc=word.get(astr("search"), astr("search")), ad_acc=astr("development"), ad_n=n5, rev_rest=rule("search") - len(real), n24=sum(m < 24.5 for m in mags), f_link=f"{ST['f106_linked']:,}", f_list=f"{ST['f106_listed']:,}", f_miss=word[ST["others_missing"]].capitalize(), prior=PR["text"], c_plan=PR["commit_plan"], c_open=PR["commit_open"], code_line=PR["code_line"],
         h_note=f"There was no detection at the {hf:,} false places. " + (f"Pass 73 was complete ({ST['pass73_used']:,} catalogues used). " if ST["pass73_complete"] else f"Pass 73 was not complete at MAST when this was written ({ST['pass73_used']:,} catalogues used). ") + (f"This is the final run, which the plan made the one that counts; an interim run on part of the data gave {i['seen']} of {i['objects']} for both sets together." if ST["final"] else "These are interim numbers: the final run, which the plan makes the one that counts, is still to come."))
for n, r in enumerate(far, 1): V.update({f"far{n}": r["id"], f"far{n}_lo": f"{F(r['dist_lo_au']):.0f}", f"far{n}_hi": f"{F(r['dist_hi_au']):.0f}", f"far{n}_m": f"{F(r['mag_median']):.1f}"})
for a, x, y in (("F", 1, 0), ("P", 0, 1), ("A", 1, 1)): V.update({f"h{a}_{s}{b}": of(held(z, x, y, i)) for s, z in (("s", s1), ("d", d1)) for i, b in enumerate(("", "b", "f"))})
hn = held(s1, 1, 1, 0, ("accepted",)); f8 = held(s1, 1, 1, 2); half = [(F(r["dist_hi_au"]) - F(r["dist_lo_au"])) / 2 / F(r["dist_best_au"]) for r in S]; rall = lambda a, b: round(100 * sum(acc(p) for p in PL if a <= F(p["mag_F087"]) < b) / sum(a <= F(p["mag_F087"]) < b for p in PL))
NB = {r["name"]: r for r in rd("nearby.csv")}; sn = NB["2017 SN403"]; sep = lambda r: F(r["deg_from_field_centre"]) if not r["ra_deg"] else math.degrees(math.acos(math.sin(math.radians(F(r["dec_deg"]))) * math.sin(math.radians(-4.85)) + math.cos(math.radians(F(r["dec_deg"]))) * math.cos(math.radians(-4.85)) * math.cos(math.radians(F(r["ra_deg"]) - 35.65))))
out = [n for n, r in NB.items() if sep(r) < 3 and r["searched_exposures"] == "0"]; no = [n for n in out if NB[n]["unsearched_exposures"] == "0"]; p73 = [n for n in out if n not in no]; ok({n for n, r in NB.items() if int(r["searched_epochs"]) >= 3} == set(kn), "known objects covered in 3 or more searched epochs are exactly those found")
near = lambda i: min(O, key=lambda r: math.hypot(F(r["ra_deg"]) - i[0], F(r["dec_deg"]) - i[1])); ok(all(math.hypot(F(near(key[n]["id"])["ra_deg"]) - key[n]["id"][0], F(near(key[n]["id"])["dec_deg"]) - key[n]["id"][1]) < 3e-4 for n in real), "reviewed cases are objects of the table")
ok(EX["drawn"] == dict(new=len(S), development=g("development", "accepted"), known=len(kn), halfwidth_per_cent=round(100 * median(half))), "numbers drawn in the figure"); ok(len(kn) == 7, "7 known or possibly known")
V.update(rev_new=sum(near(key[n]["id"]) in S for n in real), k_found=len(kn) - 1, hn_seen=hn[0], hn_n=hn[1], hn_tag="" if ST["final"] else " (interim)", hs_f=f8[1], hs_fseen=f8[0], pa_ok=rall(22.5, 26.5), pa_faint=rall(26.5, 27), o10=sum(x > .1 for x in half), o20=sum(x > .2 for x in half), n_faint=sum(m >= 26 for m in mags), a_n3=f"{sum(int(x) for x in re.findall(r'^with 6[+].*: (\d+)$', ac, re.M)):,}",
         tp_d=K["2015 TP362"]["orbit_distance_au"], rz_d=K["2017 RZ137"]["orbit_distance_au"], vg_d=K["2025 VG39"]["orbit_distance_au"], vg_nobs=K["2025 VG39"]["n_obs"], vg_arc=K["2025 VG39"]["arc_of_observations_days"], near_none=", ".join(no[:-1]) + " and " + no[-1], near_73=" and ".join(p73), sn_nobs=sn["n_obs"], sn_arc=sn["arc_days"], sn_sep=round(sep(sn)), sn_err=round(F(sn["place_3sigma_arcsec"]) / 3600))
tt = [(r["id"], int(r["n_epochs"]), int(r["heldout_F106_exposures"]) + int(r["heldout_pass73_exposures"]), int(r["heldout_F106_seen"]) + int(r["heldout_pass73_seen"])) for r in O if r["set"] == "search" and r["group"] != "provisional"]; tt = [x for x in tt if x[2] >= 2]; miss = [x[0] for x in tt if x[3] == 0]; ok(set(three) <= set(miss), "the objects with only 3 epochs were covered and not found")
ok(not [r["id"] for r in O if r["group"] != "provisional" and F(r["mag_median"]) < 25.5 and int(r["heldout_F106_exposures"]) + int(r["heldout_pass73_exposures"]) >= 2 and int(r["heldout_F106_seen"]) + int(r["heldout_pass73_seen"]) == 0], "no object brighter than AB 25.5 missed in the unused exposures (A3)")
DA = [d for r in O if r["group"] != "provisional" for d in by[r["id"]]]; pix = {}
for d in DA: pix.setdefault(d["exposure"].split("_")[2], []).append((F(d["x_pix"]), F(d["y_pix"])))
ok(all(math.dist(p, q) >= 2.9 for z in pix.values() for i_, p in enumerate(z) for q in z[:i_]), "no detector place used twice"); ok(all(d["warning_flag"] == "0" for d in DA), "no warning flag"); ok(not any(d["source_before_ab"] and F(d["source_before_ab"]) < 18 for d in DA), "no source brighter than AB 18 at the same pixels in the hour before")
col = {f: [] for f in ("f146", "f129", "f106")}
for r in O:
    if r["group"] == "provisional": continue
    m_ = {}
    for d in by[r["id"]]: m_.setdefault(re.search(r"f\d{3}", d["exposure"])[0], []).append((F(d["mag_ab"]), F(d["snr"]) ** 2))
    m_ = {k: (sum(a * b for a, b in z) / sum(b for _, b in z), 1.086 / math.sqrt(sum(b for _, b in z))) for k, z in m_.items()}
    for f in col:
        if f in m_ and "f087" in m_: col[f].append((m_["f087"][0] - m_[f][0], math.hypot(m_["f087"][1], m_[f][1], .15)))
ok(all(abs(c - median(x for x, _ in z)) / s < 4 for z in col.values() for c, s in z), "no colour beyond 4 sigma"); far10 = [n for n, r in NB.items() if "Skydex" in r["source"] and F(r["deg_from_field_centre"]) > 10]; ok(all(abs(sep(r) - F(r["deg_from_field_centre"])) < .02 for r in NB.values() if r["ra_deg"]), "distances from the field centre"); ok(all(3 * F(NB[n]["place_3sigma_arcsec"] or 0) / 3600 < F(NB[n]["deg_from_field_centre"]) - 3 for n in far10), "objects of 2013-2016 far outside for any allowed place")
nr = [p for p in P4 if F(p["mag_F087"]) < 26.5 and F(p["distance_au"]) < 15]; wk = lambda lo, hi: [x for x in tt if lo <= x[1] <= hi]
V.update(hw_seen=sum(x[3] > 0 for x in wk(3, 4)), hw_n=len(wk(3, 4)), hg_seen=sum(x[3] > 0 for x in wk(5, 6)), hg_n=len(wk(5, 6)), h_every=sum(x[2] == x[3] for x in tt), h_hit=sum(x[3] for x in tt), h_cov=sum(x[2] for x in tt), h_missed=", ".join(miss), n_weak=sum(int(r["n_epochs"]) <= 4 for r in S), n_gone=len(far10), gone_min=int(min(F(NB[n]["deg_from_field_centre"]) for n in far10)),
         af_acc=astr("search field, AB 26-27.5"), af_n3=f"{int(re.search(r'Search field, AB 26-27.5: ([0-9]+)', ac)[1]):,}", p_near=round(100 * sum(map(acc, nr)) / len(nr)), nd_acc=f"{len(DA):,}")
MS = rd("missed.csv"); ok({q["id"] for q in MS} == set(miss), "missed.csv holds the objects not found"); nm = [r for r in O if r["id"] in miss and F(r["mag_median"]) < 25.6]; ok(len(nm) == 1, "one near miss of the removal rule"); nq = [q for q in MS if q["id"] == nm[0]["id"]]; ok(all(F(q["nearest_source_arcsec"]) < .1 and F(nm[0]["mag_median"]) - F(q["nearest_source_ab"]) > .75 for q in nq), "near miss: a source too bright to match within 0.1 arcsec of every predicted place")
V.update(nm_id=nm[0]["id"], nm_mag=f"{F(nm[0]['mag_median']):.2f}", nm_n=len(nq), nm_lo=f"{min(F(q['nearest_source_ab']) for q in nq):.1f}", nm_hi=f"{max(F(q['nearest_source_ab']) for q in nq):.1f}")
# 2b. forced photometry: signal-to-noise and verdicts from the exposures' own values and the rule of amendment A4
FC = rd("forced.csv"); tested = [q for q in FC if q["group"] != "found"]; ctrl = [q for q in FC if q["group"] == "found"]; idx = {r["id"]: r for r in O}


def verdict(q):
    if int(q["exposures_used"]) < 2: return "undecided"
    s, t, x = F(q["snr"]), F(q["threshold_snr"]), F(q["flux_f087_njy"]) / F(q["fitted_flux_f087_njy"]); return ("present" if .4 <= x <= 2.5 else "undecided") if s > t else "absent" if F(q["recovered_at_lowest_flux"]) >= .95 else "undecided"


ok(all(verdict(q) == q["verdict"] for q in FC), "image test: verdicts follow from the rule"); ok(all(idx[q["id"]]["image_test"] == q["verdict"] for q in FC) and sum(r["image_test"] != "" for r in O) == len(FC), "image test: marked in objects.csv"); ok(sum(q["verdict"] == "present" for q in ctrl) >= 4, "image test: valid (4 or more of the control objects present)")
ok(all(len(q["exposure_names"].split("; ")) == int(q["exposures_used"]) and abs(F(q["snr"]) - math.sqrt(sum(F(v) ** 2 for v in q["snr_per_exposure"].split("; ")))) < .12 * F(q["snr"]) for q in FC if q["snr"]), "image test: combined signal agrees with the single exposures"); used = {d["exposure"] for d in D}; ok(not used & {n for q in FC for n in q["exposure_names"].split("; ") if n}, "image test: no exposure with a linked detection")
ok({q["id"] for q in tested} <= set(miss) and not {q["id"] for q in ctrl} & set(miss) and all(q["in_catalogue"].count("1") == 0 for q in tested), "image test: tested objects are missed ones, control objects are not"); ok(set(three) <= {q["id"] for q in tested if q["verdict"] == "present"}, "both objects with 3 epochs present in the images"); ok(all(q["verdict"] == "present" for q in tested if int(q["n_epochs"]) <= 4), "all tested objects with 3 or 4 epochs present")
ids = lambda v: [q["id"] for q in tested if q["verdict"] == v]; rest = [m for m in miss if m not in {q["id"] for q in tested}]; onfix = [m for m in rest if all(q["nearest_source_is_fixed"] == "1" and F(q["nearest_source_arcsec"]) < .1 for q in MS if q["id"] == m)]; single = [q["id"] for q in tested if int(q["exposures_used"]) == 1]; npc = sum(q["verdict"] == "present" for q in ctrl); num = lambda q: [f"{F(q['snr']):.1f}", f"{F(q['threshold_snr']):.1f}", f"{F(q['flux_f087_njy']) / F(q['fitted_flux_f087_njy']):.1f}"] if q["snr"] else ["-"] * 3
V.update(fp=len(ids("present")), fn=len(tested), fa=len(ids("absent")) or "none", fu=len(ids("undecided")), f5=sum(int(q["n_epochs"]) <= 4 for q in tested), f_un=len(rest), fx_id=" and ".join(onfix), fc_n=len(ctrl), fc_p=f"all {npc}" if npc == len(ctrl) else npc, f_und=" and ".join(ids("undecided")), fu1=" and ".join(single), fu2=" and ".join(m for m in ids("undecided") if m not in single), f_not=", ".join(rest[:-1]) + " and " + rest[-1],
         f_rows="\n".join("| " + " | ".join([q["id"], idx[q["id"]]["n_epochs"], f"{F(idx[q['id']]['mag_median']):.1f}", q["exposures_used"], *num(q), verdict(q)]) + " |" for q in tested))
# 3. the page, line by line, front matter and body apart
want = re.sub(r"\{(\w+)\}", lambda m: str(V[m[1]]), (A / "template.md").read_text("utf8")); code = re.compile(r"^Code and history: https://github\.com/lbillings-pixel/skydex/tree/[0-9a-f]{40}/analysis/roman-1400-xmm-lss-tnos$", re.M); hx = re.compile(r"\b[0-9a-f]{40}\b"); clean = lambda s: hx.sub("<commit>", code.sub("<code link>", s))
for part, p, q in zip(("start", "front matter", "body"), clean(page).split("---\n", 2), clean(want).split("---\n", 2)):
    a, b = p.split("\n"), q.split("\n"); diff = [(x, y) for x, y in zip(a, b) if x != y]; ok(not diff and len(a) == len(b), f"{part}: {len(b)} lines agree with the recomputed page")
    for x, y in diff[:4]: print("   page:      ", x[:300]); print("   recomputed:", y[:300])
print("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bool(bad))
