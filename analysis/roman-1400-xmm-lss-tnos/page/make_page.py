"""Fill template.md from the run's result files. usage: make_page.py <export dir> <page dir> <entry.md>
Export dir: numbers.json, objects.csv, area.txt, example.json, status.json, interim.json, review_round2.txt, review_key2.json; page dir: template.md, prior.json."""
import csv
import json
import re
import sys
from pathlib import Path

E, P = Path(sys.argv[1]), Path(sys.argv[2]); J = lambda p: json.loads(p.read_text("utf8")); N, ST, IN, EX, PR = J(E / "numbers.json"), J(E / "status.json"), J(E / "interim.json"), J(E / "example.json"), J(P / "prior.json")
O = list(csv.DictReader(open(E / "objects.csv", encoding="utf8"))); S, C, H = N["search_new"], N["counts"], N["heldout"]; get = lambda s, k: C[s].get(k, 0); new = [r for r in O if r["group"] == "accepted" and r["set"] == "search"]
word = {2: "two", 3: "three", 1: "one"}; area = re.search(r"any epochs >= 3 epochs: development ([\d.]+), search ([\d.]+)", (E / "area.txt").read_text()); pct = lambda a: round(100 * a[0] / a[1])
kn = {r["known"].split(" = ")[0].split(" (")[0]: r for r in O if r["known"]}; rng = lambda k: f"{float(kn[k]['dist_lo_au']):.1f}-{float(kn[k]['dist_hi_au']):.1f}"; K = N["known"]
key = J(E / "review_key2.json"); ver = {n: l.split()[0] for l in open(E / "review_round2.txt") if l.strip() for n in l.split()[1:]}; real = [n for n in key if key[n]["kind"] == "real"]; assert all(ver[n] == "MOVING" for n in real) and not any(ver[n] == "MOVING" for n in key if n not in real)
br = {f: [sum(N["planted"][k][0] for k in f), sum(N["planted"][k][1] for k in f)] for f in (("22.5-24", "24-25", "25-26", "26-26.5"),)}[("22.5-24", "24-25", "25-26", "26-26.5")]
h = lambda p, s, b="": "{} of {}".format(H[f"{p}, {s}"]["bright_seen" if b else "seen"], H[f"{p}, {s}"]["bright" if b else "objects"]); dist = [float(r["dist_best_au"]) for r in new]
V = dict(n_new=S["n"], n_dev=get("development", "accepted"), dmin=round(min(dist)), dmax=round(max(dist)), arc0=f"{S['arc'][0]:.1f}", arc1=f"{S['arc'][2]:.1f}", three_word=word[len(S["three_epochs"])], hw=round(100 * S["halfwidth"]), mmed=f"{S['mag'][1]:.1f}",
         hs_seen=H["all, search"]["seen"], hs_n=H["all, search"]["objects"], hs_bseen=H["all, search"]["bright_seen"], hs_b=H["all, search"]["bright"], rev_real=len(real), rev_dec=len(key) - len(real) - 1, today=PR["date"], ex_id=EX["id"], area_s=area[2], area_d=area[1],
         k_n=len(kn), vg=round(K["2025 VG39"]["offset"]), c_acc=N["controls"]["accepted"], c_n=N["controls"]["runs"], p_ok=pct(br), p_faint=pct(N["planted"]["26.5-27"]), hf_seen=N["heldout_false"]["seen"], hf_n=f"{N['heldout_false']['places']:,}", rule_s=N["accepted_by_rule"]["search"], rule_d=N["accepted_by_rule"]["development"],
         kc_sources=PR["sources"], kc_result=PR["result"], kn_s=get("search", "known"), kn_d=get("development", "known"), fail_s=get("search", "failed"), fail_d=get("development", "failed"), prov_s=get("search", "provisional"), prov_d=get("development", "provisional"), ndet_med=S["ndet"][1], id3=" and ".join(S["three_epochs"]), b50=S["beyond_50"],
         xb_o=K["XMM35B"]["offset"], xb_d=K["XMM35B"]["dist"], xb_r=rng("XMM35B"), xa_o=K["XMM38A"]["offset"], xa_d=K["XMM38A"]["dist"], xa_r=rng("XMM38A"), xd_o=K["XMM40D"]["offset"], xd_d=K["XMM40D"]["dist"], xd_r=rng("XMM40D"), tp_o=K["2015 TP362"]["offset"], tp_r=rng("2015 TP362"), rz_o=K["2017 RZ137"]["offset"], rz_r=rng("2017 RZ137"), jo_r=rng("J022540.9-044643"), vg_r=rng("2025 VG39"),
         a_n=f"{N['asteroids_search']['planted']:,}", a_acc=word.get(N["asteroids_search"]["accepted"], N["asteroids_search"]["accepted"]), ad_acc=N["asteroids_development"].get("accepted", 0), ad_n=f"{N['asteroids_development']['planted_with_3_epochs']:,}", rev_rest=N["accepted_by_rule"]["search"] - len(real), n24=sum(float(r["mag_median"]) < 24.5 for r in new),
         f_link=f"{ST['f106_linked']:,}", f_list=f"{ST['f106_listed']:,}", f_miss=word[ST["others_missing"]].capitalize(), prior=PR["text"], c_plan=PR["commit_plan"], c_open=PR["commit_open"], code_line=PR["code_line"])
for i, (n, lo, hi) in enumerate([(a, b, c) for a, b, c, _ in S["farthest"]], 1): V.update({f"far{i}": n, f"far{i}_lo": f"{lo:.0f}", f"far{i}_hi": f"{hi:.0f}", f"far{i}_m": f"{S['farthest'][i - 1][3]:.1f}"})
for a, p in (("F", "F106 of pass 72"), ("P", "pass 73"), ("A", "all")): V.update({f"h{a}_s": h(p, "search"), f"h{a}_sb": h(p, "search", 1), f"h{a}_d": h(p, "development"), f"h{a}_db": h(p, "development", 1)})
i = IN["all, both sets"]; V["h_note"] = f"There was no detection at the {V['hf_n']} false places. " + (f"Pass 73 was complete ({ST['pass73_used']:,} catalogues used). " if ST["final"] else f"Pass 73 was not complete at MAST when this was written ({ST['pass73_used']:,} catalogues used). ") + f"This is the final run, which the plan made the one that counts; an interim run on part of the data gave {i['seen']} of {i['objects']} for both sets together."
assert N["heldout_false"]["seen"] == 0
t = (P / "template.md").read_text("utf8"); out = re.sub(r"\{(\w+)\}", lambda m: str(V[m[1]]), t); Path(sys.argv[3]).write_text(out, "utf8", newline="\n"); print(len(out.split("---\n", 2)[2].split()), "words in the body")
