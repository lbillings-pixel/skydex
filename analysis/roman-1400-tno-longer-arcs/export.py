"""Tables that go with the page. usage: export.py <ref dir> <objects.csv of the first page> <first page's detections.csv> <results dir> <98au astrometry.csv> <out dir>"""
import csv, json, shutil, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
ref, objf, detf, res, p59, out = sys.argv[1:]; res, out = Path(res), Path(out); out.mkdir(parents=True, exist_ok=True); R = o.Ref(ref); J = lambda n: json.load(open(res / n)); Z = J("arcs_178.json"); AF = J("after.json"); O = {r["id"]: r for r in csv.DictReader(open(objf))}; S = {r["id"]: r for r in csv.DictReader(open(res / "summary_178.csv"))}
early = set(AF["of_the_unpublished_first_step"]); NEW = ("63", "75", "76"); D = {}
for r in csv.DictReader(open(detf)): D.setdefault(r["id"], []).append(r)
def write(name, rows):
    with open(out / name, "w", newline="\n") as h: w = csv.DictWriter(h, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)
ob, po, ex = [], [], []
for r in Z["objects"]:
    i = r["id"]; q, s = O[i], S[i]; det = sorted(D[i], key=lambda d: float(d["mjd_utc_mid"]))
    ob.append(dict(id=i, group=s["group"], mag_ab=q["mag_median"], verdict=r["verdict"], later_exposures=r["covering"], later_matches=r["matched"], match_groups=r["groups"], matches_expected=round(r["expected"], 2), p_all_false="%.1e" % r["p_false"], p_so_few=round(r["p_few"], 5), arc_first_days=round(r["arc_first"], 3), arc_days=round(r["arc"], 3), page_dist_lo_au=q["dist_lo_au"], page_dist_best_au=q["dist_best_au"], page_dist_hi_au=q["dist_hi_au"],
                   refit_first_dist_au=round(r["dist_first"], 2), refit_first_sigma_au=round(r["sig_first"], 2), dist_au=round(r["dist"], 3), dist_from_roman_au=J("after5.json")[i], sigma_au=round(r["sig"], 3), dist95_lo_au=round(min(r["dist95"]), 2), dist95_hi_au=round(max(r["dist95"]), 2), dist_lo_without_a_pass=s["lo_pass_out"], dist_hi_without_a_pass=s["hi_pass_out"], chi2=round(r["chi2"], 1), dof=2 * len(r["t"]) - 6, looked_at_before_in_63_75_76=int(i in early)))
    for d in det: po.append(dict(id=i, part="first", mjd_utc_mid=d["mjd_utc_mid"], ra_deg=d["ra_deg"], dec_deg=d["dec_deg"], err_mas=round(float(np.hypot(float(d["err_mas"]), 9.0)), 1), mag_ab=round(float(d["mag_ab"]), 2), snr=d["snr"], near_fixed_source="", exposure=d["exposure"]))
    for h in sorted(r["hits"], key=lambda h: h["utc"]): po.append(dict(id=i, part="later", mjd_utc_mid=round(h["utc"], 7), ra_deg=round(h["ra"], 8), dec_deg=round(h["dec"], 8), err_mas=round(1000 * h["err"], 1), mag_ab=round(h["mag"], 2), snr=round(h["snr"], 1), near_fixed_source=int(h["fixed_there"]), exposure=h["file"]))
    m = {h["file"] for h in r["hits"]}
    for h in sorted(r["hits"] + r["miss"], key=lambda h: h["utc"]): ex.append(dict(id=i, exposure=h["file"], mjd_utc_mid=round(h["utc"], 5), group=h["group"], search_radius_arcsec=round(h["rad"], 3), chance_to_detect=round(h["chance"], 4), match=int(h["file"] in m), counts=int(not h["fixed_there"])))
write("objects.csv", ob); write("positions.csv", po); write("exposures.csv", ex); write("shifted.csv", [dict(id=r["id"], direction=r["shift"], covering=r["covering"], matched=r["matched"], groups=r["groups"]) for r in Z["shifted"]])
t = np.arange(61397.0, 61402.5001, 0.125); k = o.UTC2TDB; x, v = R.f["roman"](t), R.f["roman"].derivative()(t); write("roman.csv", [dict(mjd_tdb=f"{a:.3f}", **{n: "%.10f" % b for n, b in zip(("x_au", "y_au", "z_au", "vx", "vy", "vz"), np.r_[p, q])}) for a, p, q in zip(t, x, v)])
hit = [h for h in next(r for r in Z["objects"] if r["id"] == "R1400-S059")["hits"]]; pub = list(csv.DictReader(open(p59))); rows = []
for h in hit: p = next(p for p in pub if abs(float(p["mjd_utc"]) - h["utc"]) < 2e-4); rows.append(dict(exposure=h["file"], mjd_utc_mid=round(h["utc"], 7), ra_ours=round(h["ra"], 9), dec_ours=round(h["dec"], 9), ra_98au_object=p["ra_deg"], dec_98au_object=p["dec_deg"]))
write("s059.csv", rows); shutil.copyfile(res / "s049.csv", out / "s049.csv"); sun = R.f["sun"](o.T0)
KN = J("arcs_known.json"); C = J("controls.json"); B2 = J("after2.json"); BD = J("bodies.json")
json.dump(dict(false_places={b: [v["false"], v["places"]] for b, v in Z["bins"].items()}, sun_bary_au_mjd61400=[round(float(c), 9) for c in sun], known_controls=dict(known=C["known"]), next_to={i: {k: v for k, v in q.items() if k != "list"} for i, q in B2["next_to"].items()}, motion=B2["motion"], others=B2["others"], neighbours_of_poor={i: [w["nearest_other_sources"] for w in q["removed"]] for i, q in AF["poor"].items()}, bodies={k: BD[k] for k in ("replies", "candidates", "candidate_matches", "known_matches")}, far=J("summary_178.json")["far"], review={k: ({a: v[a] for a in v if a not in ("list", "exposures")} if isinstance(v, dict) else v) for k, v in J("after3.json").items()}, image_test_s104=[w["file"] for w in J("after3.json")["R1400-S104"]["exposures"] if w["main_page_image_test"]], neighbours={i: {k: v for k, v in q.items() if k != "list"} for i, q in J("after4.json").items()}, catalogues=dict(refused=len(J("refused.json")), planned=len(J("plan.json")["want"]), s049=B2["s049"])), open(out / "other_numbers.json", "w", newline="\n"), indent=1)
print({f.name: f.stat().st_size for f in out.iterdir()})
