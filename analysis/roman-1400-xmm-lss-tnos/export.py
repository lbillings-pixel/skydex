"""Tables and numbers for the entry; everything on the page is read from here.
usage: export.py <table.npz> <checks.json> <skydex in_field.json> <known dir> <heldout.json> <run data dir> <out dir>"""
import csv
import glob
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from accept import tier  # noqa: E402
from link import ARC, DE0, RA0  # noqa: E402

tab, chk, sky, kdir, held, data, out = sys.argv[1:8]; data, out = Path(data), Path(out); out.mkdir(parents=True, exist_ok=True)
Z = np.load(tab); T = {k: Z[k] for k in ("x", "y", "t", "ep", "img", "psf_flux", "psf_flux_err", "ra_psf_err", "dec_psf_err", "x_psf", "y_psf", "warning_flags")}; X = json.load(open(tab.replace(".npz", "_exp.json"))); C = json.load(open(chk))
EP = ["61 F087", "61 F146", "62 F087", "62 F146", "72 F129", "72 F106"]
GCT = {"XMM35B": "GCT0191", "XMM38A": "GCT0209", "XMM40D": "GCT0427"}
# published movers: same rule as for catalogued bodies (30 arcsec, 0.1 arcsec/h per axis)
offs = {}
for q in json.load(open(sky)):
    n = q["nearest"]; r = min(C, key=lambda r: abs(r["ra"] - n["cand_ra"]) + abs(r["dec"] - n["cand_dec"])) if n else None
    if r and n["offset_arcsec"] < 30 and max(abs(n["dvx"]), abs(n["dvy"])) < 0.1 and q["name"] in GCT:
        r["known"] = f"{q['name']} = {GCT[q['name']]}"; offs[q["name"]] = dict(offset=round(n["offset_arcsec"], 2), dist=round(q["dist"], 1), ours=[r["free"]["lo"], r["free"]["hi"]])
for r in C:
    if not r["known"] and r["sep"][0] < 60 and "VG39" in r["sep"][1]: r["known"] = "2025 VG39 (possible)"; offs["2025 VG39"] = dict(offset=round(r["sep"][0], 1))
    if r["known"] in ("(2015 TP362)", "(2017 RZ137)"): offs[r["known"].strip("()")] = dict(offset=round(r["sep"][0], 2)); r["known"] = r["known"].strip("()")


def sky_of(x, y):
    a, d = np.radians(RA0), np.radians(DE0); X_, Y_ = x / ARC, y / ARC; q = np.cos(d) - Y_ * np.sin(d)
    return np.degrees(a + np.arctan2(X_, q)), np.degrees(np.arctan2(np.sin(d) + Y_ * np.cos(d), np.hypot(X_, q)))


def group(r):
    if r["known"]: return "known"
    if any(v and v > 3 for v in r["loo"].values()): return "failed"
    return r["tier"]


H = {(round(h["ra"], 5), round(h["dec"], 5)): h for h in json.load(open(held))}; C.sort(key=lambda r: r["ra"]); num = Counter(); rows, det = [], []; FT = {q["id"]: q["verdict"] for q in json.load(open(data / "forced" / "final.json"))}; BEF = json.load(open(data / "all" / "persist.json"))["before"]
for r in C:
    g = group(r); p = {"known": "K", "failed": "F", "accepted": "S" if r["set"] == "search" else "D", "provisional": "P"}[g]; num[p] += 1; r["id"] = f"R1400-{p}{num[p]:03d}"; i = np.array(r["rows"]); i = i[np.argsort(T["t"][i])]
    mag = {}
    for n, E in (("F087", (0, 2)), ("F146", (1, 3)), ("F129", (4,)), ("F106", (5,))):
        q = i[np.isin(T["ep"][i], E)]; mag[n] = round(float(31.4 - 2.5 * np.log10(np.average(T["psf_flux"][q], weights=T["psf_flux_err"][q] ** -2.0))), 2) if len(q) else ""
    h = H.get((round(r["ra"], 5), round(r["dec"], 5)), dict(exposures=[])); hx = h["exposures"]
    v = [[z for z in hx if ("0140001073" in z["file"]) == b] for b in (False, True)]
    rows.append(dict(id=r["id"], group=g, set=r["set"], ra_deg=round(r["ra"], 6), dec_deg=round(r["dec"], 6), mjd_utc=round(61397 + r["tm"], 5), rate_ra_arcsec_h=round(r["vx"], 4), rate_dec_arcsec_h=round(r["vy"], 4), n_det=r["n"], n_epochs=len(r["epochs"]),
                     epochs="; ".join(EP[e] for e in r["epochs"]), arc_days=round(float(np.ptp(T["t"][i])), 3), dist_lo_au=r["free"]["lo"], dist_best_au=r["free"]["best"], dist_hi_au=r["free"]["hi"], chi2=r["chi2"], dof=r["dof"], chi2_per_dof=round(r["chi2"] / r["dof"], 2), worst_leave_one_out_sigma=max([a for a in r["loo"].values() if a is not None], default=""),
                     mag_F087=mag["F087"], mag_F146=mag["F146"], mag_F129=mag["F129"], mag_F106=mag["F106"], mag_median=round(float(np.median([round(float(31.4 - 2.5 * np.log10(v)), 3) for v in T["psf_flux"][i]])), 4), known=r["known"] or "", heldout_F106_exposures=len(v[0]), heldout_F106_seen=sum(z["hit"] for z in v[0]), heldout_pass73_exposures=len(v[1]), heldout_pass73_seen=sum(z["hit"] for z in v[1]), heldout_false_places=len(h.get("false", [])), heldout_false_seen=sum(h.get("false", [])), image_test=FT.get(r["id"], "")))
    a, d = sky_of(T["x"][i], T["y"][i])
    for k, q in enumerate(i):
        det.append(dict(id=r["id"], mjd_utc_mid=round(61397 + float(T["t"][q]), 6), ra_deg=round(float(a[k]), 7), dec_deg=round(float(d[k]), 7), err_mas=round(1000 * float(np.hypot(T["ra_psf_err"][q], T["dec_psf_err"][q]) / np.sqrt(2)), 1), mag_ab=round(float(31.4 - 2.5 * np.log10(T["psf_flux"][q])), 3), snr=round(float(T["psf_flux"][q] / T["psf_flux_err"][q]), 1), exposure=X[T["img"][q]]["file"], x_pix=round(float(T["x_psf"][q]), 1), y_pix=round(float(T["y_psf"][q]), 1), warning_flag=int(T["warning_flags"][q]), source_before_ab=BEF[str(int(q))] if BEF[str(int(q))] is not None else ""))
for name, z in (("objects.csv", rows), ("detections.csv", det)):
    with open(out / name, "w", newline="\n") as f:
        w = csv.DictWriter(f, z[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(z)
N = {}
N["counts"] = {s: dict(Counter(r["group"] for r in rows if r["set"] == s)) for s in ("search", "development")}; N["known"] = offs
N["accepted_by_rule"] = {s: sum(r["tier"] == "accepted" and r["set"] == s for r in C) for s in ("search", "development")}


def held_count(sel, F, P, groups=("accepted", "known", "failed")):
    a = [(r["mag_median"], F * r["heldout_F106_exposures"] + P * r["heldout_pass73_exposures"], F * r["heldout_F106_seen"] + P * r["heldout_pass73_seen"]) for r in rows if r["group"] in groups and (sel is None or r["set"] == sel)]
    a = [q for q in a if q[1] >= 2]; b = [q for q in a if q[0] < 26]; return dict(objects=len(a), seen=sum(q[2] > 0 for q in a), bright=len(b), bright_seen=sum(q[2] > 0 for q in b), faint=len(a) - len(b), faint_seen=sum(q[2] > 0 for q in a) - sum(q[2] > 0 for q in b))


N["heldout"] = {f"{p}, {s or 'both sets'}": held_count(s, F, P) for p, F, P in (("F106 of pass 72", 1, 0), ("pass 73", 0, 1), ("all", 1, 1)) for s in ("search", "development", None)}
for h in H.values():
    if len(h["exposures"]) >= 2 and h["mag"] < 25.5 and not any(e["hit"] for e in h["exposures"]): raise SystemExit(f"A3: not confirmed, must leave the headline: {h['ra']} {h['dec']}")
q = [h for h in json.load(open(held)) if len(h["exposures"]) >= 2]; N["heldout_new"] = held_count("search", 1, 1, ("accepted",)); N["heldout_false"] = dict(places=sum(len(h["false"]) for h in q), seen=sum(sum(h["false"]) for h in q))
pl = [json.load(open(f)) for f in sorted(glob.glob(str(data / "ps" / "plant*.json")))]; N["planted"] = {}
for lo, hi in ((22.5, 24), (24, 25), (25, 26), (26, 26.5), (26.5, 27), (27, 28)):
    z = [(r >= 6 and (r >= 8 or k >= 4) and c < 4.5) for p in pl for m, e, r, k, c in zip(p["mag"], p["cover"], p["rec"], p["nep"], p["chi2dof"]) if lo <= m < hi and sum(v >= 2 for v in e) >= 4]; N["planted"][f"{lo}-{hi}"] = [sum(z), len(z)]
    z = [(r >= 6 and (r >= 8 or k >= 4) and c < 4.5) for p in pl for m, r, k, c in zip(p["mag"], p["rec"], p["nep"], p["chi2dof"]) if lo <= m < hi]; N.setdefault("planted_all", {})[f"{lo}-{hi}"] = [sum(z), len(z)]
ta = lambda fs: Counter(tier(a["n"], a["nep"], a["chi2dof"], a["free"]["lo"]) for f in fs for a in json.load(open(f)) if a["n"] >= 6 and a["nep"] >= 3)
N["asteroids_search"] = dict(planted=1500 * len(pl), planted_with_3_epochs=sum(int(l.rsplit(":", 1)[1]) for l in open(out / "asteroid_counts.txt") if l.startswith("with 6+")), **ta(glob.glob(str(data / "ps" / "ast*.json")))); N["asteroids_development"] = dict(planted_with_3_epochs=5469, **ta(glob.glob(str(data / "dev" / "ast_*.json")) + [str(data / "dev" / "plant_ast.json")]))
S = [json.load(open(f)) for f in glob.glob(str(data / "all" / "scr*.json"))]; N["controls"] = dict(runs=len(S), accepted=sum(q["n"] >= 6 and len(q["epochs"]) >= 3 and q["chi2"] / q["dof"] < 4.5 for s in S for q in s))
s = [r for r in rows if r["group"] == "accepted" and r["set"] == "search"]; d = np.array([r["dist_best_au"] for r in s]); m = np.array([r["mag_median"] for r in s])
N["search_new"] = dict(n=len(s), three_epochs=[r["id"] for r in s if r["n_epochs"] == 3], beyond_50=sum(r["dist_lo_au"] > 50 for r in s), d30_50=int(((d >= 30) & (d < 50)).sum()), below_30=int((d < 30).sum()), mag=[round(float(v), 2) for v in (m.min(), np.median(m), m.max())], arc=[float(min(r["arc_days"] for r in s)), round(float(np.median([r["arc_days"] for r in s])), 2), float(max(r["arc_days"] for r in s))],
                       farthest=[(r["id"], r["dist_lo_au"], r["dist_hi_au"], r["mag_median"]) for r in sorted(s, key=lambda r: -r["dist_lo_au"])[:2]], ndet=[int(min(r["n_det"] for r in s)), int(np.median([r["n_det"] for r in s])), int(max(r["n_det"] for r in s))], faint26=int((m >= 26).sum()), over10=sum((r["dist_hi_au"] - r["dist_lo_au"]) / 2 / r["dist_best_au"] > .1 for r in s), over20=sum((r["dist_hi_au"] - r["dist_lo_au"]) / 2 / r["dist_best_au"] > .2 for r in s), halfwidth=round(float(np.median([(r["dist_hi_au"] - r["dist_lo_au"]) / 2 / r["dist_best_au"] for r in s])), 3))
def table(name, cols, z):
    with open(out / name, "w", newline="\n") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(cols); w.writerows(z)


table("planted.csv", ["mag_F087", "epochs_covered_twice", "n_det", "n_epochs", "chi2_per_dof", "distance_au"], [[round(m, 3), sum(v >= 2 for v in e), r, k, "" if c != c else round(c, 3), round(d, 1)] for p in pl for m, e, r, k, c, d in zip(p["mag"], p["cover"], p["rec"], p["nep"], p["chi2dof"], p["d"])])
fa = [("search", f) for f in sorted(glob.glob(str(data / "ps" / "ast*.json")))] + [("search field, AB 26-27.5", str(data / "ps" / "faint_ast.json"))] + [("development", f) for f in sorted(glob.glob(str(data / "dev" / "ast_*.json"))) + [str(data / "dev" / "plant_ast.json")]]
table("asteroids.csv", ["set", "n_det", "n_epochs", "chi2_per_dof", "true_distance_au", "dist_lo_au", "dist_hi_au"], [[s_, a["n"], a["nep"], round(a["chi2dof"], 3), round(a["true_d"], 2), a["free"]["lo"], a["free"]["hi"]] for s_, f in fa for a in json.load(open(f)) if a["n"] >= 6 and a["nep"] >= 3])
from scipy.interpolate import CubicSpline  # noqa: E402

from load import tan  # noqa: E402

hms = lambda h: (lambda v: v[0] + v[1] / 60 + v[2] / 3600)([float(q) for q in h.replace("-", "").replace("'", " ").replace('"', "").replace(":", " ").split()]) * (-1 if "-" in h else 1)
J = {}
for f in sorted(Path(kdir).glob("known_distant_*.json")):
    for z in json.load(open(f))["data_second_pass"]: J.setdefault(z[0].strip("()"), []).append((float(f.stem.split("_")[2]) - 61397, 15 * hms(z[1]), hms(z[2])))
kt = []; HZ = json.load(open(data / "ref" / "horizons.json"))  # horizons.py: seen from Roman, every 12 h from MJD 61397.0 UTC
for r in C:
    n = (r["known"] or "").split(" = ")[0].split(" (")[0]; a = None
    if n in J: a = CubicSpline([v[0] for v in J[n]], [v[1:] for v in J[n]])(r["tm"]); src, od = "JPL small-body identification; distance from JPL Horizons, observer Roman", round(float(np.interp(r["tm"], np.arange(len(HZ[n]["rows"])) * .5, [float(v["delta"]) for v in HZ[n]["rows"]])), 1); offs[n]["dist"] = od
    for q in json.load(open(sky)):
        if q["name"] == n and n in GCT: k = q["nearest"]; a = (r["ra"] - k["dE"] / 3600 / np.cos(np.radians(r["dec"])), r["dec"] - k["dN"] / 3600); src, od = "published orbit on Skydex, own propagation", round(q["dist"], 1)
    if a is not None:
        o_ = float(np.hypot((r["ra"] - a[0]) * np.cos(np.radians(r["dec"])), r["dec"] - a[1]) * 3600); kt.append([n, r["id"], round(61397 + r["tm"], 5), round(float(a[0]), 6), round(float(a[1]), 6), round(r["ra"], 6), round(r["dec"], 6), round(o_, 1), od, HZ[n]["n_obs"] if n in HZ else "", HZ[n]["arc_days"] if n in HZ else "", src]); offs[n]["offset"] = round(o_, 1)
table("known.csv", ["name", "id", "mjd_utc", "predicted_ra_deg", "predicted_dec_deg", "our_ra_deg", "our_dec_deg", "offset_arcsec", "orbit_distance_au", "n_obs", "arc_of_observations_days", "source"], kt); N["known_orbits"] = {k[0]: k[9:11] for k in kt}
table("controls.csv", ["run", "chains", "longest_in_3_or_more_epochs", "accepted"], [[int(Path(f).stem[3:]), len(z), max([q["n"] for q in z if len(q["epochs"]) >= 3], default=0), sum(q["n"] >= 6 and len(q["epochs"]) >= 3 and q["chi2"] / q["dof"] < 4.5 for q in z)] for f, z in sorted(((f, json.load(open(f))) for f in glob.glob(str(data / "all" / "scr*.json"))), key=lambda v: int(Path(v[0]).stem[3:]))])
json.dump(N, open(out / "numbers.json", "w"), indent=1); print(len(rows), "objects", len(det), "detections", sum(f.stat().st_size for f in out.iterdir()) / 1e6, "MB")
