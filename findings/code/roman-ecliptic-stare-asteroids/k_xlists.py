"""Added 2026-12-14: compare the unmatched tracks with every other public list of moving objects in this stare.

Usage: python -I k_xlists.py <entry code dir> <zenodo dir> <skydex findings/code dir> <out dir>

<entry code dir> holds catalog.csv, detections_unmatched.csv and crossmatch_hf.csv (this entry's attachments).
<zenodo dir> holds the unpacked files of Zenodo records 25075226 (Pinho), 25105944 (Mathur), 25090987 (Prakash); the two
positions of record 25047554 (Meneguzzo, a PDF) are typed in below from its text. <skydex findings/code dir> holds the
attachment folders of the other Skydex entries on this field. None of these inputs is redistributed here.

Each track's detections are fitted with a straight line in RA and Dec against time. Every external position inside the
track's time span, padded by 1.2 h (14.4 h for lists that give one position per object), is compared with the line. Writes
  xlists_match.csv : per list, the number of objects and positions, its rate range, and the nearest track among the
                     tracks that are not in Pinho's release ("only here") with the separation in arcsec
                     Second test, over the whole stare (a short track and a list object measured in different filter
                     blocks never share a time window): for every list object with three or more positions, its own
                     motion is fitted; an only-here track with the same motion (velocity difference below 1.5 arcsec/h)
                     is extrapolated to each of the object's positions. A pair counts as the same object if the
                     separation is below 5 arcsec + 1 arcsec per hour of extrapolation at any position.
  only_here.csv    : the tracks not in Pinho's release, with blocks, detections, arc, rate and pixel statistic
"""
import glob
import math
import sys

import numpy as np
import pandas as pd

A, Z, U, OUT = sys.argv[1:5]
MJD = lambda s: pd.Timestamp(str(s).replace("Z", "")).to_julian_date() - 2400000.5
cat = pd.read_csv(A + "/catalog.csv")
det = pd.read_csv(A + "/detections_unmatched.csv")
hf = pd.read_csv(A + "/crossmatch_hf.csv")
un = cat[(cat.status == "unmatched") & (cat.tier == "pixel-confirmed")]
inhf = set(hf[hf.hf_id.notna()].oid)
only = un[~un.oid.isin(inhf)].copy()
only["arc_h"] = [(pd.Timestamp(b) - pd.Timestamp(a)).total_seconds() / 3600 for a, b in zip(only.utc_first, only.utc_last)]
only[["oid", "n_blocks", "n_det", "arc_h", "rate_arcsec_h", "pa_deg", "pix_Z", "pix_epochs", "mag_mean", "V_est"]].to_csv(
    OUT + "/only_here.csv", index=False, float_format="%.4g", lineterminator="\n")
fits = {}
for o, g in det.groupby("oid"):
    t = g.mjd_utc_mid.to_numpy()
    t0 = t.mean()
    fits[o] = (t0, np.polyfit(t - t0, g.ra_deg.to_numpy(), 1), np.polyfit(t - t0, g.dec_deg.to_numpy(), 1),
               math.cos(math.radians(g.dec_deg.mean())), t.min(), t.max())

L = []   # list name, source, object id, mjd, ra, dec, rate (arcsec/h) or nan


def add(name, src, rows):
    L.extend((name, src, *r) for r in rows)


p = glob.glob(Z + "/25075226/*/*/epoch_detections.parquet")[0]
d = pd.read_parquet(p)
pc = pd.read_parquet(p.replace("epoch_detections", "data")).set_index("roman_obj_id")
add("Pinho", "Zenodo 10.5281/zenodo.25075226 (v1.0.0; Hugging Face rpinho1/roman-1083-ecl-moving-objects)",
    [(r.roman_obj_id, r.mjd_mid, r.ra_cal, r.dec_cal, pc.speed_ashr[r.roman_obj_id]) for r in d.itertuples()])
d = pd.read_csv(Z + "/25105944/Roman1083_KBO_substack_astrometry_all.csv")
c = pd.read_csv(Z + "/25105944/Roman1083_KBO_candidates_table.csv").set_index("name")
add("Mathur", "Zenodo 10.5281/zenodo.25105944", [(r.name, r.mjd_utc, r.ra_deg, r.dec_deg, math.hypot(c.v_lambda[r.name], c.v_beta[r.name])) for r in d.itertuples()])
rows = []
for ln in open(glob.glob(Z + "/25090987/*/*/mpc_submission/RKBO01_stn289.psv")[0]):
    q = [x.strip() for x in ln.split("|")]
    if len(q) > 14 and q[0] == "RKBO01":
        rows.append((q[0], MJD(q[11]), float(q[12]), float(q[13]), np.nan))
add("Prakash", "Zenodo 10.5281/zenodo.25090987", rows)
# Meneguzzo (PDF text): fast find 303.0670, -19.6414 at 2026-09-30 17:22:18 UTC, 11.18"/h at PA 84.5; slow find
# 303.0606, -19.6361, 0.82"/h at PA 254.6 (same epoch assumed)
add("Meneguzzo", "Zenodo 10.5281/zenodo.25047554", [("fast find", MJD("2026-09-30T17:22:18"), 303.0670, -19.6414, 11.18),
                                                      ("slow find", MJD("2026-09-30T17:22:18"), 303.0606, -19.6361, 0.82)])
d = pd.read_csv(U + "/roman-1083-12-unlisted-movers/inputs/detections.csv")
c = pd.read_csv(U + "/roman-1083-12-unlisted-movers/catalog.csv").set_index("obj_id")
add("Geonzon (12 movers)", "Skydex roman-1083-12-unlisted-movers", [(r.obj_id, r.mjd_utc, r.ra_deg, r.dec_deg, c.speed_arcsec_per_h[r.obj_id]) for r in d.itertuples()])
d = pd.read_csv(U + "/roman-1083-deep-stack-tno-candidates/catalog.csv")
add("Geonzon (deep stack)", "Skydex roman-1083-deep-stack-tno-candidates", [(r.id, r.epoch_mjd_utc, r.ra_deg, r.dec_deg, r.speed_arcsec_h) for r in d.itertuples()])
d = pd.read_csv(U + "/roman-1083-13-ultrafaint-tnos/roman_13_novel_astrometry.csv")
add("Jimenez Alba", "Skydex roman-1083-13-ultrafaint-tnos", [(r.designation, r.mjd, r.ra_deg, r.dec_deg, math.hypot(r.vx_arcsec_hr, r.vy_arcsec_hr)) for r in d.itertuples()])
rows = []
for f in sorted(glob.glob(U + "/roman-1083-tnos-mpc-2026-12-10/*_ades.psv")):
    for ln in open(f, encoding="utf-8"):
        q = [x.strip() for x in ln.split("|")]
        if len(q) > 8 and q[0].startswith("PBR"):
            i = [k for k, x in enumerate(q) if x.startswith("2026-")][0]
            rows.append((q[0], MJD(q[i]), float(q[i + 1]), float(q[i + 2]), np.nan))
add("roman-1083-tnos-mpc-2026-12-10", "Skydex roman-1083-tnos-mpc-2026-12-10", rows)
d = pd.read_csv(U + "/roman-1083-orion-capricornus-tracklets/catalog.csv")
d = d[d.field == "Capricornus"]
add("Orion-Capricornus tracklets", "Skydex roman-1083-orion-capricornus-tracklets (Capricornus rows)",
    [(r.candidate, r.epoch_mjd_utc, r.ra_deg, r.dec_deg, math.hypot(r.east_arcsec_h, r.north_arcsec_h)) for r in d.itertuples()])
E = pd.DataFrame(L, columns=["list", "source", "obj", "mjd", "ra", "dec", "rate"])


def nearest(sub, oids, pad=0.3):
    best = (np.inf, "", "")
    for r in sub.itertuples():
        for o in oids:
            t0, pr, pd_, cd, a, b = fits[o]
            if r.mjd < a - pad or r.mjd > b + pad:
                continue
            s = math.hypot((np.polyval(pr, r.mjd - t0) - r.ra) * cd * 3600, (np.polyval(pd_, r.mjd - t0) - r.dec) * 3600)
            if s < best[0]:
                best = (s, o, r.obj)
    return best


out = []
for name, g in E.groupby("list", sort=False):
    # lists with one position per object need the track extrapolated to their epoch; the others do not
    single = g.groupby("obj").size().max() == 1
    s, o, x = nearest(g, list(only.oid), pad=0.6 if single else 0.05)
    # objects of this list that sit on one of our unmatched tracks (median separation < 2 arcsec over its positions)
    on = set()
    if name in ("Pinho", "Meneguzzo"):
        for obj, gg in g.groupby("obj"):
            for oid in un.oid:
                t0, pr, pd_, cd, a, b = fits[oid]
                m = gg[(gg.mjd > a - 0.3) & (gg.mjd < b + 0.3)]
                if len(m) and np.median(np.hypot((np.polyval(pr, m.mjd - t0) - m.ra) * cd * 3600, (np.polyval(pd_, m.mjd - t0) - m.dec) * 3600)) < 2:
                    on.add(oid)
    out.append({"list": name, "source": g.source.iloc[0], "objects": g.obj.nunique(), "positions": len(g),
                "rate_min_arcsec_h": g.rate.min(), "rate_max_arcsec_h": g.rate.max(),
                "unmatched_tracks_on_its_objects": len(on), "of_which_only_here": len(on & set(only.oid)),
                "track_extrapolated_up_to_h": 14.4 if single else 1.2, "nearest_only_here_track": o, "its_object": x, "separation_arcsec": round(s, 1)})
# second test: same motion, track extrapolated over the whole stare
vel = {}
for (name, obj), g in E.groupby(["list", "obj"], sort=False):
    if len(g) >= 3 and g.mjd.max() > g.mjd.min():
        cd = math.cos(math.radians(g.dec.mean()))
        vel[(name, obj)] = (np.polyfit(g.mjd, g.ra, 1)[0] * cd * 150, np.polyfit(g.mjd, g.dec, 1)[0] * 150)   # arcsec/h
tv = {o: (fits[o][1][0] * fits[o][3] * 150, fits[o][2][0] * 150) for o in only.oid}
far = {}
for (name, obj), (ve, vn) in vel.items():
    g = E[(E.list == name) & (E.obj == obj)]
    for o in only.oid:
        if math.hypot(ve - tv[o][0], vn - tv[o][1]) >= 1.5:
            continue
        t0, pr, pd_, cd, a, b = fits[o]
        sep = np.hypot((np.polyval(pr, g.mjd - t0) - g.ra) * cd * 3600, (np.polyval(pd_, g.mjd - t0) - g.dec) * 3600).to_numpy()
        ext = np.clip(np.maximum(a - g.mjd.to_numpy(), g.mjd.to_numpy() - b), 0, None) * 24
        k = int(np.argmin(sep - ext))
        f = far.setdefault(name, {"same_motion_pairs": 0, "same_object_pairs": 0, "best": (np.inf, "", "", 0.0)})
        f["same_motion_pairs"] += 1
        f["same_object_pairs"] += int((sep < 5 + ext).any())
        if sep[k] < f["best"][0]:
            f["best"] = (float(sep[k]), o, obj, float(ext[k]))
for r in out:
    f = far.get(r["list"], {"same_motion_pairs": 0, "same_object_pairs": 0, "best": (np.nan, "", "", np.nan)})
    r.update({"objects_with_fitted_motion": sum(1 for k in vel if k[0] == r["list"]), "same_motion_pairs_whole_stare": f["same_motion_pairs"],
              "of_which_same_object": f["same_object_pairs"], "nearest_same_motion_track": f["best"][1], "its_object_2": f["best"][2],
              "separation_arcsec_2": round(f["best"][0], 1), "extrapolated_h": round(f["best"][3], 1)})
T = pd.DataFrame(out)
T.to_csv(OUT + "/xlists_match.csv", index=False, float_format="%.4g", lineterminator="\n")
pd.set_option("display.width", 250)
print(T.drop(columns="source").to_string(index=False))
print("same-motion test: pairs", int(T.same_motion_pairs_whole_stare.sum()), "same object", int(T.of_which_same_object.sum()))
print("only here:", len(only), "blocks", only.n_blocks.value_counts().to_dict(), "median arc h %.2f" % only.arc_h.median(),
      "single-block median arc %.2f" % only[only.n_blocks == 1].arc_h.median(), "weakest", only.sort_values("pix_Z").iloc[0][["oid", "pix_Z", "pix_epochs", "n_det"]].to_dict())
print("slowest unmatched track %.2f arcsec/h" % un.rate_arcsec_h.min())
