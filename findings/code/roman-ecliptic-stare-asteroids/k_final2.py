"""Assemble the object catalogue, detection tables and every quoted number for dataset K.

Usage: python -I k_final2.py <phot_prefix> <outdir>
Inputs (all produced by the earlier stages): k/real_objects.parquet, k/real_object_members.parquet,
k/real_tracklets.parquet, k/known_match.csv (JPL), k/skybot_match.csv, k/skybot_roman.csv,
<phot_prefix>_obj.csv and <phot_prefix>_epochs.csv (difference-image photometry).
"""
import json
import os
import sys

import numpy as np
import pandas as pd

def refused_control():
    """Pixel rule applied to a random sample of tracklets the acceptance rule refused (k_phot2.py k/rej all rej:300; k_conf.py k/rej rej)."""
    if not os.path.exists("k/rej_obj.csv"): return None
    T = pd.read_parquet("k/real_tracklets.parquet"); OM = pd.read_parquet("k/real_object_members.parquet")
    refused = T[~T.tid.isin(set(OM.tid)) & (T.n >= 8)]
    R = pd.read_csv("k/rej_obj.csv").merge(T[["tid", "rms", "speed"]], left_on="oid", right_on="tid")
    R = R[R.n_epochs >= 2]; ok = R[R.confirmed]; bad = R[~R.confirmed]
    return dict(refused_tracklets_n_ge_8=int(len(refused)), sampled=int(len(R)), sample_passing_pixel_rule=int(len(ok)), sample_failing=int(len(bad)),
                passing_speed_median=float(ok.speed.median()), passing_rms_gt_0p20=int((ok.rms > 0.20).sum()), passing_speed_ge_25=int((ok.speed >= 25).sum()),
                failing_static_frac_median=float(bad.static_frac.median()), failing_static_frac_gt_5=int((bad.static_frac > 5).sum()), failing_static_frac_gt_2=int((bad.static_frac > 2).sum()),
                failing_static_frac_gt_1=int((bad.static_frac > 1).sum()), passing_static_frac_median=float(ok.static_frac.median()))

pre, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
T0 = pd.Timestamp("2026-09-30T16:20:28.491")
FILTS = ("f146", "f106", "f158")
Ob = pd.read_parquet("k/real_objects.parquet")
Mem = pd.read_parquet("k/real_object_members.parquet")
Trk = pd.read_parquet("k/real_tracklets.parquet").set_index("tid")
J = pd.read_csv("k/known_match.csv")
S = pd.read_csv("k/skybot_match.csv")
K = pd.read_csv("k/skybot_roman.csv")
PO = pd.read_csv(pre + "_obj.csv")
EP = pd.read_csv(pre + "_epochs.csv")

C = Ob.merge(J[["oid", "name", "sep", "dv", "V", "extrap_h"]].rename(columns={"name": "jpl_name", "sep": "jpl_sep", "dv": "jpl_dv", "V": "jpl_V", "extrap_h": "jpl_extrap"}), on="oid")
C = C.merge(S[["oid", "sb_name", "sb_sep", "sb_dv", "sb_V", "sb_err", "sb_cls", "dh", "dg", "loose_name", "loose_sep", "loose_dv", "loose_err"]], on="oid")
C["jpl_name"] = C.jpl_name.str.strip()


# ---- known-object status (rule: position and rate both have to agree)
def status(r):
    if r.jpl_sep < 5 and r.jpl_dv < 1:
        return "known", r.jpl_name, r.jpl_sep, r.jpl_dv, "JPL"
    if r.sb_sep < 5 and r.sb_dv < 1:
        return "known", r.sb_name, r.sb_sep, r.sb_dv, "SkyBoT"
    if r.jpl_sep < 60 and r.jpl_dv < 0.3:
        return "known, orbit offset", r.jpl_name, r.jpl_sep, r.jpl_dv, "JPL"
    if r.loose_sep < 60 and r.loose_dv < 0.3:
        return "known, orbit offset", r.loose_name, r.loose_sep, r.loose_dv, "SkyBoT"
    if r.jpl_sep < 60 and r.jpl_dv < 1:
        return "possibly known", r.jpl_name, r.jpl_sep, r.jpl_dv, "JPL"
    return "unmatched", "", np.nan, np.nan, ""


st = C.apply(status, axis=1, result_type="expand")
C[["status", "known_name", "known_sep_arcsec", "known_dv_arcsec_h", "known_source"]] = st
C["_key"] = C.known_name.str.replace(r"[()]", "", regex=True).str.split().str[-2:].str.join(" ")
dupes = C[(C.known_name != "") & C.duplicated("_key", keep=False)]
C["known_any"] = C.status != "unmatched"

# ---- pixel confirmation and photometry
C = C.merge(PO, on="oid", how="left")
C["confirmed"] = C.confirmed.fillna(False).astype(bool)
C["n_epochs"] = C.n_epochs.fillna(0).astype(int)
for f in FILTS:
    for c in (f"flux_{f}", f"ferr_{f}", f"nep_{f}"):
        if c not in C:
            C[c] = np.nan
    C[f"nep_{f}"] = C[f"nep_{f}"].fillna(0).astype(int)
    snr = C[f"flux_{f}"] / C[f"ferr_{f}"]
    ok = (snr >= 3) & (C[f"nep_{f}"] >= 2)
    C[f"snr_{f}"] = snr
    C[f"mag_{f}"] = np.where(ok, 31.4 - 2.5 * np.log10(C[f"flux_{f}"].where(ok, 1.0)), np.nan)
    C[f"magerr_{f}"] = np.where(ok, 1.0857 / snr.where(ok, 1.0), np.nan)
mags = C[[f"mag_{f}" for f in FILTS]]
errs = C[[f"magerr_{f}" for f in FILTS]]
C["n_filt"] = mags.notna().sum(axis=1)
C["mag_spread"] = mags.max(axis=1) - mags.min(axis=1)
C["mag_tol"] = np.maximum(0.6, 3 * np.sqrt(2) * errs.max(axis=1))
# the three filters were taken one after another, so a difference between filters is also a difference in time (rotation)
C["phot_flag"] = np.where(C.n_filt == 0, "none", np.where(C.n_filt == 1, "one filter", np.where(C.mag_spread <= C.mag_tol, "consistent", "varies between blocks")))

# ---- V scale from the objects matched to numbered/known asteroids (JPL predicted V)
kn = C[(C.status == "known") & (C.known_source == "JPL")]
voff = {}
for f in FILTS:
    d = (kn.jpl_V - kn[f"mag_{f}"]).dropna()
    voff[f] = dict(offset=float(d.median()), scatter=float(1.4826 * (d - d.median()).abs().median()), n=int(len(d)))
vest = pd.concat([C[f"mag_{f}"] + voff[f]["offset"] for f in FILTS], axis=1)
C["V_est"] = vest.mean(axis=1)
C["mag_mean"] = mags.mean(axis=1)
C["magerr_mean"] = np.sqrt((errs ** 2).sum(axis=1)) / C.n_filt.where(C.n_filt > 0)

# ---- time-stamp check with numbered asteroids (SkyBoT position uncertainty < 0.5 arcsec)
rows = []
for r in C[(C.status == "known") & (C.sb_sep < 5) & (C.sb_err < 0.5)].itertuples():
    m = Mem[Mem.oid == r.oid]
    t = m.t_h.values
    th = min(K.t_h.unique(), key=lambda e: max(0.0, r.t_first - e, e - r.t_last))
    if max(0.0, r.t_first - th, th - r.t_last) > 0.3:
        continue
    cx, cy = np.polyfit(t - t.mean(), m.x.values, int(r.deg)), np.polyfit(t - t.mean(), m.y.values, int(r.deg))
    px, py = np.polyval(cx, th - t.mean()), np.polyval(cy, th - t.mean())
    vx, vy = np.polyval(np.polyder(cx), th - t.mean()), np.polyval(np.polyder(cy), th - t.mean())
    g = K[(K.t_h == th) & (K.name == r.sb_name)].iloc[0]
    dx, dy = px - g.x, py - g.y
    sp = np.hypot(vx, vy)
    rows.append(((dx * vx + dy * vy) / sp, (-dx * vy + dy * vx) / sp, sp))
al = np.array(rows)
mad = lambda a: float(1.4826 * np.median(np.abs(a - np.median(a))))
timing = dict(n=len(al), along_med_arcsec=float(np.median(al[:, 0])), along_scatter=mad(al[:, 0]), cross_med_arcsec=float(np.median(al[:, 1])), cross_scatter=mad(al[:, 1]),
              implied_time_offset_s=float(np.median(al[:, 0] / al[:, 2]) * 3600))

# ---- the same check against JPL's Roman-centred predictions (numbered asteroids only), which need no parallax shift
KJ = pd.read_csv("k/jpl_roman.csv")
rows = []
for r in C[(C.jpl_sep < 5) & (C.jpl_dv < 1) & ~C.jpl_name.str.startswith("(")].itertuples():
    m = Mem[Mem.oid == r.oid]
    t = m.t_h.values
    th = min(KJ.t_h.unique(), key=lambda e: max(0.0, r.t_first - e, e - r.t_last))
    if max(0.0, r.t_first - th, th - r.t_last) > 0.3:
        continue
    cx, cy = np.polyfit(t - t.mean(), m.x.values, int(r.deg)), np.polyfit(t - t.mean(), m.y.values, int(r.deg))
    px, py = np.polyval(cx, th - t.mean()), np.polyval(cy, th - t.mean())
    vx, vy = np.polyval(np.polyder(cx), th - t.mean()), np.polyval(np.polyder(cy), th - t.mean())
    g = KJ[(KJ.t_h == th) & (KJ.name.str.strip() == r.jpl_name)].iloc[0]
    dx, dy = px - g.x, py - g.y
    sp = np.hypot(vx, vy)
    rows.append(((dx * vx + dy * vy) / sp, (-dx * vy + dy * vx) / sp, sp))
aj = np.array(rows)
timing_jpl = dict(n=len(aj), along_med_arcsec=float(np.median(aj[:, 0])), along_scatter=mad(aj[:, 0]), cross_med_arcsec=float(np.median(aj[:, 1])), cross_scatter=mad(aj[:, 1]),
                  implied_time_offset_s=float(np.median(aj[:, 0] / aj[:, 2]) * 3600))

# ---- hide-the-middle: objects seen in all three blocks, first and last block joined without the middle one
mm = Mem[["oid", "tid"]].drop_duplicates()
mm["block"] = mm.tid.map(Trk.block)
hm = []
for oid, g in mm.groupby("oid"):
    a, b = g[g.block == 0].tid.tolist(), g[g.block == 2].tid.tolist()
    if a and b and (g.block == 1).any():
        A, B = Trk.loc[a[0]], Trk.loc[b[0]]
        dt = B.tm - A.tm
        hm.append(float(np.hypot(B.x0 - A.x0 - 0.5 * (A.vx + B.vx) * dt, B.y0 - A.y0 - 0.5 * (A.vy + B.vy) * dt)))
hm = np.array(hm)

# ---- catalogue-flux bias of the pipeline photometry for movers (difference flux / catalogue Kron flux)
kr = Mem.groupby(["oid", "filt"]).kron_flux.median().unstack()
bias = pd.concat([(C.set_index("oid")[f"flux_{f}"] / kr[f]).rename(f) for f in FILTS if f in kr], axis=1)
C["cat_bias"] = C.oid.map(bias.median(axis=1))
C["trail_px"] = C.rate * 294.1 / 3600 / 0.11

# ---- outputs
C["utc_first"] = [(T0 + pd.Timedelta(hours=h)).strftime("%Y-%m-%dT%H:%M:%S") for h in C.t_first]
C["utc_last"] = [(T0 + pd.Timedelta(hours=h)).strftime("%Y-%m-%dT%H:%M:%S") for h in C.t_last]
# a track whose flux is present at the same pixels in the reference exposures is a static feature, not a mover
C["tier"] = np.where(C.confirmed, "pixel-confirmed", np.where((C.Z < 2) & (C.static_frac > 5), "rejected: static feature", "catalogue-only"))
C.loc[C.tier != "pixel-confirmed", ["V_est", "mag_mean", "magerr_mean"]] = np.nan
cols = ["oid", "status", "known_name", "known_sep_arcsec", "known_source", "tier", "pix_Z", "pix_epochs", "n_det", "n_blocks", "utc_first", "utc_last", "ra_first", "dec_first", "ra_last", "dec_last",
        "rate_arcsec_h", "pa_deg", "fit_rms_arcsec", "mag_f146", "magerr_f146", "mag_f106", "magerr_f106", "mag_f158", "magerr_f158", "mag_mean", "magerr_mean", "phot_flag", "V_est"]
out = C.rename(columns={"n": "n_det", "nblocks": "n_blocks", "rate": "rate_arcsec_h", "pa": "pa_deg", "rms": "fit_rms_arcsec", "Z": "pix_Z", "n_epochs": "pix_epochs"})[cols].copy()
for c, d in (("known_sep_arcsec", 2), ("pix_Z", 1), ("ra_first", 6), ("dec_first", 6), ("ra_last", 6), ("dec_last", 6), ("rate_arcsec_h", 3), ("pa_deg", 1), ("fit_rms_arcsec", 3),
             ("mag_f146", 2), ("magerr_f146", 2), ("mag_f106", 2), ("magerr_f106", 2), ("mag_f158", 2), ("magerr_f158", 2), ("mag_mean", 2), ("magerr_mean", 2), ("V_est", 1)):
    out[c] = out[c].round(d)
out.to_csv(os.path.join(outdir, "catalog.csv"), index=False)
D = Mem[["oid", "t_h", "ra_centroid", "dec_centroid", "filt", "det"]].copy()
# mid-exposure UTC: t_h is start + exptime/2 from the header; the true mid-point is one half read frame (1.58 s) later
D["mjd_utc_mid"] = (T0.to_julian_date() - 2400000.5 + D.t_h / 24 + 1.581 / 86400).round(6)
D["ra_deg"] = D.ra_centroid.round(6)
D["dec_deg"] = D.dec_centroid.round(6)
D = D[["oid", "mjd_utc_mid", "ra_deg", "dec_deg", "filt", "det"]].sort_values(["oid", "mjd_utc_mid"])
new = set(C[(C.status == "unmatched") & C.confirmed].oid)
D = D[D.oid.isin(set(C[C.confirmed].oid))]
D[D.oid.isin(new)].to_csv(os.path.join(outdir, "detections_unmatched.csv"), index=False)
D[~D.oid.isin(new)].to_csv(os.path.join(outdir, "detections_known.csv"), index=False)
C.to_parquet("k/final2_full.parquet")

q = lambda s, ps=(0, .1, .5, .9, 1): {str(p): (None if s.dropna().empty else round(float(s.quantile(p)), 2)) for p in ps}
u = C[C.status == "unmatched"]
uc = u[u.confirmed]
kall = C[(C.status != "unmatched") & C.confirmed]
# controls: the same linking and joining run on exposure times shuffled within each filter block
ctl = {}
for sname in ("shuf1", "shuf2", "shuf3"):
    fp = f"k/{sname}_objects.parquet"
    ctl[sname] = int(len(pd.read_parquet(fp))) if os.path.exists(fp) else 0
# known asteroids predicted on a detector at the middle epoch (JPL), and whether a track matched them within 5 arcsec
KP = pd.read_csv("k/known_predicted.csv")
offs = set(C[C.status.isin(["known, orbit offset", "possibly known"])].known_name) | set(C[(C.status == "known") & (C.known_source == "SkyBoT")].known_name)
KP["offset_match"] = [any(n.strip("()") in o or o.strip("()") in n for o in offs) for n in KP.name]
KP["found"] = KP.recovered | KP.offset_match
miss = KP[~KP.found]
recov = dict(epoch_h=float(KP.t_h.iloc[0]), predicted=len(KP), matched_within_5arcsec=int(KP.recovered.sum()), matched_at_offset=int((KP.offset_match & ~KP.recovered).sum()),
             missed=miss[["name", "V", "rate"]].round(1).values.tolist(),
             slow_predicted=int((KP.rate < 30).sum()), slow_found=int((KP.found & (KP.rate < 30)).sum()), slow_found_faintest_V=float(KP[KP.found & (KP.rate < 30)].V.max()),
             fast_predicted=int((KP.rate >= 30).sum()), fast_found=int((KP.found & (KP.rate >= 30)).sum()), fast_found_V=KP[KP.found & (KP.rate >= 30)].V.tolist())
bins = np.arange(19, 29)
hist = lambda s: dict(zip([f"{a}-{a + 1}" for a in bins[:-1]], np.histogram(s.dropna(), bins)[0].tolist()))
summary = dict(
    n_tracks=len(C), n_confirmed=int(C.confirmed.sum()), status_confirmed=C[C.confirmed].status.value_counts().to_dict(), tier=C.tier.value_counts().to_dict(),
    control_time_shuffle_objects=ctl, refused_tracklet_control=refused_control(),
    n_images=len([f for f in os.listdir("kcal") if f.endswith("_cal.asdf")]), pixel_controls=json.load(open(pre + "_conf.json")),
    n_orphans=int(len(pd.read_parquet("k/orphans.parquet", columns=["det"]))), n_tracklets=int(len(Trk)), n_tracklets_not_in_objects=int((~Trk.index.isin(set(Mem.tid))).sum()),
    n_unmatched_V_lt_24=int((uc.V_est < 24).sum()), known_recovery=recov, pa_hist_45deg_bins=np.histogram(C.pa, np.arange(0, 361, 45))[0].tolist(),
    mag_mean_unmatched_confirmed=q(uc.mag_mean), mag_mean_known=q(kall.mag_mean), mag_mean_hist_unmatched=hist(uc.mag_mean), mag_mean_hist_known=hist(kall.mag_mean),
    single_block_unmatched=int((uc.nblocks == 1).sum()),
    status_by_tier=pd.crosstab(C.status, C.tier).to_dict(), blocks_by_tier=pd.crosstab(C.blocks, C.tier).to_dict(),
    unmatched_confirmed=len(uc), unmatched_catalogue_only=int((~u.confirmed).sum()),
    unmatched_confirmed_blocks=uc.blocks.value_counts().to_dict(), unmatched_confirmed_multiblock=int((uc.nblocks >= 2).sum()),
    duplicate_known_names=dupes[["oid", "known_name"]].values.tolist(),
    n_det=q(C[C.confirmed].n), span_h=q(C[C.confirmed].span), span_h_unmatched=q(uc.span), n_det_unmatched=q(uc.n), rate_all=q(C[C.confirmed].rate), rate_known=q(kall.rate), rate_unmatched_confirmed=q(uc.rate),
    pa_range_all=[round(float(C.pa.min()), 1), round(float(C.pa.max()), 1)], fit_rms=q(C.rms, (.5, .9, 1)),
    pix_Z_unmatched_confirmed=q(uc.Z), pix_epochs=q(C.n_epochs), pix_no_epochs=int((C.n_epochs == 0).sum()),
    pix_nonmember=dict(n=int((C.n_nonmember >= 2).sum()), Z_ge3=int(((C.n_nonmember >= 2) & (C.Z_nonmember >= 3)).sum()), Z_ge2=int(((C.n_nonmember >= 2) & (C.Z_nonmember >= 2)).sum()),
                       Z_lt0=int(((C.n_nonmember >= 2) & (C.Z_nonmember < 0)).sum()), Z=q(C[C.n_nonmember >= 2].Z_nonmember)),
    phot_flag_all=C.phot_flag.value_counts().to_dict(), phot_flag_unmatched_confirmed=uc.phot_flag.value_counts().to_dict(),
    V_minus_mag_known=voff, V_est_unmatched_confirmed=q(uc.V_est), V_est_known=q(kall.V_est), V_jpl_known=q(kn.jpl_V),
    V_est_hist_unmatched_confirmed=hist(uc.V_est), V_est_hist_known=hist(kall.V_est),
    mag_f146_unmatched_confirmed=q(uc.mag_f146), mag_f158_unmatched_confirmed=q(uc.mag_f158), mag_f106_unmatched_confirmed=q(uc.mag_f106),
    color_f106_minus_f158=q((C.mag_f106 - C.mag_f158)[C.phot_flag == "consistent"], (.16, .5, .84)), color_f146_minus_f158=q((C.mag_f146 - C.mag_f158)[C.phot_flag == "consistent"], (.16, .5, .84)),
    cat_bias_by_trail={str(k): round(float(v), 2) for k, v in C[C.confirmed].groupby(pd.cut(C.trail_px, [0, 5, 8, 12, 20, 40])).cat_bias.median().items()},
    known_sep=q(C[C.status == "known"].known_sep_arcsec, (.5, .9, 1)), known_dv=q(C[C.status == "known"].known_dv_arcsec_h, (.5, .9, 1)),
    known_classes=C[C.status == "known"].sb_cls.value_counts().to_dict(), known_helio_au=q(C[C.status == "known"].dh, (0, .5, 1)), known_geo_au=q(C[C.status == "known"].dg, (0, .5, 1)),
    timing_check=timing, timing_check_jpl=timing_jpl,
    block_gap_first_to_last_h=round(float(np.median([Trk.loc[g[g.block == 2].tid.iloc[0]].tm - Trk.loc[g[g.block == 0].tid.iloc[0]].tm for _, g in mm.groupby("oid") if (g.block == 0).any() and (g.block == 2).any()])), 1),
    offset_matches=C[C.status.isin(["known, orbit offset", "possibly known"])][["oid", "known_name", "known_sep_arcsec", "known_dv_arcsec_h"]].round(2).values.tolist(),
    nonmember_test={name: dict(n=int(len(g)), with_2_epochs=int((g.n_nonmember >= 2).sum()), Z_ge3=int(((g.n_nonmember >= 2) & (g.Z_nonmember >= 3)).sum()), Z_ge5=int(((g.n_nonmember >= 2) & (g.Z_nonmember >= 5)).sum()),
                                    no_undetected_exposure=int((g.n_nonmember == 0).sum()), lowest_Z=(None if (g.n_nonmember >= 2).sum() == 0 else round(float(g[g.n_nonmember >= 2].Z_nonmember.min()), 2)))
                    for name, g in (("all", C[C.confirmed]), ("unmatched", uc), ("unmatched_single_block", uc[uc.nblocks == 1]), ("unmatched_multi_block", uc[uc.nblocks > 1]))}, hide_middle=dict(n=len(hm), max_m_arcsec=float(hm.max()), n_below_1=int((hm < 1).sum())),
)
json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=1, default=float)
print(json.dumps(summary, indent=1, default=float))
pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 300)
print("not unmatched and not plain known:")
print(C[C.status.isin(["known, orbit offset", "possibly known"]) | (C.known_source == "SkyBoT")][["oid", "n", "blocks", "status", "known_name", "known_sep_arcsec", "known_dv_arcsec_h", "known_source", "confirmed"]].round(2).to_string())
print("not pixel-confirmed:")
print(C[~C.confirmed][["oid", "status", "n", "blocks", "span", "rate", "pa", "n_epochs", "Z", "n_z2", "n_nonmember", "Z_nonmember", "static_frac"]].round(2).to_string())
print("sizes:", {f: os.path.getsize(os.path.join(outdir, f)) for f in os.listdir(outdir)})
