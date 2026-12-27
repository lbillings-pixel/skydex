"""Candidate table and figure. usage: export.py <the eight arguments of leak.py, the last being survivors.json> <final.json> <judged.json> <judged2.json> <img_plan.json> <roman cut-outs> <stack w> <stack c> <stack e> <export dir>"""
import csv, json, math, sys
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; a = sys.argv[8:]; sys.argv = sys.argv[:9]; __file__ = str(H / "leak.py")
exec((H / "leak.py").read_text(encoding="utf8").split("# --- a. ordinary stars of the field")[0])
svf, fj, j1, j2, plan, cuts_dir = a[:6]; stacks = dict(zip(("172", "197", "218"), a[6:9])); E = Path(a[9]); E.mkdir(exist_ok=True); SV = {r["video_row"]: r for r in json.load(open(svf))["rows"]}; FN = json.load(open(fj)); J1 = {r["video_row"]: r for r in json.load(open(j1))["rows"]}; J2 = {r["video_row"]: r for r in json.load(open(j2))["rows"]}
def name(ra, de):
    t = math.floor(ra / 15 * 360000) / 100; s = math.floor(abs(de) * 36000) / 10; return f"J{int(t // 3600):02d}{int(t % 3600 // 60):02d}{t % 60:05.2f}{'-' if de < 0 else '+'}{int(s // 3600):02d}{int(s % 3600 // 60):02d}{s % 60:04.1f}"
rows = []; f3 = lambda x: "" if x is None or not np.isfinite(x) else f"{x:.3f}"
for r in FN:
    v = SV[r["video_row"]]; o = v["offset_arcsec"]; cd = math.cos(math.radians(r["dec"])); ra, de = r["ra"] + o["J"][0] / 3600 / cd, r["dec"] + o["J"][1] / 3600; q = [J1[r["video_row"]]["q3"], J2[r["video_row"]]["q3"] if r["video_row"] in J2 else ""]
    if q[0] == "cannot tell" and r["video_row"] == 481066: q[0] = "void"
    note = []
    if "cannot tell" in q: note.append("image check could not tell whether it moved")
    if r["n_sigma"] < 5.5: note.append("faint limit: motion only %.1f sigma" % r["n_sigma"])
    if v["mag"]["f087"] - v["mag"]["f129"] < 2.5: note.append("colours at the edge: T2 or T3 possible")
    if r["J_width"][0] > 1.3 * r["star_width"][0]: note.append("VISTA image wider than a star")
    rows.append(dict(name=name(ra, de), ra_deg_2026_95=f"{ra:.6f}", dec_deg_2026_95=f"{de:.6f}", video_row=r["video_row"], ra_deg_video=f'{r["ra"]:.6f}', dec_deg_video=f'{r["dec"]:.6f}', years=r["years"], j_images=r["j_images"], shifts_by_image="; ".join(f"{y:.2f} {a_:.3f} {b_:.3f}" for y, a_, b_ in r["epochs"]), j_width_arcsec=r["J_width"][0], star_width_arcsec=r["star_width"][0], **{f"{b}_eso": f"{v[b + '_eso']:.4f}" for b in "YJH"},
        **{f"d{x}_{b}_arcsec": f3(o[b][i]) for b in "JHY" for i, x in enumerate(("ra", "dec"))}, sigma_J_arcsec=f3(r["offset"] / r["n_sigma"] if 0 else max(float(np.interp(r["J_eso"], S["J"]["m"], S["J"]["s"])), .035)), pm_ra_mas_yr=r["pm_ra"], pm_dec_mas_yr=r["pm_dec"], pm_mas_yr=r["pm"], pm_err_mas_yr=r["pm_err"],
        **{b: f3(v["mag"][b]) for b in BD}, **{b + "_err": f3(v["mag_err"][b]) for b in BD}, **{b + "_n": v["n_exp"][b] for b in BD}, image_review_1=q[0], image_review_2=q[1], weak="; ".join(note)))
with open(E / "candidates.csv", "w", newline="\n", encoding="utf8") as f: w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
json.dump({"zero_point_shift": Z, "f087_3sigma_limit": round(lim87, 3)}, open(E / "photometry.json", "w"), indent=1); print([(r["name"], r["weak"]) for r in rows if r["weak"]])
# figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
P0 = json.load(open(plan)); ix = {p["vid"]: n for n, p in enumerate(P0)}; order = sorted(FN, key=lambda r: r["J_eso"]); show = [order[0], order[len(order) // 2]]; ink, grey, red, blue = "#222222", "#6b6b6b", "#c2410c", "#2a6f97"
plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink, "xtick.color": grey, "ytick.color": grey, "axes.edgecolor": "#bbbbbb"}); fig = plt.figure(figsize=(12, 9)); g = fig.add_gridspec(2, 4, height_ratios=[1, 1.75], hspace=.25, wspace=.08, left=.07, right=.97, top=.95, bottom=.07); G_ = np.arange(-3, 3.01, .1); full = np.arange(-4, 4 + 1e-6, .1); kk = np.abs(full) <= 3.0001
for c, r in enumerate(show):
    n = name(float(rows[[x["video_row"] for x in rows].index(r["video_row"])]["ra_deg_2026_95"]), float(rows[[x["video_row"] for x in rows].index(r["video_row"])]["dec_deg_2026_95"])); o = np.array(SV[r["video_row"]]["offset_arcsec"]["J"]); best = None; sh = r["epochs"][0]; o = np.array(sh[1:])
    for s in [dict(west=stacks["172"], centre=stacks["197"], east=stacks["218"])[r["j_images"].split("+")[0]]]:
        with fits.open(s) as h: x = next(q for q in h if getattr(q, "data", None) is not None and q.data.ndim == 2); d = np.asarray(x.data, np.float32); w_ = WCS(x.header)
        EE, NN = np.meshgrid(G_ + o[0], G_ + o[1]); px, py = w_.all_world2pix(r["ra"] + EE.ravel() / 3600 / math.cos(math.radians(r["dec"])), r["dec"] + NN.ravel() / 3600, 0)
        if px.min() < 2 or py.min() < 2 or px.max() > d.shape[1] - 3 or py.max() > d.shape[0] - 3: continue
        im = map_coordinates(d, [py, px], order=1).reshape(EE.shape)
        if 1.4826 * np.median(abs(im - np.median(im))) > .3: best = im
    new = np.load(Path(cuts_dir) / f"r{ix[r['video_row']]}.npy")[np.ix_(kk, kk)]
    for q, (im, t) in enumerate(((best, f"{n}\nVISTA J, {math.floor(2026.95 - sh[0])}"), (new, "Roman F129, 2026"))):
        ax = fig.add_subplot(g[0, 2 * c + q]); m = np.nanmedian(im); s = 1.4826 * np.nanmedian(abs(im - m)); rr = np.hypot(*np.meshgrid(G_, G_)); top = np.nanmax(im[rr < 1.2]); ax.imshow(im[:, ::-1], origin="lower", extent=[3, -3, -3, 3], cmap="gray_r", vmin=m - 2 * s, vmax=max(m + 8 * s, m + .8 * (top - m)), interpolation="nearest")
        ax.add_patch(plt.Circle((0, 0), .4, fill=False, ec=red, lw=1.4)); ax.add_patch(plt.Circle(tuple(-o), .4, fill=False, ec=blue, lw=1.4, ls="--")); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(t, fontsize=10)
a1 = fig.add_subplot(g[1, :2]); b_ = ordn & (M["f129"] > 20) & (M["f129"] < 21.5); a1.scatter((M["f106"] - M["f129"])[b_], (M["f129"] - M["f146"])[b_], s=3, c="#bbbbbb", lw=0, label="ordinary bright stars", rasterized=True)
L_ = [r for r in fld if 10 <= r["num"] < 20]; a1.scatter([r["F106"] for r in L_], [-r["F146"] for r in L_], marker="^", s=22, fc="none", ec=grey, lw=.8, label="L dwarfs (library spectra)"); T4 = [r for r in fld if r["num"] >= 24]; a1.scatter([r["F106"] for r in T4], [-r["F146"] for r in T4], marker="s", s=24, fc="none", ec=blue, lw=1, label="T4 and later (library spectra)")
a1.errorbar([SV[r["video_row"]]["mag"]["f106"] - SV[r["video_row"]]["mag"]["f129"] for r in FN], [r["F129_F146"] for r in FN], xerr=[math.hypot(SV[r["video_row"]]["mag_err"]["f106"], SV[r["video_row"]]["mag_err"]["f129"], .02) for r in FN], yerr=[math.hypot(SV[r["video_row"]]["mag_err"]["f146"], SV[r["video_row"]]["mag_err"]["f129"], .02) for r in FN], fmt="o", ms=5, c=red, elinewidth=.8, label=f"candidates ({len(FN)})")
a1.axhline(-.10, color=grey, lw=.8, ls="--"); a1.axvline(.38, color=grey, lw=.8, ls="--"); a1.set_xlim(-.05, 1.); a1.set_ylim(-.4, .45); a1.set_xlabel("F106 - F129 (AB)"); a1.set_ylabel("F129 - F146 (AB)"); a1.legend(frameon=False, fontsize=9, loc="upper left"); [a1.spines[s].set_visible(False) for s in ("top", "right")]
a2 = fig.add_subplot(g[1, 2:]); u = lag() * 45; a2.axhline(0, color="#dddddd", lw=1); a2.axvline(0, color="#dddddd", lw=1); a2.errorbar([r["pm_ra"] for r in FN], [r["pm_dec"] for r in FN], xerr=[r["pm_err"] for r in FN], yerr=[r["pm_err"] for r in FN], fmt="o", ms=5, c=red, elinewidth=.8); a2.annotate("", u, (0, 0), arrowprops=dict(arrowstyle="->", color=blue, lw=1.6)); a2.text(72, -70, "arrow: expected drift of old-disc stars", color=blue, fontsize=9.5)
a2.set_xlim(75, -75); a2.set_ylim(-75, 75); a2.set_aspect("equal"); a2.set_xlabel("Motion in RA cos Dec (mas/yr)"); a2.set_ylabel("Motion in Dec (mas/yr)"); a2.yaxis.tick_right(); a2.yaxis.set_label_position("right"); [a2.spines[s].set_visible(False) for s in ("top", "left")]
fig.savefig(E / "figure.png", dpi=110)
