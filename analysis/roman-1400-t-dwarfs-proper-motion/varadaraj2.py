"""The second likely brown dwarf of Varadaraj+2023 (arXiv 2304.02494, section 4.1), which is not in the list: frozen colour cuts and J shift.
usage: varadaraj2.py <phot_point.npz> <phot2.npz> <RULES2.json> <photometry.json> <sigma2.json> <out.json>     (phot2: look-up place corrected, amendment A8)"""
import json, sys
import numpy as np
pp, p2, rf, pf, sf, out = sys.argv[1:]; ra, de = 15 * (2 + 18 / 60 + 11.39 / 3600), -(5 + 29 / 60 + 56.55 / 3600); K, PH, S = (json.load(open(f)) for f in (rf, pf, sf)); P, Q = np.load(pp), np.load(p2); A = P["pairs"]
d = np.hypot((A[:, 16] - ra) * np.cos(np.radians(de)), A[:, 17] - de) * 3600; i = int(np.argmin(d)); B = ("f087", "f106", "f129", "f146", "f213"); f = {b: float(Q[b + "f"][i]) for b in B}; m = {b: 31.4 - 2.5 * np.log10(f[b]) - PH["zero_point_shift"][b] for b in B}; s = {b: 1.0857 * float(Q[b + "e"][i]) / f[b] for b in B}
t = lambda a, b: np.sqrt(s[a] ** 2 + s[b] ** 2 + .02 ** 2); c1, c2, c3, c4 = m["f129"] - m["f146"], m["f106"] - m["f129"], m["f087"] - m["f129"], m["f129"] - m["f213"]; jh = float(A[i, 4] - 1.192 - A[i, 5] + 1.605); sj = 1.6 * (.02 + .1 * 10 ** (.4 * (m["f129"] - 23.6)))
cuts = dict(K1=c1 < K["k1_f129_f146_max"] and c1 + 2 * t("f129", "f146") < K["k1_plus_2sigma_max"], K2=c2 > K["k2_f106_f129_min"] and c2 - 2 * t("f106", "f129") > K["k2_minus_2sigma_min"], K3=c3 > K["k3_f087_f129_min"], K4=c4 < K["k4_f129_f213_max"], K5=jh - 2 * sj < K["k5_video_j_h_vega_minus_2sigma_max"])
sg = max(float(np.interp(A[i, 4], S["J"]["m"], S["J"]["s"])), .035); sh = float(np.hypot(*A[i, 8:10]))
o = dict(video_row=int(A[i, 1]), separation_arcsec=round(float(d[i]), 2), ra_video=float(A[i, 16]), dec_video=float(A[i, 17]), J_vega=round(float(A[i, 4]) - 1.192, 2), searched_in_first_run=bool(np.isfinite(P["f129f"][i])), F106_F129=round(c2, 3), F129_F146=round(c1, 3), F087_F129=round(c3, 3), F129_F213=round(c4, 3), J_H_vega=round(jh, 2), cuts={k: bool(v) for k, v in cuts.items()}, shift_J_arcsec=round(sh, 3), sigma_J_arcsec=round(sg, 3), passes_motion_size=bool(sh >= max(.3, 5 * sg)))
json.dump(o, open(out, "w"), indent=1); print(json.dumps(o, indent=1))
