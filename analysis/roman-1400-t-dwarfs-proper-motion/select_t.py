"""Apply the frozen colour cuts (RULES2.json) and the frozen motion test to the real point sources, once.
usage: select_t.py <the eight arguments of leak.py, the last being the output json>
Functions, zero points and limits are those of leak.py: its source is run up to the first star count, so nothing is re-typed."""
import json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; out = sys.argv[8]; __file__ = str(H / "leak.py")
exec((H / "leak.py").read_text(encoding="utf8").split("# --- a. ordinary stars of the field")[0])
m = {b: M[b].copy() for b in BD}; s = {b: err[b].copy() for b in BD}
for b in ("f087", "f213"): m[b][~(s[b] < SIG / 3)] = np.nan        # below 3 sigma: treated as a limit, as pre-registered
cov = np.isfinite(P["f087lim"]) & np.isfinite(P["f106lim"]) & np.isfinite(P["f146lim"]) & np.isfinite(P["f129f"])
sj = 1.6 * (.02 + .1 * 10 ** (.4 * (m["f129"] - 23.6))); jh = mJv - mHv
c = cuts(m, s, jh, sj) & cov; mv = moved(A); k = c & mv & (A[:, 4] < R["video_j_eso_max"]); rows = []
for i in np.where(k)[0]:
    o = {b: A[i, a:a + 2] for b, a in (("J", 8), ("H", 10), ("Y", 12))}
    rows.append(dict(video_row=int(P["vid"][i]), ra_video=float(A[i, 16]), dec_video=float(A[i, 17]), J_eso=float(A[i, 4]), H_eso=float(A[i, 5]), Y_eso=float(A[i, 6]), Ks_eso=float(A[i, 7]),
        offset_arcsec={b: [float(x) for x in v] for b, v in o.items()}, mag={b: float(m[b][i]) for b in BD}, mag_err={b: float(s[b][i]) for b in BD}, n_exp={b: int(P[b + "n"][i]) for b in BD}, point_fraction={b: float(P[b + "pt"][i]) for b in BD},
        f087_3sigma_local=float(31.4 - 2.5 * np.log10(3 * P["f087lim"][i]) - Z["f087"]), f213_3sigma_local=float(31.4 - 2.5 * np.log10(3 * P["f213lim"][i]) - Z["f213"])))
rows.sort(key=lambda r: r["J_eso"]); json.dump(dict(point_sources=len(A), zero_point_shift=Z, survivors=len(rows), rows=rows), open(out, "w"), indent=1)
print("survivors", len(rows), "by J bin", np.bincount(jbin(np.array([r["J_eso"] for r in rows])) + 1, minlength=6).tolist() if rows else 0)
for r in rows: print(f'{r["ra_video"]:.5f} {r["dec_video"]:+.5f} J {r["J_eso"]:.2f} H {r["H_eso"]:.2f} Y {r["Y_eso"]:.2f}', "offs J", np.round(r["offset_arcsec"]["J"], 2), "H", np.round(r["offset_arcsec"]["H"], 2), "Y", np.round(r["offset_arcsec"]["Y"], 2), {b: round(r["mag"][b], 2) for b in BD}, r["n_exp"])
