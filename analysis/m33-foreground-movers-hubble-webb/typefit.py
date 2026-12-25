"""Kill test 5: photometric type of each surviving star from all bands (F814W, F110W, F160W Vega; F090W, F150W, F212N AB with the aperture zero points of gate 3), by comparison with the 211 SpeX standards M4-T8.
Free brightness offset; errors: measured, plus 0.08 mag per band. F814W is left out for the T star (taken half a year after the infrared, 57 mas away). Then F360M-F430M against M33 stars nearby and against the Gaia M dwarfs (quick_look.json). usage: gates.py arguments, then first_count.json, quick_look.json, out.json"""
import contextlib
import io
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gates as G
import types_ as T  # noqa: F401  (boxes are documented there)

a = dict(zip(("data", "src", "gaia", "known", "colours", "cache"), sys.argv[1:7])); H, Ws = G.load(a["data"], a["src"], a["cache"]); D = H.D
with contextlib.redirect_stdout(io.StringIO()): Z = G.dwarfs(H, Ws, a); got = G.controls(H, Ws, a)
B = ("F814W", "F110W", "F160W", "F090W", "F150W", "F212N"); E = [e for e in json.load(open(a["colours"]))["dwarfs"]]; M = np.array([[np.nan if e[b] is None else e[b] for b in B] for e in E]); num = np.array([e["num"] for e in E]); FLOOR = 0.08; DROPPED = (5425503, 8659986)
name = lambda x: "MLT"[int(x // 10)] + "%.1f" % (x % 10)


def phot(row, W, w):
    s = W.S["f150w"]; z150, z090, z212 = Z[W.tile]; m, e = [], []
    for b in ("f814w", "f110w", "f160w"): ok = D[b + "_snr"][row] >= 3; m.append(D[b + "_vega"][row] if ok else np.nan); e.append(1.0857 / max(D[b + "_snr"][row], 1e-3))
    for b, z in (("f090w", z090), ("f150w", z150), ("f212n", z212)):
        j = w if b == "f150w" else s["to_" + b][w]; ok = b == "f150w" or j >= 0; m.append(W.S[b]["mag"][j] - z if ok else np.nan); e.append(1.0857 / W.S[b]["sn"][j] if ok else np.nan)
    return np.array(m), np.hypot(np.array(e), FLOOR)


def fit(m, e):
    """chi2 per standard with a free offset; best type, the range of types within chi2 min + 4 (at least the best three), and (added after the red team) the same range with the errors scaled to the misfit, that is within chi2 min + 4 max(1, chi2 min / dof)."""
    out = np.full(len(M), np.nan); n = np.isfinite(m).sum()
    for i, q in enumerate(M):
        g = np.isfinite(m) & np.isfinite(q)
        if g.sum() < n: continue
        w = 1 / e[g] ** 2; d = m[g] - q[g]; o = (d * w).sum() / w.sum(); out[i] = (w * (d - o) ** 2).sum()
    o = np.argsort(np.where(np.isfinite(out), out, 1e9)); k = np.unique(np.r_[o[:3], np.nonzero(out < out[o[0]] + 4)[0]]); s = np.nonzero(out < out[o[0]] + 4 * max(1, out[o[0]] / (n - 1)))[0]; s = np.unique(np.r_[k, s]); return num[o[0]], out[o[0]], n - 1, num[k].min(), num[k].max(), float(np.median(num[k])), num[s].min(), num[s].max(), out


print("control: Gaia movers (expected: K and M dwarfs, standards start at M4)"); R = []
for W in Ws:
    for row, w in got[W.tile]:
        m, e = phot(row, W, w); R.append(fit(m, e)); print("  G mover F160W %.2f: best %s chi2 %.1f/%d, range %s-%s" % (D["f160w_vega"][row], name(R[-1][0]), R[-1][1], R[-1][2], name(R[-1][3]), name(R[-1][4])))
res = {}
Q = {c["row"]: c for c in json.load(open(sys.argv[8]))}
for c in sorted(json.load(open(sys.argv[7])), key=lambda c: c["f160w_vega"]):
    W = [w for w in Ws if w.tile == c["tile"]][0]; w = int(W.S["f150w"]["tree"].query(H.xy[c["row"]] + [c["dx"], c["dy"]])[1]); m, e = phot(c["row"], W, w)
    if c["type"] == "T": m[0] = np.nan
    f = fit(m, e); q = Q[c["row"]]["lw"]; res[c["row"]] = dict(best=name(f[0]), chi2=f[1], dof=int(f[2]), lo=name(f[3]), hi=name(f[4]), med=name(f[5]), lo_scaled=name(f[6]), hi_scaled=name(f[7]), mags=dict(zip(B, [None if not np.isfinite(x) else round(float(x), 3) for x in m])), methane=q["colour"] - q["field"])
    print(c["type"], c["row"], "DROPPED (blend)" if c["row"] in DROPPED else "", dict(zip(B, m.round(2))), "| best %s chi2 %.1f for %d, range %s to %s, median %s" % (name(f[0]), f[1], f[2], name(f[3]), name(f[4]), name(f[5])), "| errors scaled to the misfit: %s to %s" % (name(f[6]), name(f[7])), "| F360M-F430M minus M33 stars %.2f +- %.2f" % (q["colour"] - q["field"], np.hypot(q["field_sd"], 1.0857 * np.hypot(1 / q["sn360"], 1 / q["sn430"]))))
    if c["type"] == "T" and c["row"] not in DROPPED:
        by = {}
        for v, x in zip(num, f[8]):
            if np.isfinite(x): by[name(np.floor(v))] = min(by.get(name(np.floor(v)), 1e9), x)
        print("    lowest chi2 per type:", " ".join("%s %.0f" % (k.replace(".0", ""), v) for k, v in sorted(by.items(), key=lambda q: ("MLT".index(q[0][0]), q[0]))))
        for i, b in enumerate(B):
            if np.isfinite(m[i]): u = m.copy(); u[i] = np.nan; g = fit(u, e); print("    without %s: best %s chi2 %.1f for %d, range %s to %s, scaled %s to %s" % (b, name(g[0]), g[1], g[2], name(g[3]), name(g[4]), name(g[6]), name(g[7])))
json.dump(res, open(sys.argv[9], "w"), indent=1)
