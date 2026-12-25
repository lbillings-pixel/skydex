"""Held-out test of amendment A3: is each accepted object where its frozen fit puts it in exposures never used for linking?
usage: heldout.py <table.npz> <checks.json> <linked cat dir> <held-out cat dir> <out.json> [self-test epoch 0-5]
With a self-test epoch, that epoch is left out of every fit and its own linked catalogues play the held-out part (code test, known data)."""
import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pyarrow.parquet as pq  # noqa: E402
from link import ARC, DE0, DIST, MJD0, RA0, UTC2TDB, Linker, observer  # noqa: E402,F401
from load import mjd, tan  # noqa: E402
from plant import inside, tan_poly  # noqa: E402
from run_search import CUT  # noqa: E402

FLOOR = 0.03     # arcsec: held-out images are not aligned to the others
COLS = ["ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "psf_gof", "sharpness", "semimajor"]
Z = np.load(sys.argv[1]); X = json.load(open(sys.argv[1].replace(".npz", "_exp.json"))); selft = int(sys.argv[6]) if len(sys.argv) > 6 else None
T = {k: Z[k] for k in ("x", "y", "t", "ep", "img", "psf_flux", "psf_flux_err", "ra_psf_err", "dec_psf_err")}
L = Linker(T["t"], T["x"], T["y"], np.hypot(T["ra_psf_err"], T["dec_psf_err"]) / np.sqrt(2), T["psf_flux"], T["psf_flux_err"], T["img"], T["ep"], np.array([e["t"] for e in X]))
O0 = observer([L.tref])[0]; linked, held = Path(sys.argv[3]), Path(sys.argv[4]); PX = [tan_poly(e) for e in X]


@lru_cache(maxsize=600)
def table(path):
    t = pq.read_table(path, columns=COLS); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in COLS}
    ok = np.isfinite(c["ra_psf"]) & np.isfinite(c["dec_psf"]) & (c["psf_flux"] > 0) & (c["psf_flux_err"] > 0); c = {k: v[ok] for k, v in c.items()}; c["x"], c["y"] = tan(c["ra_psf"], c["dec_psf"]); return c


def exposures():
    if selft is not None:
        return [dict(e, path=str(linked / (e["file"] + ".parquet")), P=p) for e, p in zip(X, PX) if e["epoch"] == selft]
    have = {e["file"] for e in X}; out = []
    for f in sorted(held.glob("r0140001*.parquet")):
        if f.stem in have: continue
        m = {k.decode(): v.decode() for k, v in pq.read_schema(f).metadata.items() if k.startswith(b"roman.meta")}; g = lambda k: m["roman.meta." + k]
        poly = np.array(g("wcsinfo.s_region").split()[2:], float).reshape(-1, 2); a, b = mjd(g("exposure.start_time")), mjd(g("exposure.end_time"))
        e = dict(file=f.stem, epoch=f"{g('observation.pass')}{g('instrument.optical_element')}", t=(a + b) / 2 - MJD0, poly=poly.tolist(), path=str(f)); e["P"] = tan_poly(e); out.append(e)
    return out


def fits(i):
    t, w = L.t[i], 1 / L.s[i] ** 2; F = np.c_[np.ones(len(i)), t]; C = np.linalg.inv(F.T @ (w[:, None] * F)); r = []
    for D in DIST:
        g = ARC / D; q = [C @ (F.T @ (w * (p[i] + g * o[i]))) for p, o in ((T["x"], L.ox), (T["y"], L.oy))]
        r.append((sum((w * (p[i] + g * o[i] - F @ c) ** 2).sum() for (p, o), c in zip(((T["x"], L.ox), (T["y"], L.oy)), q)), g, q))
    c0 = min(a[0] for a in r); k = max(1.0, c0 / max(2 * len(i) - 5, 1)); return C * k, [a for a in r if a[0] < c0 + 9 * k]


def stationary(x, y, skip):
    """a source at the same place in a linked exposure of another epoch"""
    for e, p in zip(X, PX):
        if e["epoch"] == skip or abs(p[:, 0].mean() - x) > 500 or abs(p[:, 1].mean() - y) > 500 or not inside(p, np.array([x]), np.array([y]))[0]: continue
        c = table(str(linked / (e["file"] + ".parquet")))
        if np.hypot(c["x"] - x, c["y"] - y).min() < CUT["near"]: return True
    return False


def look(e, F, C, dx, dy, flux):
    """detection near the predicted path, shifted by (dx, dy) for the false places"""
    tt = e["t"] - L.tref; ob = (observer([e["t"]])[0] - O0)[0]; P = np.array([[q[0][0] + q[0][1] * tt - g * ob[0] + dx, q[1][0] + q[1][1] * tt - g * ob[1] + dy] for _, g, q in F]); m = P[len(P) // 2]
    if not inside(e["P"].mean(0) + (e["P"] - e["P"].mean(0)) * 0.985, m[:1], m[1:])[0]: return None
    c = table(e["path"]); sp = np.sqrt(np.array([1, tt]) @ C @ np.array([1, tt])); s = np.sqrt((c["ra_psf_err"] ** 2 + c["dec_psf_err"] ** 2) / 2 + sp ** 2 + FLOOR ** 2)
    d = np.min(np.hypot(c["x"][:, None] - P[:, 0], c["y"][:, None] - P[:, 1]), 1); sn = c["psf_flux"] / c["psf_flux_err"]
    k = (d < 4 * s) & (sn > CUT["sn"]) & (c["psf_gof"] < CUT["gof0"] + (sn / CUT["gofsn"]) ** 2) & (c["sharpness"] > CUT["sharp"][0]) & (c["sharpness"] < CUT["sharp"][1]) & (c["semimajor"] < CUT["semi"])
    k &= abs(2.5 * np.log10(c["psf_flux"] / flux)) < 0.75; j = [q for q in np.where(k)[0] if not stationary(c["x"][q], c["y"][q], selft)]
    return dict(hit=bool(j), file=e["file"], miss=round(float(min(d[j])), 3) if j else None, radius=round(float(4 * np.median(s)), 3), sn=round(float(sn[j[0]]), 1) if j else None)


if __name__ == "__main__":
    E = exposures(); print("held-out exposures", len(E), flush=True); out = []
    for r in json.load(open(sys.argv[2])):
        i = np.array(r["rows"])
        if selft is not None: i = i[T["ep"][i] != selft]
        if r["tier"] != "accepted" or len(i) < 4 or len(np.unique(T["ep"][i])) < 2: continue
        C, F = fits(i); fl = float(np.median(T["psf_flux"][i])); h, fa = [], []
        for e in E:
            if np.hypot(*(e["P"].mean(0) - [r["x"], r["y"]])) > 700: continue
            q = look(e, F, C, 0, 0, fl)
            if q: h.append(q); fa += [z["hit"] for a in np.arange(8) * np.pi / 4 if (z := look(e, F, C, 60 * np.cos(a), 60 * np.sin(a), fl))]
        out.append(dict(ra=r["ra"], dec=r["dec"], set=r["set"], mag=float(31.4 - 2.5 * np.log10(fl)), exposures=h, false=fa))
    json.dump(out, open(sys.argv[5], "w")); q = [r for r in out if len(r["exposures"]) >= 2]
    f = [z for r in q for z in r["false"]]; print("objects", len(out), "with 2+ held-out exposures", len(q), "| false places with a detection: %d of %d exposures" % (sum(f), len(f)))
    for s in ("search", "development"):
        for a, b in ((20, 25.5), (25.5, 26), (26, 26.5), (26.5, 28)):
            z = [r for r in q if r["set"] == s and a <= r["mag"] < b]; print(s, "AB", a, b, "objects", len(z), "seen at least once", sum(any(e["hit"] for e in r["exposures"]) for r in z), "| exposures", sum(len(r["exposures"]) for r in z), "with a detection", sum(e["hit"] for r in z for e in r["exposures"]))
    print("not seen:", [(round(r["ra"], 4), round(r["dec"], 4), round(r["mag"], 2), len(r["exposures"])) for r in q if not any(e["hit"] for e in r["exposures"])])
