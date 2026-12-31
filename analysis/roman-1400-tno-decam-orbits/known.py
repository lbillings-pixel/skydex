"""Known objects (section "Known objects" of docs/prereg.md, notes A15 and A24): the joint orbits against the Minor Planet Center's files. Refuses to run before the 2023 results are committed.
usage: known.py <data dir> <results dir> <directory with MPCORB.DAT.gz, Distant.txt, Unusual.txt, itf.txt.gz, SHA256.txt>   -> known_objects.json"""
import gzip, hashlib, json, subprocess, sys
from pathlib import Path
import erfa, numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
TOL, NEAR, DATES = 30., 600., np.array([60600., 60700., 60950., 61050., 61400.])  # arcsec; arcsec; two dates in each DECam season and the Roman date (MJD)
EPS = np.radians(84381.448 / 3600); ECL = np.array([[1, 0, 0], [0, np.cos(EPS), -np.sin(EPS)], [0, np.sin(EPS), np.cos(EPS)]])  # ecliptic -> equator
class Long:
    """Sun, Earth and giant planets 1950 to 2027 from the analytic series of ERFA (epv00, plan94), in place of the JPL tables of 2022 to 2026; good to far better than an arcsecond for a body at 30 au or more"""
    def __init__(s):
        t = np.arange(33282., 61770., 5.); h, b = erfa.epv00(2400000.5, t); s.f = {"earth": CubicHermiteSpline(t, b["p"], b["v"]), "sun": CubicHermiteSpline(t, b["p"] - h["p"], b["v"] - h["v"])}
        for k, n in ((5, "jupiter"), (6, "saturn"), (7, "uranus"), (8, "neptune")): q = erfa.plan94(2400000.5, t, k); s.f[n] = CubicHermiteSpline(t, b["p"] - h["p"] + q["p"], b["v"] - h["v"] + q["v"])
    def geo(s, utc): return s.f["earth"](np.asarray(utc) + o.UTC2TDB)
def day(y, m, d): y, m = np.where(m <= 2, y - 1, y), np.where(m <= 2, m + 12, m); return np.floor(365.25 * (y + 4716)) + np.floor(30.6001 * (m + 1)) + d + 2 - y // 100 + y // 400 - 1524.5 - 2400000.5  # Gregorian -> MJD
def committed(f): r = subprocess.run(["git", "-C", str(f.parent), "status", "--porcelain", "--", str(f)], capture_output=True, text=True); assert f.exists() and r.returncode == 0 and not r.stdout.strip(), f"{f.name} must exist and be committed first"
def table(f):
    """orbits of a file in the MPCORB format: heliocentric elements, J2000 ecliptic"""
    L = [x for x in (gzip.open(f, "rt", encoding="latin-1") if f.suffix == ".gz" else open(f, encoding="latin-1")) if len(x) > 165]; T, bad = [], 0
    for x in L:
        try: e = x[20:25]; T.append((int(e[0], 36) * 100 + int(e[1:3]), int(e[3], 36), int(e[4], 36), *(float(x[a:b]) for a, b in ((26, 35), (37, 46), (48, 57), (59, 68), (70, 79), (92, 103))), int(x[123:126].strip() or 0), x[166:194].strip(), x[127:136].strip(), x[8:13].strip(), x[194:202].strip()))
        except ValueError: bad += 1
    E = np.array([r[:9] for r in T], float).reshape(-1, 9); return dict(ep=day(E[:, 0], E[:, 1], E[:, 2]), M=np.radians(E[:, 3]), w=np.radians(E[:, 4]), N=np.radians(E[:, 5]), i=np.radians(E[:, 6]), e=E[:, 7], a=E[:, 8], opp=np.array([r[9] for r in T]), name=np.array([r[10] for r in T]), arc=np.array([r[11] for r in T]), H=np.array([r[12] for r in T]), last=np.array([r[13] for r in T]), unread=bad)
def helio(T, t):
    """two-body heliocentric states (equator) at t, or at each orbit's own epoch if t is None"""
    n = np.sqrt(o.K2 / T["a"] ** 3); M = T["M"] + (0 if t is None else n * (t - T["ep"])); M = (M + np.pi) % (2 * np.pi) - np.pi; e = T["e"]; E = M + e * np.sin(M)
    for _ in range(60): E = E - np.clip((E - e * np.sin(E) - M) / (1 - e * np.cos(E)), -1, 1)
    c, s, b = np.cos(E), np.sin(E), np.sqrt(1 - e * e); P = np.c_[T["a"] * (c - e), T["a"] * b * s]; V = np.c_[-s, b * c] * (n * T["a"] / (1 - e * c))[:, None]
    cw, sw, cN, sN, ci, si = np.cos(T["w"]), np.sin(T["w"]), np.cos(T["N"]), np.sin(T["N"]), np.cos(T["i"]), np.sin(T["i"]); U = np.stack([cw * cN - sw * sN * ci, cw * sN + sw * cN * ci, sw * si], 1); W = np.stack([-sw * cN - cw * sN * ci, -sw * sN + cw * cN * ci, cw * si], 1)
    return (P[:, :1] * U + P[:, 1:] * W) @ ECL.T, (V[:, :1] * U + V[:, 1:] * W) @ ECL.T
def to_T0(x, v, ep, R):
    """states about the barycentre at their epochs, brought to MJD 61400 with the Sun and the giant planets"""
    X, V = np.empty_like(x), np.empty_like(v)
    for t0 in np.unique(ep):
        k = ep == t0; y, z, t = x[k], v[k], t0; n = max(1, int(np.ceil(abs(o.T0 - t0) / 10))); h = (o.T0 - t0) / n
        for _ in range(n):
            a = o.acc(y, t, R); b = o.acc(y + h / 2 * z, t + h / 2, R); c = o.acc(y + h / 2 * z + h * h / 4 * a, t + h / 2, R); d = o.acc(y + h * z + h * h / 2 * b, t + h, R)
            y, z, t = y + h * z + h * h / 6 * (a + b + c), z + h / 6 * (a + 2 * b + 2 * c + d), t + h
        X[k], V[k] = y, z
    return X, V
def catalogue(f, Q, R):
    """for each target: the entries within TOL (or 3 sigma) of it at all five dates, and all distant ones within NEAR on the Roman date"""
    T = table(f); ok = (T["e"] < 1) & (T["a"] > 0); T = {k: v[ok] if isinstance(v, np.ndarray) else v for k, v in T.items()}; x = helio(T, 61400.)[0] + R.f["sun"](61400.) - R.geo(61400.); r = np.linalg.norm(x, axis=1); out = {}
    near = np.zeros(len(r), bool)
    for q in Q.values(): near |= (x @ q["B"][2]) / r > np.cos(np.radians(3))
    S = {k: v[near] if isinstance(v, np.ndarray) else v for k, v in T.items()}; X, V = helio(S, None); X, V = to_T0(X + R.f["sun"](S["ep"]), V + R.f["sun"].derivative()(S["ep"]), S["ep"], R)
    for i, q in Q.items():
        W = o.path(o.params(X, V, q["B"]), q["B"], DATES, R.geo(DATES), R) - o.path(q["p"], q["B"], DATES, R.geo(DATES), R)[0]; d = np.hypot(W[..., 0], W[..., 1]); far = np.linalg.norm(X, axis=1); full = (d <= np.maximum(TOL, 3 * q["sig"](DATES))).all(1); show = full | ((d[:, -1] <= NEAR) & (far > 25))
        out[i] = [dict(name=str(S["name"][k]), match=bool(full[k]), arcsec=np.round(d[k], 1).tolist(), distance_au=round(float(far[k]), 2), oppositions=int(S["opp"][k]), arc=str(S["arc"][k]), H=str(S["H"][k])) for k in np.where(show)[0][np.argsort(d[show, -1])]]
        # a distant orbit from a single opposition can be wrong by degrees: how many could hide a match
        out[i + "_loose"] = int(((d[:, -1] <= 3 * 3600) & (far > 25) & (S["opp"] <= 1)).sum())
    return dict(orbits=len(r), unread=T["unread"], within_3_deg=int(near.sum()), targets=out)
def itf(f, Q, SH):
    """tracklets of the Isolated Tracklet File on a target's path (or on the path moved by a shift): every position within TOL or 3 sigma, and the motion of the object to 2 arcsec over the tracklet"""
    lo = min(q["ra"](q["t"]).min() for q in Q.values()) - 1, min(q["de"](q["t"]).min() for q in Q.values()) - 1; hi = max(q["ra"](q["t"]).max() for q in Q.values()) + 1, max(q["de"](q["t"]).max() for q in Q.values()) + 1; keep, n, odd = [], 0, 0; F = gzip.open(f, "rb"); rest = b""
    while True:
        z = F.read(81 * 400000); b = rest + z; cut = b.rfind(b"\n") + 1 if z else len(b); rest = b[cut:]; b = b[:cut]
        if not b: break
        A = np.frombuffer(b, "S1")
        if len(A) % 81 or not (A[80::81] == b"\n").all(): L = b.splitlines(); odd += sum(len(x) != 80 for x in L); A = np.frombuffer(b"".join(x[:80].ljust(80) + b"\n" for x in L), "S1")
        A = A.reshape(-1, 81); n += len(A); g = lambda a, e: np.ascontiguousarray(A[:, a:e]).view(f"S{e - a}")[:, 0]
        def num(a, e): x = g(a, e); w = np.char.isdigit(np.char.replace(np.char.strip(x), b".", b"")); y = np.full(len(A), np.nan); y[w] = x[w].astype(float); return y
        A = A[np.isfinite(num(32, 34)) & np.isfinite(num(45, 47)) & (A[:, 14] != b"s")]; ra = 15 * (num(32, 34) + num(35, 37) / 60); de = (num(45, 47) + num(48, 50) / 60) * np.where(A[:, 44] == b"-", -1, 1); A = A[((ra - lo[0] + 1) % 360 < hi[0] - lo[0] + 2) & (de > lo[1] - 1) & (de < hi[1] + 1)]
        if not len(A): continue
        s1, s2 = num(38, 44), num(51, 56); t = day(num(15, 19), num(20, 22), num(23, 32)); ra = 15 * (num(32, 34) + num(35, 37) / 60 + np.nan_to_num(s1) / 3600); de = (num(45, 47) + num(48, 50) / 60 + np.nan_to_num(s2) / 3600) * np.where(A[:, 44] == b"-", -1, 1)
        w = np.isfinite(t) & np.isfinite(ra) & np.isfinite(de); keep += list(zip(np.char.add(g(5, 12), g(77, 80))[w], t[w], ra[w], de[w], (A[:, 14] == b"S")[w], g(65, 71)[w]))
    key = np.array([k[0] for k in keep]); t, ra, de = (np.array([k[j] for k in keep]) for j in (1, 2, 3)); sp = np.array([k[4] for k in keep], bool); mag = np.array([k[5] for k in keep]); u, g = np.unique(key, return_inverse=True); N = np.bincount(g); out = dict(lines=n, odd_lines=odd, lines_in_the_area=len(t), tracklets_in_the_area=len(u), targets={}); print("ITF lines", n, "odd", odd, "in the area", len(t), "tracklets", len(u))
    for i, q in Q.items():
        use = (t > q["t"][0]) & (t < q["t"][-1]); c = np.cos(np.radians(de)); dx, dy = ((ra - q["ra"](t) + 180) % 360 - 180) * c * 3600, (de - q["de"](t)) * 3600; tol = np.maximum(np.where(sp, 120., TOL), 3 * q["sig"](t)); hits = []
        for m, (sx, sy) in enumerate(SH):
            on = use & (np.hypot(dx - sx, dy - sy) <= tol); full = np.where(np.bincount(g, on, len(N)) == N)[0] if on.any() else []; H = []
            for k in full: w = np.where(g == k)[0]; spread = float(max(np.ptp(dx[w]), np.ptp(dy[w]))); H.append(dict(tracklet=u[k].decode(), n=len(w), mjd=[round(float(t[w].min()), 5), round(float(t[w].max()), 5)], arcsec=round(float(np.hypot(dx[w] - sx, dy[w] - sy).max()), 1), spread=round(spread, 2), motion=bool(len(w) > 1 and spread <= 2.), mag=mag[w[0]].decode().strip()))
            hits.append(H)
        out["targets"][i] = dict(from_mjd=float(q["t"][0]), tracklets_of_these_dates_in_the_area=int(len(np.unique(g[use]))), on_path=hits[0], match=[h for h in hits[0] if h["motion"]], shifted_on_path=[len(h) for h in hits[1:]], shifted_match=[sum(x["motion"] for x in h) for h in hits[1:]])
    return out
def targets(OUT, ids, R, first=47892.):
    """joint orbits with their predicted places and one-sigma errors on a grid of dates; dates on which 3 sigma is more than 10 arcmin are left out"""
    Q = {}
    for i in ids:
        F = json.load(open(OUT / f"{i}_final.json")); p, C, B = np.array(F["p"]), np.array(F["C"]), np.array(F["B"]); t = np.arange(first, 61450., 5.); J = o.jac(p, B, t[::6], R.geo(t[::6]), R); s = np.array([np.sqrt(np.linalg.eigvalsh(j @ C @ j.T)[-1]) for j in J]); k = np.interp(t, t[::6], s); a = np.where(3 * k > NEAR)[0]; t, k = (t[a[-1] + 1:], k[a[-1] + 1:]) if len(a) else (t, k)
        r, d = o.sky(o.path(p, B, t, R.geo(t), R)[0], B); r = np.degrees(np.unwrap(np.radians(r))); r -= 360 * np.floor(r[-1] / 360); Q[i] = dict(p=p, B=B, t=t, ra=CubicSpline(t, r), de=CubicSpline(t, d), sig=lambda x, t=t, k=k: np.interp(x, t, k))
    return Q
def main(D, OUT, M, ids, gate=True):
    if gate: [committed(OUT / f"R1400-{i}_test23.json") for i in ("D032", "D044", "S146")]; [committed(OUT / f"{i}_final.json") for i in ids]; committed(Path(__file__))
    sums = dict(reversed(x.split()) for x in (M / "SHA256.txt").read_text().splitlines() if x.strip()); names = ("MPCORB.DAT.gz", "Distant.txt", "Unusual.txt", "itf.txt.gz")
    for f in names:
        h = hashlib.sha256()
        with open(M / f, "rb") as z:
            while b := z.read(1 << 24): h.update(b)
        assert h.hexdigest() == sums["*" + f], f"checksum of {f}"
    R = Long(); Rf = o.Ref(D / "ref"); Q = targets(OUT, ids, R); chk = {i: float(np.hypot(*(o.path(q["p"], q["B"], DATES, R.geo(DATES), R)[0] - o.path(q["p"], q["B"], DATES, Rf.ctio(DATES), Rf)[0]).T).max()) for i, q in Q.items()}; print("places with these ephemerides against those of the search: at most %.2f arcsec" % max(chk.values())); assert max(chk.values()) < 2
    res = dict(sha256={k: sums["*" + k] for k in names}, tolerance_arcsec=TOL, dates_mjd=DATES.tolist(), three_sigma_on_dates={i: np.round(3 * q["sig"](DATES), 2).tolist() for i, q in Q.items()}, files={})
    for f in names[:3]:
        r = res["files"][f] = catalogue(M / f, Q, R); print(f, "orbits", r["orbits"], "unread", r["unread"], "within 3 deg", r["within_3_deg"])
        for i in ids: print("  ", i, "MATCH" if any(x["match"] for x in r["targets"][i]) else "none", "| single-opposition distant orbits within 3 deg:", r["targets"][i + "_loose"], "|", *(f"{x['name']} {x['arcsec'][-1]:.0f} arcsec, {x['distance_au']} au, {x['oppositions']} opp;" for x in r["targets"][i][:3]))
    SH = [(0., 0.)] + [(a * s * (j == 0), a * s * (j == 1)) for a in (300., 600., 900., 1200.) for s in (1, -1) for j in (0, 1)]; r = res["files"]["itf.txt.gz"] = itf(M / "itf.txt.gz", Q, SH); res["itf_shifts"] = SH[1:]
    for i in ids: z = r["targets"][i]; print("  ", i, "from MJD %.0f" % z["from_mjd"], "tracklets in the area", z["tracklets_of_these_dates_in_the_area"], "| on the path", len(z["on_path"]), "with matching motion", len(z["match"]), z["match"], "| 16 shifted paths: on the path", sum(z["shifted_on_path"]), "matching", sum(z["shifted_match"]))
    return res
if __name__ == "__main__":
    D, OUT, M = map(Path, sys.argv[1:4]); V = {z["id"]: z for z in json.load(open(OUT / "verdicts.json"))}; ids = sorted(i for i, z in V.items() if z["accepted"]); assert len(ids) == 10
    res = main(D, OUT, M, [*ids, "R1400-S084", "R1400-K004"]); (OUT / "known_objects.json").write_text(json.dumps(res, indent=0) + "\n", newline="\n"); print("wrote known_objects.json")
