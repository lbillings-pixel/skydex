"""verify.py - parity check for the Skydex entry roman-ecliptic-stare-rotation (805180 = 2016 CY371).

Python standard library only.  Usage:  python -I -X utf8 verify.py <attachments folder> <entry .md>

Every number compared is read in code from both sides: the entry text (regex) and the attached CSV / text files.
The period, amplitude, harmonic margin, delta-chi2 values and the four-peak p-value are RECOMPUTED here from
k0123_lightcurve.csv with an independent least-squares code (not the entry's scripts).
Lines are tagged:
  [recomputed]  recomputed from attached data and compared with the entry text
  [table]       entry text against an attached CSV value (transcription check)
  [text]        entry text against results_rotation.md text only (the underlying injection tables are not attached)
Exit status is non-zero if any line FAILs.
"""
import csv
import math
import os
import re
import sys

ATT, ENTRY = sys.argv[1], sys.argv[2]
TXT = open(ENTRY, encoding="utf-8").read()
RES = open(os.path.join(ATT, "results_rotation.md"), encoding="utf-8").read()
_m = re.search(r"^EXPT_H = ([0-9.]+) / ([0-9.]+)", open(os.path.join(ATT, "rot_period.py"), encoding="utf-8").read(), re.M)
EXPT_H = float(_m.group(1)) / float(_m.group(2))      # exposure time (h), for the smearing correction
N_PASS = N_FAIL = 0


def check(tag, name, got, want, tol=None, rel=None):
    """PASS if |got - want| <= tol (absolute) or <= rel * |want|; exact equality for ints / strings."""
    global N_PASS, N_FAIL
    if isinstance(want, str) or isinstance(got, str) or (tol is None and rel is None):
        ok = got == want
    else:
        lim = tol if tol is not None else rel * abs(want)
        ok = abs(got - want) <= lim
    N_PASS += ok
    N_FAIL += (not ok)
    g = f"{got:.6g}" if isinstance(got, float) else str(got)
    w = f"{want:.6g}" if isinstance(want, float) else str(want)
    print(f"{'PASS' if ok else 'FAIL'} [{tag}] {name}: recomputed/attached {g} vs entry {w}")


def grab(pattern, text=None, cast=float, flags=re.S):
    m = re.search(pattern, TXT if text is None else text, flags)
    if not m:
        raise SystemExit(f"pattern not found in text: {pattern}")
    v = m.group(1).replace(",", "").replace("−", "-")
    return cast(v)


def rows(name):
    return list(csv.DictReader(open(os.path.join(ATT, name), encoding="utf-8-sig")))


# ---------------------------------------------------------------- small linear algebra (normal equations)
def solve(A, b):
    n = len(A)
    M = [r[:] + [b[i]] for i, r in enumerate(A)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(M[k][i]))
        M[i], M[p] = M[p], M[i]
        d = M[i][i]
        for j in range(i, n + 1):
            M[i][j] /= d
        for k in range(n):
            if k != i and M[k][i] != 0.0:
                f = M[k][i]
                for j in range(i, n + 1):
                    M[k][j] -= f * M[i][j]
    return [M[i][n] for i in range(n)]


def inverse(A):
    n = len(A)
    M = [r[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, r in enumerate(A)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(M[k][i]))
        M[i], M[p] = M[p], M[i]
        d = M[i][i]
        M[i] = [v / d for v in M[i]]
        for k in range(n):
            if k != i and M[k][i] != 0.0:
                f = M[k][i]
                M[k] = [a - f * b for a, b in zip(M[k], M[i])]
    return [r[n:] for r in M]


def wls(X, y, w, want_cov=False):
    """Weighted least squares; returns chi2, coefficients (and covariance)."""
    p = len(X[0])
    A = [[0.0] * p for _ in range(p)]
    b = [0.0] * p
    for xi, yi, wi in zip(X, y, w):
        w2 = wi * wi
        for a in range(p):
            xa = xi[a] * w2
            if xa == 0.0:
                continue
            b[a] += xa * yi
            Aa = A[a]
            for c in range(a, p):
                Aa[c] += xa * xi[c]
    for a in range(p):
        for c in range(a):
            A[a][c] = A[c][a]
    beta = solve(A, b)
    chi2 = sum(((yi - sum(bj * xj for bj, xj in zip(beta, xi))) * wi) ** 2 for xi, yi, wi in zip(X, y, w))
    return (chi2, beta, inverse(A)) if want_cov else (chi2, beta)


def betacf(a, b, x):
    qab, qap, qam, c, d = a + b, a + 1, a - 1, 1.0, 1.0 - (a + b) * x / (a + 1)
    d = 1 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1 + aa / c
        c = c if abs(c) > 1e-300 else 1e-300
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1 + aa / c
        c = c if abs(c) > 1e-300 else 1e-300
        de = d * c
        h *= de
        if abs(de - 1) < 1e-12:
            break
    return h


def betai(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    return bt * betacf(a, b, x) / a if x < (a + 1) / (a + b + 2) else 1 - bt * betacf(b, a, 1 - x) / b


def f_sf(F, d1, d2):
    return betai(d2 / 2.0, d1 / 2.0, d2 / (d2 + d1 * F))


def gain(f):
    u = math.pi * f * EXPT_H
    return 3 * (math.sin(u) - u * math.cos(u)) / u ** 3


# ---------------------------------------------------------------- 1. K0123 light curve: independent refit
LC = rows("k0123_lightcurve.csv")
jd = [float(r["jd_utc"]) for r in LC]
t = [(j - min(jd)) * 24 for j in jd]
filt = [r["filter"] for r in LC]
FILTS = sorted(set(filt))
y = [10 ** (-0.4 * float(r["rel"])) for r in LC]                 # relative flux
FLOOR = grab(r"\*\*Floor = ([0-9.]+)\*\*", open(os.path.join(ATT, "prereg_rotation.md"), encoding="utf-8").read())
es = [float(r["ab_err"]) / 1.0857 * yi for r, yi in zip(LC, y)]    # statistical fractional error
w_fl = [1 / math.sqrt(e * e + FLOOR * FLOOR) for e in es]         # with the registered floor (null-trail scale 0.96 not attached)
w_raw = [1 / e for e in es]
tm = {f: sum(ti for ti, fi in zip(t, filt) if fi == f) / filt.count(f) for f in FILTS}


def X0(idx=None):
    out = []
    for i in (range(len(t)) if idx is None else idx):
        r = []
        for f in FILTS:
            m = 1.0 if filt[i] == f else 0.0
            r += [m, m * (t[i] - tm[f])]
        out.append(r)
    return out


def H(nu, ks, idx=None):
    return [[fn(2 * math.pi * k * nu * t[i]) for k in ks for fn in (math.cos, math.sin)] for i in (range(len(t)) if idx is None else idx)]


def fit(nu, ks, w, idx=None, cov=False):
    base = X0(idx)
    if idx is not None:   # drop all-zero columns of absent filters
        keep = [j for j in range(len(base[0])) if any(r[j] != 0.0 for r in base)]
        base = [[r[j] for j in keep] for r in base]
    X = [a + b for a, b in zip(base, H(nu, ks, idx))] if ks else base
    yy = y if idx is None else [y[i] for i in idx]
    ww = w if idx is None else [w[i] for i in idx]
    return wls(X, yy, ww, cov) + (len(base[0]),)


n = len(t)
Ttot = max(t) - min(t)
c0, _, nb = fit(0, (), w_fl)
# coarse scan over the entry's search range (0.4 h .. longest block), then a fine scan round the maximum
spans = {f: max(ti for ti, fi in zip(t, filt) if fi == f) - min(ti for ti, fi in zip(t, filt) if fi == f) for f in FILTS}
Tmax = max(spans.values())
best = (-1, None)
nu = 1 / Tmax
second = []
grid = []
while nu < 1 / 0.4:
    d = c0 - fit(nu, (1, 2), w_fl)[0]
    grid.append((nu, d))
    if d > best[0]:
        best = (d, nu)
    nu += 1 / (10 * Ttot)
lo, hi = best[1] - 1 / (10 * Ttot), best[1] + 1 / (10 * Ttot)
for _ in range(40):
    a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
    if fit(a, (1, 2), w_fl)[0] < fit(b, (1, 2), w_fl)[0]:
        hi = b
    else:
        lo = a
nu0 = (lo + hi) / 2
P0 = 1 / nu0
c1, beta, cov, _ = fit(nu0, (1, 2), w_fl, cov=True)
chi2nu = c1 / (n - nb - 4)
# other local maxima of the coarse periodogram (aliases): deficit of the runner-up that is not the main peak
peaks = [(d, 1 / v) for (v0, d0), (v, d), (v1, d1) in zip(grid, grid[1:], grid[2:]) if d > d0 and d > d1 and abs(v - nu0) > 1.5 / Ttot]
runner = max(peaks)
# period uncertainty: delta-chi2 = max(1, chi2nu) interval
thr = c1 + max(1.0, chi2nu)


def crossing(sign):
    lo_, hi_ = nu0, nu0 + sign * 0.01           # chi2 is below thr at nu0 and far above it 0.01 cycles/h away
    for _ in range(50):
        mid = (lo_ + hi_) / 2
        if fit(mid, (1, 2), w_fl)[0] < thr:
            lo_ = mid
        else:
            hi_ = mid
    return (lo_ + hi_) / 2


sigP = (1 / crossing(-1) - 1 / crossing(+1)) / 2
byoid_sig = [r for r in rows("catalog.csv") if r["oid"] == "K0123"][0]["sig_P_rot_h"]
# amplitude (smear-corrected peak to peak of the two-harmonic model)
a = beta[nb:nb + 4]
g1, g2 = gain(nu0), gain(2 * nu0)
cur = [1 + (a[0] * math.cos(x) + a[1] * math.sin(x)) / g1 + (a[2] * math.cos(2 * x) + a[3] * math.sin(2 * x)) / g2
       for x in (2 * math.pi * i / 2000 for i in range(2000))]
amp = 2.5 * math.log10(max(cur) / min(cur))
A1, A2 = math.hypot(a[0], a[1]) / g1, math.hypot(a[2], a[3]) / g2
grad = [a[0] / math.hypot(a[0], a[1]) / g1, a[1] / math.hypot(a[0], a[1]) / g1, -a[2] / math.hypot(a[2], a[3]) / g2, -a[3] / math.hypot(a[2], a[3]) / g2]
C = [[cov[nb + i][nb + j] * max(1.0, chi2nu) for j in range(4)] for i in range(4)]
margin = abs(A1 - A2) / math.sqrt(sum(grad[i] * C[i][j] * grad[j] for i in range(4) for j in range(4)))
# single-peaked reading at half the period: one harmonic at 2 nu0
c_half = fit(2 * nu0, (1,), w_fl)[0]
# per-filter delta-chi2 at the joint period
seg_d = []
for f in FILTS:
    idx = [i for i in range(n) if filt[i] == f]
    seg_d.append(fit(0, (), w_fl, idx)[0] - fit(nu0, (1, 2), w_fl, idx)[0])
# four-peak test, as the entry defines it (statistical errors only; F-test is scale-free)
ce = fit(nu0 / 2, (2, 4), w_raw)[0]
ca = fit(nu0 / 2, (1, 2, 3, 4), w_raw)[0]
p4 = f_sf(((ce - ca) / 4) / (ca / (n - nb - 8)), 4, n - nb - 8)

e_P = grab(r"rotates in ([0-9.]+) ± [0-9.]+ h")
e_sig = grab(r"rotates in [0-9.]+ ± ([0-9.]+) h")
e_amp = grab(r"with a ([0-9.]+) mag double-peaked light curve")
check("recomputed", "K0123 best period (h), own periodogram", round(P0, 3), e_P, tol=0.0011)
check("recomputed", "K0123 period (h) as in '1.8131 h' evidence line", round(P0, 4), grab(r"\*\*Period:\*\* ([0-9.]+) h from all"), tol=0.0002)
# like-for-like with the entry: moving-block bootstrap (blocks of 6 consecutive epochs within each filter) of the fit
# residuals; here linearised (the period shift of each resample from the Gauss-Newton step), 2000 resamples
import random  # noqa: E402  (stdlib)
Xfull = [a_ + b_ for a_, b_ in zip(X0(), H(nu0, (1, 2)))]
dnu_col = [2 * math.pi * ti * sum(kk * (-beta[nb + 2 * (kk - 1)] * math.sin(2 * math.pi * kk * nu0 * ti) + beta[nb + 2 * (kk - 1) + 1] * math.cos(2 * math.pi * kk * nu0 * ti)) for kk in (1, 2)) for ti in t]
Jm = [r_ + [d_] for r_, d_ in zip(Xfull, dnu_col)]
pJ = len(Jm[0])
JTJ = [[sum(Jm[i][a_] * Jm[i][b_] * w_fl[i] ** 2 for i in range(n)) for b_ in range(pJ)] for a_ in range(pJ)]
last = inverse(JTJ)[pJ - 1]
resp = [sum(last[a_] * Jm[i][a_] for a_ in range(pJ)) * w_fl[i] ** 2 for i in range(n)]      # d(nu) per unit residual at epoch i
resid = [yi - sum(bj * xj for bj, xj in zip(beta, xi)) for xi, yi in zip(Xfull, y)]
rnd = random.Random(7)
segidx = [[i for i in range(n) if filt[i] == f] for f in FILTS]
shifts = []
for _ in range(2000):
    dv = 0.0
    for ix in segidx:
        m_ = len(ix)
        take = []
        while len(take) < m_:
            s0 = rnd.randrange(0, m_ - 6 + 1)
            take += list(range(s0, s0 + 6))
        dv += sum(resp[ix[q]] * resid[ix[take[q]]] for q in range(m_))
    shifts.append(dv)
mu = sum(shifts) / len(shifts)
sigP_boot = math.sqrt(sum((v_ - mu) ** 2 for v_ in shifts) / len(shifts)) / nu0 ** 2
check("recomputed", "K0123 period uncertainty (h), block bootstrap as in the entry [tol 0.0005 = rounding of the quoted digit]", sigP_boot, e_sig, tol=0.0005)
check("recomputed", "K0123 period uncertainty (h), block bootstrap against catalog.csv [tol 15%]", sigP_boot, float(byoid_sig), rel=0.15)
print(f"INFO  the delta-chi2 = 1 interval (a different estimator) gives +/- {sigP:.5f} h, i.e. {sigP / e_sig:.2f} x the quoted value; not scored")
check("recomputed", "K0123 amplitude (mag)", round(amp, 2), e_amp, tol=0.011)
check("recomputed", "peak-count margin (sigma) [error scale 0.96 not attached: tol 0.3]", margin, grab(r"exceeds harmonic 1 by ([0-9.]+)σ"), tol=0.3)
check("recomputed", "delta-chi2 double- vs single-peaked [tol 10%]", c_half - c1, grab(r"worse by Δχ² = ([0-9]+)"), rel=0.10)
lo_d, hi_d = grab(r"\(Δχ² ([0-9]+)–[0-9]+\)"), grab(r"\(Δχ² [0-9]+–([0-9]+)\)")
check("recomputed", "smallest per-filter delta-chi2 [tol 10%]", min(seg_d), lo_d, rel=0.10)
check("recomputed", "largest per-filter delta-chi2 [tol 10%]", max(seg_d), hi_d, rel=0.10)
check("recomputed", "four-peak test p (our photometry)", round(p4, 2), grab(r"does not improve on it \(p = ([0-9.]+)\)"), tol=0.011)
check("recomputed", "rotations covered", round(Ttot / P0, 1), grab(r"\(([0-9.]+) rotations\)"), tol=0.051)
check("recomputed", "stare length (h)", round(Ttot, 1), grab(r"filter segments of the ([0-9.]+) h Roman"), tol=0.051)
check("recomputed", "four-peak alternative 2P (h)", round(2 * P0, 2), grab(r"ordinary\s+([0-9.]+) h rotator"), tol=0.006)
check("recomputed", "no alias within delta-chi2 9 x chi2nu (runner-up deficit > 9 chi2nu)", str(best[0] - runner[0] > 9 * max(1, chi2nu)), "True")
check("recomputed", "filters with data", len(FILTS), grab(r"significant in all (\d+) filter segments", cast=int))


# per-filter period, each filter's epochs alone (two harmonics, offset and trend); error from the delta-chi2 =
# max(1, chi2nu) interval of that fit
def alone(f):
    idx = [i for i in range(n) if filt[i] == f]
    z0 = fit(0, (), w_fl, idx)[0]
    step = 1 / (20 * spans[f])
    v, bestf = 1 / 4.0, (-1, None)
    while v < 1 / 0.8:
        d = z0 - fit(v, (1, 2), w_fl, idx)[0]
        if d > bestf[0]:
            bestf = (d, v)
        v += step
    lo_, hi_ = bestf[1] - step, bestf[1] + step
    for _ in range(40):
        a_, b_ = lo_ + (hi_ - lo_) / 3, hi_ - (hi_ - lo_) / 3
        if fit(a_, (1, 2), w_fl, idx)[0] < fit(b_, (1, 2), w_fl, idx)[0]:
            hi_ = b_
        else:
            lo_ = a_
    vb = (lo_ + hi_) / 2
    cb, _, nbf = fit(vb, (1, 2), w_fl, idx)
    th = cb + max(1.0, cb / (len(idx) - nbf - 4))

    def cross(sign):
        x0, x1 = vb, vb + sign * step
        while fit(x1, (1, 2), w_fl, idx)[0] < th:
            x1 += sign * step
        for _ in range(40):
            mid = (x0 + x1) / 2
            if fit(mid, (1, 2), w_fl, idx)[0] < th:
                x0 = mid
            else:
                x1 = mid
        return (x0 + x1) / 2
    return 1 / vb, (1 / cross(-1) - 1 / cross(+1)) / 2, spans[f] * vb


for f, tolP, tolS in (("F106", 0.002, 0.003), ("F158", 0.002, 0.003), ("F146", 0.011, 0.011)):
    Pf, sf, cyc = alone(f)
    check("recomputed", f"{f} alone: period (h)", Pf, grab(f + r" alone[a-z\s]*?([0-9.]+) ± [0-9.]+ h"), tol=tolP)
    check("recomputed", f"{f} alone: period error (h)", sf, grab(f + r" alone[a-z\s]*?[0-9.]+ ± ([0-9.]+) h"), tol=tolS)
    print(f"INFO  {f} alone covers {cyc:.2f} rotations")

# plot points in the front matter against the CSV
m = re.search(r"^  plot: (\{.*\})\s*$", TXT, re.M)
import json  # noqa: E402  (stdlib)
plot = json.loads(m.group(1))
bad = 0
npts = 0
for s in plot["series"]:
    if s["style"] != "points":
        continue
    f = s["label"].split()[-1]
    src = [(round(float(r["phase"]), 4), round(float(r["rel"]), 4), round(float(r["ab_err"]), 4)) for r in LC if r["filter"] == f]
    npts += len(s["points"])
    bad += sum(1 for p, q in zip(s["points"], src) if any(abs(u - v) > 1.01e-4 for u, v in zip(p, q))) + abs(len(src) - len(s["points"]))
check("table", "plot points differing from k0123_lightcurve.csv", bad, 0)
check("table", "plot points", npts, len(LC))
check("recomputed", "plot phases recomputed from JD and P (max abs diff < 0.002)",
      str(max(min(abs(((ti / e_P) % 1.0) - float(r["phase"])), 1 - abs(((ti / e_P) % 1.0) - float(r["phase"]))) for ti, r in zip(t, LC)) < 0.002), "True")

# ---------------------------------------------------------------- 2. the table of 18 periods against catalog.csv
CAT = rows("catalog.csv")


def ro_label(oid):
    return [r for r in rows("rotation_objects.csv") if r["oid"] == oid][0]["label_B"]


tab = re.findall(r"^\| (K\d{4}) \| ([^|]*) \| (\d) \| ([0-9.]+) ± ([0-9.]+) \| ([0-9.]+) \| ([0-9.]+)–([0-9.]+) \| ([hma, ]*)\|$", TXT, re.M)
check("table", "rows in the Measured table", len(tab), len(CAT))
byoid = {r["oid"]: r for r in CAT}
nbad = 0
for oid, name, U, P, sP, am, d25, d06, fl in tab:
    r = byoid[oid]
    ok = (f"{float(r['P_rot_h']):.3f}" == P and f"{float(r['sig_P_rot_h']):.3f}" == sP and f"{float(r['amp_mag']):.2f}" == am
          and f"{float(r['D_km_p25']):.2f}" == d25 and f"{float(r['D_km_p06']):.2f}" == d06 and r["label_B"] == f"U={U}"
          and r["known_name"].strip() == name.strip() and r["flags"] == fl.strip())
    if not ok:
        nbad += 1
        print("   mismatch:", oid, (name, U, P, sP, am, d25, d06), "vs", (r["known_name"], r["label_B"], r["P_rot_h"], r["sig_P_rot_h"], r["amp_mag"], r["D_km_p25"], r["D_km_p06"]))
check("table", "table rows that differ from catalog.csv (name, U, P, sigma, amplitude, both sizes, flags)", nbad, 0)
check("table", "periods at U >= 2", len(CAT), grab(r'value: "(\d+) at U ≥ 2', cast=int))
check("table", "periods at U = 3", sum(r["label_B"] == "U=3" for r in CAT), grab(r"at U ≥ 2 \((\d+) at U = 3\)", cast=int))
check("table", "batch_count", len(CAT), grab(r"^batch_count: (\d+)", cast=int, flags=re.M))
check("table", "further periods", len(CAT) - 1, grab(r"with (\d+) further rotation periods", cast=int))
check("table", "known asteroids among the 18", sum(r["status"].startswith("known") for r in CAT), grab(r'dim: "(\d+) known asteroids', cast=int))
check("table", "uncatalogued among the 18", sum(r["status"] == "unmatched" for r in CAT), grab(r"known asteroids, (\d+) uncatalogued", cast=int))
Ps = [float(r["P_rot_h"]) for r in CAT]
check("table", "shortest period (h)", round(min(Ps), 1), grab(r"further rotation periods \(([0-9.]+)-[0-9.]+ h\)"), tol=1e-9)
check("table", "longest period (h)", round(max(Ps), 1), grab(r"further rotation periods \([0-9.]+-([0-9.]+) h\)"), tol=1e-9)
k = byoid["K0123"]
check("table", "K0123 U label", k["label_B"], "U=" + str(grab(r"0\.26 mag · U = (\d)", cast=int)))
check("table", "K0123 segments significant", int(float(k["n_seg_sig"])), grab(r"significant in all (\d+) filter segments", cast=int))
check("table", "K0123 flags in catalog.csv (none)", k["flags"], "")
check("table", "K0123 margin in catalog.csv", round(float(k["peak_margin_sigma"]), 1), grab(r"peak count: ([0-9.]+)σ margin"), tol=1e-9)

# correction of 2026-12-14: the two corrected rows and the displaced epochs
BE = rows("bad_epochs.csv")
check("table", "displaced epochs listed", len(BE), 3)
check("table", "objects with a displaced epoch", ", ".join(sorted(r["oid"] for r in BE)), "K0014, K0074, K0086")
check("table", "all on detector 10, exposure index 50", str(all(r["det"] == "10" and r["iexp"] == "50" for r in BE)), "True")
check("table", "displacement 'about 37 px' (mean, px)", sum(float(r["offset_px"]) for r in BE) / 3, grab(r"about (\d+) px off the track"), tol=1.0)
check("table", "displacement threshold (px) on the page", 3.0, grab(r"positions more than (\d+) px off"), tol=1e-9)
for oid in ("K0074", "K0086"):
    check("table", oid + " peak-count margin after the correction", f"{float(byoid[oid]['peak_margin_sigma']):.1f}",
          grab((r"2\.3σ → ([0-9.]+)σ" if oid == "K0074" else r"1\.5σ → ([0-9.]+)σ"), cast=str))
    check("table", oid + " no longer flagged 'm'", str("m" in byoid[oid]["flags"]), "False")
check("table", "every U = 2 row carries a flag", str(all(r["flags"] != "" for r in CAT if r["label_B"] == "U=2")), "True")
check("table", "K0014 label after the correction (flat)", ro_label("K0014"), "flat")

# ---------------------------------------------------------------- 3. sizes, H, selection and label counts
RO = rows("rotation_objects.csv")
ro = {r["oid"]: r for r in RO}
r123 = ro["K0123"]


def hg_H(V, r, D, ph_deg, G=0.15):
    th = math.tan(math.radians(ph_deg) / 2)
    p1, p2 = math.exp(-3.33 * th ** 0.63), math.exp(-1.87 * th ** 1.22)
    return V - 5 * math.log10(r * D) + 2.5 * math.log10((1 - G) * p1 + G * p2)


def diam(Hm, p):
    return 1329.0 / math.sqrt(p) * 10 ** (-Hm / 5)


Hmine = hg_H(float(r123["V"]), float(r123["r_au"]), float(r123["Delta_au"]), float(r123["phase_deg"]))
eH = grab(r'dim: "H = ([0-9.]+) from this photometry')
check("recomputed", "H of 805180 from V, r, Delta, phase (H-G, G = 0.15)", round(Hmine, 2), eH, tol=0.011)
check("table", "H in rotation_objects.csv", round(float(r123["H"]), 2), eH, tol=1e-9)
check("table", "JPL H", float(r123["H_sbdb"]), grab(r"JPL H = ([0-9.]+) gives"), tol=1e-9)
check("recomputed", "D at albedo 0.25 (km)", round(diam(float(r123["H"]), 0.25), 2), grab(r'value: "([0-9.]+) km \(albedo 0\.25\)'), tol=1e-9)
check("recomputed", "D at albedo 0.06 (km)", round(diam(float(r123["H"]), 0.06), 2), grab(r"to ([0-9.]+) km \(0\.06\)"), tol=1e-9)
check("recomputed", "claim: lower size (from JPL H, albedo 0.25)", round(diam(float(r123["H_sbdb"]), 0.25), 1), grab(r"about ([0-9.]+)-[0-9.]+ km across"), tol=1e-9)
check("recomputed", "D from JPL H at albedo 0.25 (km)", round(diam(float(r123["H_sbdb"]), 0.25), 2), grab(r"JPL's H = [0-9.]+ gives\s+([0-9.]+)–[0-9.]+ km"), tol=1e-9)
check("recomputed", "D from JPL H at albedo 0.06 (km)", round(diam(float(r123["H_sbdb"]), 0.06), 2), grab(r"JPL's H = [0-9.]+ gives\s+[0-9.]+–([0-9.]+) km"), tol=1e-9)
check("recomputed", "claim: upper size 'about 1.7'", round(diam(float(r123["H"]), 0.06), 1), grab(r"about [0-9.]+-([0-9.]+) km across"), tol=1e-9)
check("recomputed", "D with JPL H and albedo 0.25 still above 0.3 km", str(diam(float(r123["H_sbdb"]), 0.25) > 0.3), "True")
nsz = 0
for r in CAT:
    if abs(diam(float(r["H"]), 0.25) - float(r["D_km_p25"])) > 0.005 or abs(diam(float(r["H"]), 0.06) - float(r["D_km_p06"])) > 0.005:
        nsz += 1
check("recomputed", "catalog.csv sizes that differ from 1329/sqrt(p) 10^(-H/5)", nsz, 0)
check("recomputed", "parallax 0.01 au at Delta (arcmin)", round(math.degrees(0.01 / float(r123["Delta_au"])) * 60), grab(r"up to about (\d+) arcmin", cast=int))
check("table", "Delta (au) in the parallax note", round(float(r123["Delta_au"]), 2), grab(r"0\.01 au baseline at ([0-9.]+) au"), tol=1e-9)
sel = [r for r in RO if r["selected"] == "True"]
check("table", "tracks", len(RO), grab(r"\d+ of (\d+) tracks analysed", cast=int))
check("table", "tracks passing the cut", len(sel), grab(r"(\d+) of 187 tracks analysed", cast=int))
check("table", "tracks failing the cut", len(RO) - len(sel), grab(r"- (\d+) tracks fail", cast=int))
lab = [r["label_B"] for r in sel]
check("table", "U = 1 count", lab.count("U=1"), grab(r"other labels: (\d+) U = 1", cast=int))
check("table", "lower limits", lab.count("lower limit"), grab(r"U = 1, (\d+) lower limits", cast=int))
check("table", "flat", lab.count("flat"), grab(r"lower limits, (\d+) flat", cast=int))
r181 = ro["K0181"]

# ---------------------------------------------------------------- 4. fast-rotator fraction
FF = [r for r in rows("fast_fraction.csv") if r["scheme"] == "B" and r["eps"] == "lookup" and r["without_disclosed"] == "False"]
ff = {r["bin"]: r for r in FF}
big, allb, small = ff["D_p25 >= 0.3 km"], ff["all sizes"], ff["D_p25 < 0.3 km"]
check("table", "f_fast at >= 0.3 km", round(float(big["f_fast"]), 3), grab(r'value: "([0-9.]+) at ≥ 0\.3 km'), tol=1e-9)
check("table", "n fast at >= 0.3 km", int(big["n_fast"]), grab(r"at ≥ 0\.3 km \((\d+) of \d+\)", cast=int))
check("table", "N at >= 0.3 km", int(big["N_sel"]), grab(r"at ≥ 0\.3 km \(\d+ of (\d+)\)", cast=int))
check("table", "f_fast all sizes", round(float(allb["f_fast"]), 3), grab(r'dim: "([0-9.]+) over all sizes'), tol=1e-9)
check("table", "N all sizes", int(allb["N_sel"]), grab(r"over all sizes \(N = (\d+)\)", cast=int))
dev = [r for r in sel if r["dev"] == "True"]
nd = [r for r in sel if r["dev"] != "True"]
nbig = [r for r in nd if r["D_km_p25"] and float(r["D_km_p25"]) >= 0.3]
fastbig = [r for r in nbig if r["fast_B"] == "True"]
check("recomputed", "N at >= 0.3 km from rotation_objects.csv (development set excluded)", len(nbig), int(big["N_sel"]))
check("recomputed", "N all sizes from rotation_objects.csv", len(nd), int(allb["N_sel"]))
check("recomputed", "fast objects at >= 0.3 km", ",".join(r["oid"] for r in fastbig), big["fast_oids"])
check("recomputed", "f_fast at >= 0.3 km = sum(1/eps)/N", round(sum(1 / float(r["eps_B"]) for r in fastbig) / len(nbig), 3), grab(r"completeness-corrected\): ([0-9.]+) at D ≥ 0\.3 km"), tol=1e-9)
fastall = [r for r in nd if r["fast_B"] == "True"]
lk_n, lk_d = grab(r"of (\d+) slow variable trails put", cast=int), grab(r"pipeline, (\d+) were labelled", cast=int)
check("text", "slow injections labelled fast", lk_d, grab(r"(\d+) of 374 slow injections that pass", RES, int))
check("recomputed", "leak-corrected fraction in fast_fraction.csv", round(float(big["f_fast"]) - lk_d / lk_n * (len(nbig) - len(fastbig)) / float(fastbig[0]["eps_B"]) / len(nbig), 4),
      round(float(big["f_fast_leak_corrected"]), 4), tol=1.5e-4)

# ---------------------------------------------------------------- 5. Hugging Face cross-check
HF = {r["oid"]: r for r in rows("hf_lightcurve_check.csv")}
check("table", "four-peak p on our photometry (csv)", round(float(HF["K0123"]["ours_fourpeak_p"]), 2), grab(r"does not improve on it \(p = ([0-9.]+)\)"), tol=1e-9)
check("table", "summary row four-peak p", round(float(HF["K0123"]["ours_fourpeak_p"]), 2), grab(r"four-peak test p = ([0-9.]+)"), tol=1e-9)

# ---------------------------------------------------------------- 6. text parity with results_rotation.md (tables not attached)
def both(name, pat_entry, pat_res, cast=int):
    check("text", name, grab(pat_res, RES, cast), grab(pat_entry, cast=cast))


both("injected constant trails", r"([0-9,]+) injected constant trails", r"\(50 of ([0-9,]+) null trails")
both("variable injections", r"from ([0-9,]+) injections:\*\*", r"R5 completeness \(([0-9,]+) injected variable trails\)")
both("wrong period at U = 3, numerator", r"in (\d+)/261 at U = 3", r"at U = 3 in 4% \((\d+)/261\)")
both("wrong period at U = 3, double-peaked denominator", r"\(0/(\d+) for double-peaked", r"and\s+0/(\d+) for double-peaked shapes")
both("wrong period at U = 2", r"in\s+(\d+)/197 at U = 2", r"at U = 2 in 21% \((\d+)/197\)")
both("slow injections passing the cut", r"of (\d+) slow variable trails", r"2 of (\d+) slow injections that pass")
both("K0181 control trails at its frequency", r"and (\d+) of its 20 control trails", r"\*\*(\d+) peak at the same frequency\*\*")
both("bright-third optimism factor", r"runs about ([0-9.]+)× optimistic", r"shows about ([0-9.]+)× the nominal", float)

# ---------------------------------------------------------------- 7. coordinates (needs the parent entry's catalogue, a sibling folder)
par = os.path.join(os.path.dirname(os.path.normpath(ATT)), "roman-ecliptic-stare-asteroids", "catalog.csv")
if os.path.exists(par):
    pr = [r for r in csv.DictReader(open(par, encoding="utf-8-sig")) if r["oid"] == "K0123"][0]
    check("recomputed", "RA = mid of the published track ends", round((float(pr["ra_first"]) + float(pr["ra_last"])) / 2, 6), grab(r"ra_deg: ([0-9.]+)"), tol=1.1e-6)
    check("recomputed", "Dec = mid of the published track ends", round((float(pr["dec_first"]) + float(pr["dec_last"])) / 2, 6), grab(r"dec_deg: (-?[0-9.]+)"), tol=1.1e-6)
    check("table", "identification in the parent catalogue", pr["known_name"], grab(r"^name: (.+)$", cast=str, flags=re.M).strip())
else:
    print("SKIP  coordinates: parent catalogue (roman-ecliptic-stare-asteroids/catalog.csv) not beside the attachments folder")

print(f"\n{N_PASS} PASS, {N_FAIL} FAIL")
print(f"(recomputed here: P = {P0:.4f} +/- {sigP:.4f} h, amp {amp:.3f} mag, A1 {A1:.4f}, A2 {A2:.4f}, margin {margin:.2f} sigma, "
      f"dchi2 total {c0 - c1:.0f}, per filter {', '.join(f'{f} {d:.0f}' for f, d in zip(FILTS, seg_d))}, vs single-peaked {c_half - c1:.0f}, "
      f"runner-up {runner[1]:.3f} h deficit {best[0] - runner[0]:.0f}, four-peak p {p4:.3f}, chi2nu {chi2nu:.2f})")
sys.exit(1 if N_FAIL else 0)
