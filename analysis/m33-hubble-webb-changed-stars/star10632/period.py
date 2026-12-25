"""Period of star 10632 before the fade: each data set alone, all together, and without the faintest K point (exploratory, made after unblinding).
Model: one cosine with a common period and phase, own mean and amplitude (>= 0) per band. Errors: K 0.10, 3.6 micron 0.08, 4.5 micron 0.10 mag. Allowed range: chi2 rise below 4 after rescaling the errors to chi2/dof = 1.
usage: period.py <nearinfrared.csv> <spitzer.csv> <kconv.json> <out.json> <spitzer_single.csv>"""
import csv, json, sys
import numpy as np
N = [r for r in csv.DictReader(open(sys.argv[1])) if r["band"] == "K"]; S = list(csv.DictReader(open(sys.argv[2]))); C = json.load(open(sys.argv[3])); a = lambda q: np.array(q, float)
k = a([(r["mjd"], r["mag"]) for r in N if r["source"] == "UKIRT/UIST"]); B = {"K": (k[:, 0], k[:, 1], .10)}
for m, s in (("3.6", .08), ("4.5", .10)): q = a([(r["mjd"], r["mag"]) for r in S if r["micron"] == m]); B[m] = (q[:, 0], q[:, 1], s)
def fit(P, bands):
    best = (1e9, 0, {})
    for ph in np.arange(0, 1, .01):
        c = 0; q = {}
        for b, (t, m, s) in bands.items():
            f = -np.cos(2 * np.pi * (t / P - ph)); M = np.c_[np.ones_like(f), f]; z = np.linalg.lstsq(M, m, rcond=None)[0]
            if z[1] < 0: z = np.array([m.mean(), 0.])
            c += (((m - M @ z) / s) ** 2).sum(); q[b] = z
        if c < best[0]: best = (c, ph, q)
    return best
X1 = [(r["micron"], float(r["mjd"]), float(r["mag"])) for r in csv.DictReader(open(sys.argv[5]))]; odd = min(X1, key=lambda q: q[2])  # visits with one exposure; the outlier is the brightest
def more(outlier):
    return {b: (np.r_[B[b][0], [q[1] for q in X1 if q[0] == b and (outlier or q != odd)]], np.r_[B[b][1], [q[2] for q in X1 if q[0] == b and (outlier or q != odd)]], B[b][2]) for b in ("3.6", "4.5")}
G = np.arange(500, 1301, 1.); keep = np.arange(len(k)) != k[:, 1].argmax(); kk = {"K": (k[keep, 0], k[keep, 1], .10)}; out = {}
for name, bands in (("K", {"K": B["K"]}), ("K without its faintest point", kk), ("Spitzer", {b: B[b] for b in ("3.6", "4.5")}), ("all", B), ("all without the faintest K point", {**B, **kk}), ("Spitzer, single exposures added, without the outlier", more(False)), ("Spitzer, all single exposures added", more(True))):
    X = a([fit(P, bands)[0] for P in G]); i = X.argmin(); n = sum(len(v[0]) for v in bands.values()); dof = n - 2 - 2 * len(bands); ok = G[X < X[i] + 4 * max(1, X[i] / dof)]
    out[name] = dict(points=n, period=G[i], chi2=round(float(X[i]), 1), dof=dof, low=ok.min(), high=ok.max(), one_interval=bool(len(ok) == ok.max() - ok.min() + 1)); print(name, out[name])
out["single_exposure_visits"] = dict(number=len(X1), bands=sorted({q[0] for q in X1}), outlier=dict(micron=odd[0], mjd=odd[1], mag=odd[2])); q = fit(out["all"]["period"], B)[2]; out["k_full_swing_all"] = round(2 * float(q["K"][1]), 2); out["k_range_observed"] = round(float(np.ptp(k[:, 1])), 2)
f = max((sum(fit(P, bb)[2]["K"]), P) for P in np.arange(700, 1101, 5.) for bb in (B, {"K": B["K"]})); out["faintest_k_any_fit_700_1100"] = round(float(f[0]), 2)
u = [r for r in N if r["source"] == "UHS DR3"][0]; c, ph, q = fit(out["all"]["period"], B); out["k_nov2018_predicted"] = round(float(q["K"][0] - q["K"][1] * np.cos(2 * np.pi * (float(u["mjd"]) / out["all"]["period"] - ph))), 2); out["k_nov2018_seen"] = float(u["mag"])
c, ph, q = fit(out["all"]["period"], B); P = out["all"]["period"]; out["phase_all"] = {n: round((t / P - ph) % 1, 2) for n, t in (("Hubble Aug 2017", 57974.7), ("Webb Aug 2022", 59809.8), ("Webb Jan 2024", 60326.1), ("Webb Dec 2026", 61395.3))}
# Hubble, 2017-08-09: H expected from the two UKIRT H points (which fix mean and swing) for every allowed period of the joint fit
hh = a([(r["mjd"], r["mag"]) for r in csv.DictReader(open(sys.argv[1])) if r["band"] == "H"]); e = []
for P in np.arange(out["all"]["low"], out["all"]["high"] + 1, 5.): ph = fit(P, B)[1]; f = lambda t: -np.cos(2 * np.pi * (t / P - ph)); z = (hh[1, 1] - hh[0, 1]) / (f(hh[1, 0]) - f(hh[0, 0])); e.append(hh[0, 1] + z * (f(57974.7) - f(hh[0, 0])))
out["h_aug2017_expected"] = [round(float(min(e)), 2), round(float(max(e)), 2)]
# if the old cycle still ran: the first maximum after the last Webb date, for every allowed period of each fit
import datetime as dt  # noqa: E402
nx = {}
for name, bands in (("K", {"K": B["K"]}), ("Spitzer", {b: B[b] for b in ("3.6", "4.5")}), ("all", B)):
    v = []
    for P in np.arange(out[name]["low"], out[name]["high"] + 1, 5.): ph = fit(P, bands)[1]; v.append(61395.3 + (1 - (61395.3 / P - ph) % 1) * P)
    nx[name] = [(dt.date(1858, 11, 17) + dt.timedelta(z)).isoformat() for z in (min(v), max(v))]
out["next_maximum_if_cycle_goes_on"] = nx; print(nx)
# how well each data set fixes the phase at the last Webb date, and the K swing the K data alone allow (added after the red team's first review)
g = {}
for name, bands in (("K", {"K": B["K"]}), ("Spitzer", {b: B[b] for b in ("3.6", "4.5")}), ("all", B)):
    v = np.sort([(61395.3 / P - fit(P, bands)[1]) % 1 for P in np.arange(out[name]["low"], out[name]["high"] + 1, 1.)]); g[name] = round(float(np.diff(np.r_[v, v[0] + 1]).max()), 2)
out["largest_phase_gap_dec2026"] = g; s = [2 * float(fit(P, {"K": B["K"]})[2]["K"][1]) for P in np.arange(out["K"]["low"], out["K"]["high"] + 1, 1.)]; out["k_full_swing_K_alone"] = [round(min(s), 2), round(max(s), 2)]; print(g, out["k_full_swing_K_alone"])
json.dump(out, open(sys.argv[4], "w"), indent=1); print({a: b for a, b in out.items() if not isinstance(b, dict) or a == "phase_all"})
