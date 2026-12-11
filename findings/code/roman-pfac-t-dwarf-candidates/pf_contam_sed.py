"""Inverted extragalactic test (steelman, 2026-12-11; added after selection). Two questions:
 (1) Does ANY simple galaxy or quasar SED in a broad grid pass the frozen colour cuts (pf/rule.json), with and without
     the F087 cut, and what does it take?
 (2) Can any of those SEDs reproduce each candidate's MEASURED colours as well as the T-dwarf templates do?
     chi2 over F129-F158, F158-F184, F106-F129 and F087-F129 (a one-sided penalty when F087 is a 2-sigma limit, as in
     pf_type.py), errors = forced-photometry errors + 0.05 mag model floor per colour.

Galaxies: f_nu ~ lambda^(beta+2) x 10^(-0.4 A(lambda)) (Calzetti 2000, R_V 4.05) with a 4000 A break of strength D
(flux below 4000 A rest divided by D); no flux below Lyman-alpha at z > 5. Narrow lines with rest EWs tied to
EW([OIII]5007) = E: [OII]3727 0.2E, Hbeta 0.15E, [OIII]4959 0.33E, Halpha+[NII] r*E (r = 0.3, 0.8, 2), [SIII]9069 0.03E,
[SIII]9531 0.07E, HeI10830 0.05E, Pabeta 0.08 r E; lines attenuated like the continuum (EWs unchanged).
Quasars: f_nu ~ nu^alpha, broad lines Lya+NV (rest EW L), CIV 0.25L, CIII] 0.15L, MgII 0.25L, Hbeta 0.5L, Halpha 2.5L,
Pabeta 0.5L. Lines are delta functions weighted by the filter curves (photon-weighted AB, as pf_templates.py).
Every model colour gets the A4 data - synthetic offsets from rule.json, as the T templates do in pf_type.py, so models,
templates, thresholds and data are on one system.
Usage: python -I pf_contam_sed.py pf/dl_splat pf/rule.json pf/candidates_final.csv pf/forced4_bands.csv"""
import gzip, itertools, json, os, sys
import numpy as np, pandas as pd

d, R = sys.argv[1], json.load(open(sys.argv[2]))
BANDS = ["F087", "F106", "F129", "F158", "F184"]
w = np.linspace(0.70, 2.10, 2801)
T, den = {}, {}
for b in BANDS:
    a = np.loadtxt(gzip.open(os.path.join(d, f"Roman-WFI_{b}.txt.gz"), "rt"), comments="#")
    T[b] = np.interp(w, a[:, 0], a[:, 1], left=0, right=0); den[b] = np.trapezoid(T[b] / w, w)
TB = np.array([T[b] for b in BANDS]); DEN = np.array([den[b] for b in BANDS])


def calz(lam):
    x = 1 / lam
    k = np.where(lam >= 0.63, 2.659 * (-1.857 + 1.040 * x) + 4.05, 2.659 * (-2.156 + 1.509 * x - 0.198 * x ** 2 + 0.011 * x ** 3) + 4.05)
    return np.clip(k, 0, None)


def band_cont(flam):            # flam: (..., nw) -> band fluxes (..., 5)
    return np.trapezoid(flam[..., None, :] * TB * w, w, axis=-1) / DEN


def band_line(lam_obs):          # per unit (EW_obs [micron] x f_lambda at the line): contribution to each band
    return np.array([np.interp(lam_obs, w, T[b]) * lam_obs / den[b] for b in BANDS])


def colours(F):                  # F (..., 5) band fluxes -> C1..C4
    m = -2.5 * np.log10(np.clip(F, 1e-300, None))
    return np.stack([m[..., 2] - m[..., 3], m[..., 3] - m[..., 4], m[..., 1] - m[..., 2], m[..., 0] - m[..., 2]], -1)


GL = [(0.3727, "e", 0.2), (0.4861, "e", 0.15), (0.4959, "e", 0.33), (0.5007, "e", 1.0), (0.6563, "r", 1.0), (0.9069, "e", 0.03),
      (0.9531, "e", 0.07), (1.0830, "e", 0.05), (1.2818, "r", 0.08)]
QL = [(0.1216, 1.0), (0.1549, 0.25), (0.1909, 0.15), (0.2798, 0.25), (0.4861, 0.5), (0.6563, 2.5), (1.2818, 0.5)]
zs = np.round(np.arange(0.05, 10.0001, 0.05), 2)
betas = np.arange(-3.0, 1.01, 0.25); Ds = (1.0, 1.5, 2.0, 3.0); Avs = (0, 0.5, 1, 2, 3, 4, 5)
Es = np.array([0, 100, 300, 1000, 2000, 3000.0]); rs = np.array([0.3, 0.8, 2.0])
alphas = np.arange(-1.5, 0.51, 0.25); Ls = np.array([0, 50, 100, 150, 300.0])
gal_par, gal_col, qso_par, qso_col = [], [], [], []
for z in zs:
    lr = w / (1 + z)
    igm = np.where((lr < 0.1216) & (z > 5), 0.0, 1.0)
    cont = []
    for beta, D, Av in itertools.product(betas, Ds, Avs):
        fnu = lr ** (beta + 2) * np.where(lr < 0.4, 1 / D, 1.0) * 10 ** (-0.4 * Av / 4.05 * calz(np.clip(lr, 0.12, 2.2))) * igm
        cont.append(fnu / w ** 2)
    cont = np.array(cont)                                    # (nc, nw) f_lambda
    Fc = band_cont(cont)                                      # (nc, 5)
    Le = np.zeros((len(cont), 5)); Lr = np.zeros((len(cont), 5))   # line band flux per unit E (and per unit r E)
    for l0, kind, frac in GL:
        lo = l0 * (1 + z)
        if 0.70 < lo < 2.10:
            fc = np.array([np.interp(lo, w, c) for c in cont])
            contrib = fc[:, None] * band_line(lo)[None, :] * frac * 1e-4 * (1 + z)
            (Le if kind == "e" else Lr)[:] += contrib
    for E, r in itertools.product(Es, rs):
        F = Fc + E * (Le + r * Lr)
        gal_col.append(colours(F)); gal_par.append(np.c_[np.full(len(F), z), np.array(list(itertools.product(betas, Ds, Avs))), np.full(len(F), E), np.full(len(F), r)])
    qc = np.array([(lr ** (-a)) * igm / w ** 2 for a in alphas]); Fq = band_cont(qc)
    Lq = np.zeros((len(qc), 5))
    for l0, frac in QL:
        lo = l0 * (1 + z)
        if 0.70 < lo < 2.10 and not (z > 5 and l0 < 0.1216):
            fc = np.array([np.interp(lo, w, c) for c in qc]); Lq += fc[:, None] * band_line(lo)[None, :] * frac * 1e-4 * (1 + z)
    for L in Ls:
        qso_col.append(colours(Fq + L * Lq)); qso_par.append(np.c_[np.full(len(qc), z), alphas, np.full(len(qc), L)])
G, GP = np.concatenate(gal_col), np.concatenate(gal_par); Q, QP = np.concatenate(qso_col), np.concatenate(qso_par)
OFF = R["a4_offsets"]  # data = synthetic + offset (A4, measured on M dwarfs), exactly as pf_type.py treats the T templates
dC = np.array([OFF["F129-F158"], OFF["F158-F184"], OFF["F106-F129"], OFF["F087-F106"] + OFF["F106-F129"]])
G = G + dC; Q = Q + dC
print(f"A4 offsets added to every model colour (C1..C4): {dC.round(4).tolist()}")
np.savez_compressed("pf/contam_sed_grid.npz", G=G, GP=GP, Q=Q, QP=QP)  # colours include the A4 offsets


def box(C, use4=True):
    ok = (C[:, 0] <= R["c129_158_max"]) & (C[:, 1] <= R["c158_184_max"]) & (C[:, 2] >= R["c106_129_min"])
    return ok & (C[:, 3] >= R["c087_129_min"]) if use4 else ok


for lab, C, P, names in (("galaxies", G, GP, "z beta D4000 A_V E[OIII] r_Ha"), ("quasars", Q, QP, "z alpha_nu EW_Lya")):
    p4, p3 = box(C), box(C, False) & ~box(C)
    print(f"{lab}: {len(C)} models ({names})")
    print(f"  pass C1-C4: {int(p4.sum())}" + (f"; z {P[p4, 0].min():.2f}-{P[p4, 0].max():.2f}" if p4.any() else ""))
    if lab == "galaxies" and p4.any():
        for E in Es:
            s = p4 & (P[:, 4] == E)
            if s.any():
                print(f"    E[OIII] {E:6.0f} A: {int(s.sum())} models; min D4000 {P[s, 2].min():.1f}, min A_V {P[s, 3].min():.1f}; "
                      f"F106-F129 of passing models {C[s, 2].min():.2f}-{C[s, 2].max():.2f}")
    print(f"  pass C1-C3 but not C4: {int(p3.sum())}" + (f"; z {P[p3, 0].min():.2f}-{P[p3, 0].max():.2f}" if p3.any() else ""))

# (2) per-candidate best chi2 over the grids vs the T-template chi2 (pf_type.py)
Cn = pd.read_csv(sys.argv[3]); B = pd.read_csv(sys.argv[4])
e = (B.set_index(["name", "filter"]).err / B.set_index(["name", "filter"]).flux * 1.0857)
print("\nper candidate: best chi2 (4 colours) for T templates (pf_type) / galaxy grid / quasar grid; best galaxy parameters")
rows = []
for r in Cn.itertuples():
    obs = np.array([r.c129_158, r.c158_184, r.c106_129, r.c087_129])
    sg = np.array([np.hypot(e[(r.name, "f129")], e[(r.name, "f158")]), np.hypot(e[(r.name, "f158")], e[(r.name, "f184")]),
                   np.hypot(e.get((r.name, "f106"), 0.1), e[(r.name, "f129")]), np.hypot(e.get((r.name, "f087"), 0.1), e[(r.name, "f129")])])
    sg = np.hypot(sg, 0.05)
    best = {}
    for lab, C in (("gal", G), ("qso", Q)):
        chi = ((C[:, :3] - obs[:3]) / sg[:3]) ** 2
        chi = chi.sum(1)
        if r.c087_129_kind == "measured":
            chi += ((C[:, 3] - obs[3]) / sg[3]) ** 2
        elif r.c087_129_kind == "lower limit":
            chi += np.where(C[:, 3] < obs[3], ((obs[3] - C[:, 3]) / 0.1) ** 2, 0)
        i = int(np.argmin(chi)); best[lab] = (chi[i], i)
    gp = GP[best["gal"][1]]; qp = QP[best["qso"][1]]
    rows.append(dict(tier=r.tier, name=r.name, chi2_T=round(r.chi2, 1), chi2_gal=round(best["gal"][0], 1), chi2_qso=round(best["qso"][0], 1),
                     gal_z=gp[0], gal_beta=gp[1], gal_D4000=gp[2], gal_Av=gp[3], gal_EW_OIII=gp[4], gal_Ha_ratio=gp[5], qso_z=qp[0]))
O = pd.DataFrame(rows); pd.set_option("display.width", 220)
print(O.to_string(index=False))
for t in ("A", "B", "C"):
    x = O[O.tier == t]
    print(f"tier {t} best galaxies: z {x.gal_z.min():.2f}-{x.gal_z.max():.2f}; EW([OIII]) {x.gal_EW_OIII.min():.0f}-{x.gal_EW_OIII.max():.0f} A; "
          f"D4000 {x.gal_D4000.min():.1f}-{x.gal_D4000.max():.1f} (= 3.0, the grid maximum, for {int((x.gal_D4000 == 3).sum())} of {len(x)}); "
          f"A_V {x.gal_Av.min():.1f}-{x.gal_Av.max():.1f}")
for t in ("A", "B", "C"):
    x = O[O.tier == t]
    print(f"tier {t}: galaxy chi2 - T chi2: median {np.median(x.chi2_gal - x.chi2_T):+.1f}, min {np.min(x.chi2_gal - x.chi2_T):+.1f}; "
          f"quasar: median {np.median(x.chi2_qso - x.chi2_T):+.1f}, min {np.min(x.chi2_qso - x.chi2_T):+.1f}")
O.to_csv("pf/contam_sed_fit.csv", index=False)
