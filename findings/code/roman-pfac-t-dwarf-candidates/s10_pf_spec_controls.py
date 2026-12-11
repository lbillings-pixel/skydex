"""Controls (i), (iv) and the ripple check on the pseudo-targets (pf/PLAN.md amendment S5).
Per pseudo-target folder (pf_spec_fm.py outputs): tiles that fail the tile check are left out (as for the candidate);
pf_spec_extract.run -> per-roll combined spectra; (i) synthetic F106/F129/F158 = photon-weighted mean f_nu over the band
(Roman effective-area curve of the tile's SCA; band must be >= 90% covered by finite bins) vs the catalogue flux;
(iv) pf_spec_classify.fit for F129 21-23 (rolls' own S/N passed for the per-roll requirement); ripple for F129 <= 20:
per exposure, row ratio box/profile, minus its 51-row running median, rms over rows (ratio rows with profile S/N >= 10).
Usage: python -I pf_spec_controls.py <pseudo.csv> <pseudo dir> <out prefix>"""
import sys, os, glob, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy.ndimage import median_filter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pf_spec_fm as F, pf_spec_extract as X, pf_spec_classify as K

P_ = pd.read_csv(sys.argv[1]); pdir, out = sys.argv[2], sys.argv[3]
S = pd.read_parquet("pf/sources.parquet", columns=["cell", "sid"] + [f"f_{b}" for b in F.BANDS])
S["name"] = S.cell + "_" + S.sid.astype(str); S = S.set_index("name")
class _Dets(dict):  # amendment S10: any SCA (was 11, 14, 15, 17 only)
    def __missing__(self, sca):
        self[sca] = F.Detector(sca); return self[sca]
DET = _Dets()
IV_MAX = float(os.environ.get("PF_IV_MAX", "23"))  # (iv) F129 range 21..IV_MAX (S10: 24 for 515/764)


def synth(C, det, band):
    A = det.bandA[band]; wl = det.wl
    m = A > 0.02 * A.max()
    lo, hi = wl[m].min(), wl[m].max()
    ok = np.isfinite(C.f.values)
    lam = C.lam.values
    grid = np.linspace(lo, hi, 400); a = np.interp(grid, wl, A)
    cov = np.interp(grid, lam, ok.astype(float), left=0, right=0) > 0.5
    if (a * cov / grid).sum() < 0.9 * (a / grid).sum(): return np.nan
    f = np.interp(grid, lam[ok], C.f.values[ok])
    return float((f * a / grid * cov).sum() / (a / grid * cov).sum())


rows, cls, rip, selfc = [], [], [], []
for r in P_.itertuples():
    d = os.path.join(pdir, r.name)
    tj = sorted(glob.glob(os.path.join(d, "*_tile.json")))
    use = []
    for f in tj:
        J = json.load(open(f))
        ok_, _ = F.tile_pass(J["par"], J["star_check"])  # recomputed (S6), not read from the json
        if ok_:
            use.append(J["exp"])
            sc_ = J.get("self_check") or {}
            selfc.append(dict(name=r.name, F129=r.F129, roll=J["exp"][2:6], exp=J["exp"], dt_edge=sc_.get("dt_edge", np.nan), dx_med=sc_.get("dx_med", np.nan)))
    if not use: continue
    try:
        res, tot = X.run(d, os.path.join(d, "ext"), use=use, log=lambda *a: None)
    except Exception as e:
        print(r.name, "extract failed:", e); continue
    for rl, v in res.items():
        sca = int(v["per_exp"][0].exp.iloc[0].split("_wfi")[1][:2])
        for b in ("f106", "f129", "f158"):
            sy = synth(v["comb"], DET[sca], b)
            rows.append(dict(name=r.name, F129=r.F129, roll=rl, band=b, synth=sy, cat=float(S.loc[r.name, f"f_{b}"]), ratio=sy / float(S.loc[r.name, f"f_{b}"]),
                             snr=v["snr"], n_exp=v["n_exp"]))
    if 21 <= r.F129 <= IV_MAX:
        R = K.fit({rl: v["comb"] for rl, v in res.items()}, 25.0, {rl: v["snr"] for rl, v in res.items()})
        a = R["scopes"]["all"]
        cls.append(dict(name=r.name, F129=r.F129, F106_F129=r.F106_F129, decision=R["decision"], best=a["best"], best_T=a["best_T"],
                        best_nonT=a["best_nonT"], dchi=a["dchi_nonT_minus_T"], red_chi2=a["red_chi2"],
                        snr_1084=res.get("1084", {}).get("snr", np.nan), snr_1088=res.get("1088", {}).get("snr", np.nan)))
    if r.F129 <= 20:
        for rl, v in res.items():
            for D in v["per_exp"]:
                D = D.sort_values("lam")
                ok = np.isfinite(D.f) & np.isfinite(D.fbox) & (D.f / np.sqrt(D["var"]) >= 10)
                if ok.sum() < 60: continue
                q = (D.fbox / D.f).values[ok]
                q = q - median_filter(q, 51, mode="nearest")
                rip.append(dict(name=r.name, F129=r.F129, exp=D.exp.iloc[0], rms=float(np.std(q)), n=int(ok.sum())))
Rr = pd.DataFrame(rows); Cc = pd.DataFrame(cls); Rp = pd.DataFrame(rip)
Rr.to_csv(out + "_synth.csv", index=False); Cc.to_csv(out + "_classify.csv", index=False); Rp.to_csv(out + "_ripple.csv", index=False)
print("(i) synthetic / catalogue flux, per roll and band (objects with a finite ratio):")
for (rl, b), g in Rr.groupby(["roll", "band"]):
    g = g[np.isfinite(g.ratio)]
    print(f"  roll {rl} {b}: n {len(g)}, median {g.ratio.median():.3f}, 16-84% {g.ratio.quantile(.16):.2f}-{g.ratio.quantile(.84):.2f}"
          f"  -> {'PASS' if (len(g) >= 10 and 0.9 <= g.ratio.median() <= 1.1) else 'FAIL'}")
print(f"(iv) classifier on {len(Cc)} pseudo-targets F129 21-{IV_MAX:g}: " + ", ".join(f"{k} {v}" for k, v in Cc.decision.value_counts().items()))
if len(Cc): print(Cc.sort_values("dchi", ascending=False).head(10).round(2).to_string(index=False))
Sc = pd.DataFrame(selfc); Sc.to_csv(out + "_selfcheck.csv", index=False)
print("(vi) self-check of pseudo-targets F129 <= 21 on passing tiles:")
for rl, g in Sc[Sc.F129 <= 21].groupby("roll"):
    adt, adx = g.dt_edge.abs(), g.dx_med.abs()
    fr = float((adt > 1.5).sum()) / max(int(adt.notna().sum()), 1)
    ok = adt.median() <= 0.75 and adx.median() <= 0.5 and fr <= 0.2
    print(f"  roll {rl}: {len(g)} tiles ({int(adt.notna().sum())} with an edge), median |dt_edge| {adt.median():.2f}, median |dx| {adx.median():.2f}, "
          f"frac |dt|>1.5 {fr:.2f} -> {'PASS' if ok else 'FAIL'}")
print(f"tiles used: {len(Sc)} (pseudo-targets with >= 1 passing tile: {Sc.name.nunique()})")
if len(Rp): print(f"ripple (box/profile, high-pass): median rms {Rp.rms.median():.3f} over {len(Rp)} exposure-spectra; 90th pct {Rp.rms.quantile(.9):.3f}")
