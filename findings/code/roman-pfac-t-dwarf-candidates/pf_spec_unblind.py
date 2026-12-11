"""ONE-TIME UNBLINDING of 261p72x41y66_311's prism spectrum (pf/PLAN.md amendments S1-S9; procedure in S9).
(0) the tools must match pf/spec311/frozen_code/SHA256SUMS; inputs are hashed and printed;
(1) blind list = the other 25 final candidates (asserted); 311's 8 final tiles refitted -> pf/spec311/unblind;
(2) par of every tile must equal pf/spec311/tiles_frozen (blinded, same code) exactly, else STOP;
(3) extraction (pf_spec_extract), classification (pf_spec_classify) with the pre-registered per-roll S/N 1084 13.2,
    1088 7.0 and delta chi^2 threshold 25 (both hard-coded); detection condition (S8); contamination test (S9: synthetic
    F129, F158 / catalogue in 0.75-1.40 per roll; best-fit reduced chi^2 <= 4.0); reported: F106 ratios, Burgasser
    indices, self-check (edge offset meaningless for a T dwarf; centroid), box/profile ratio, single-roll fits.
Usage: python -I pf_spec_unblind.py   (from _work/roman-survey)"""
import sys, os, glob, json, hashlib, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

TARGET = "261p72x41y66_311"
SNR = {"1084": 13.2, "1088": 7.0}
DCHI = 25.0
BLANK_CHI0 = {"1084": (24, 90), "1088": (13, 193)}
FLUX_LIM = (0.75, 1.40)
REDCHI_MAX = 4.0
OUT = "pf/spec311/unblind"
FROZEN = "pf/spec311/tiles_frozen"
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()


def run_tile(args):
    spec, blind = args
    import pf_spec_fm as F
    lines = []
    F.process(TARGET, OUT, spec, blind, log=lambda *a: lines.append(" ".join(str(x) for x in a)))
    return "\n".join(lines)


def synth(C, det, band):  # identical to pf_spec_controls.synth
    A = det.bandA[band]; wl = det.wl
    m = A > 0.02 * A.max()
    lo, hi = wl[m].min(), wl[m].max()
    ok = np.isfinite(C.f.values); lam = C.lam.values
    grid = np.linspace(lo, hi, 400); a = np.interp(grid, wl, A)
    cov = np.interp(grid, lam, ok.astype(float), left=0, right=0) > 0.5
    if (a * cov / grid).sum() < 0.9 * (a / grid).sum(): return np.nan
    f = np.interp(grid, lam[ok], C.f.values[ok])
    return float((f * a / grid * cov).sum() / (a / grid * cov).sum())


def main():
    log = open(os.path.join("pf/spec311", "unblind_dryrun_log.txt" if os.environ.get("UNBLIND_DRYRUN") else "unblind_log.txt"), "w")
    def P(*a):
        s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()
    # (0) code and inputs
    bad = []
    for line in open("pf/spec311/frozen_code/SHA256SUMS"):
        h, f = line.split(); f = f.lstrip("*")
        if sha(os.path.join("tools", f)) != h: bad.append(f)
    if bad: P("STOP: tools differ from the frozen code:", bad); return
    P("code: tools match frozen_code/SHA256SUMS; pf_spec_unblind.py sha256", sha(os.path.abspath(__file__)))
    specs = [l.strip() for l in open("pf/spec311/specs8.txt") if l.strip()]
    inputs = ["pf/spec311/specs8.txt", "pf/candidates_final.csv", "pf/PLAN.md"] + sorted(set(s.split(":")[2] for s in specs)) + sorted(glob.glob("pf/spec311/fm_p*_widths.csv"))
    for f in inputs: P("input", f, sha(f))
    dry = os.environ.get("UNBLIND_DRYRUN")  # code test of steps (3) on an injection folder; no 311 pixel is read
    global OUT
    if dry:
        OUT = dry; P("DRY RUN on", dry)
        use = [json.load(open(f))["exp"] for f in sorted(glob.glob(f"{OUT}/*_tile.json"))]
        return post(use, P)
    # (1) blind list
    C = pd.read_csv("pf/candidates_final.csv")
    blind = [n for n in C.name if n != TARGET]
    assert len(blind) == 25 and TARGET not in blind and len(C) == 26
    P(f"blind list: {len(blind)} candidates (311 not among them)")
    os.makedirs(OUT, exist_ok=True)
    with Pool(8) as pool:
        logs = pool.map(run_tile, [(s, blind) for s in specs])
    for l in logs: P(l)
    import pf_spec_fm as F, pf_spec_extract as X, pf_spec_classify as K
    # (2) par identity
    use = []
    for s in specs:
        exp = os.path.basename(s.split(":")[0])[:-4]
        A = json.load(open(f"{OUT}/{exp}_tile.json")); B = json.load(open(f"{FROZEN}/{exp}_tile.json"))
        Z = np.load(f"{OUT}/{exp}_tile.npz")
        assert not (Z["blinded"] & Z["tmask"]).any(), "311's strip is blinded"
        keys = ("dx", "dt", "dk", "sig", "s", "chi2_red", "bg")
        diff = {k: (A["par"][k], B["par"][k]) for k in keys if A["par"][k] != B["par"][k]}
        if diff: P("STOP: par differs from the blinded run:", exp, diff); return
        if not A["tile_pass"]: P("STOP: tile fails:", exp, A["fail_reasons"]); return
        use.append(exp)
    P("par of all 8 tiles identical to the blinded run; all pass")
    post(use, P)


def post(use, P):
    import pf_spec_fm as F, pf_spec_extract as X, pf_spec_classify as K
    # (3) extraction
    res, tot = X.run(OUT, f"{OUT}/spec311", use=use, log=P)
    rolls = {rl: v["comb"] for rl, v in res.items()}
    R = K.fit(rolls, DCHI, SNR)
    for sc, v in R["scopes"].items():
        P(f"  {sc}: best {v['best']} (red chi2 {v['red_chi2']:.2f}); best T {v['best_T']} range {v['T_range']}; best non-T {v['best_nonT']} "
          f"(best M/L {v['best_std_nonT']}); dchi2(nonT - T) {v['dchi_nonT_minus_T']:+.1f}; bins {v['npts']}")
    decision = R["decision"]
    P(f"classifier decision (frozen rule, threshold {DCHI}, rolls required {R['rolls_required']}): {decision}")
    # detection condition
    chi0 = {}
    for rl, Cb in rolls.items():
        c = Cb[(Cb.lam >= 950) & (Cb.lam <= 1750) & np.isfinite(Cb.f) & (Cb.sig > 0)]
        chi0[rl] = (float(((c.f / c.sig) ** 2).sum()), len(c))
    P("zero-flux chi2 / bins:", {k: (round(a, 1), n) for k, (a, n) in chi0.items()}, "blank ranges:", BLANK_CHI0)
    if all(BLANK_CHI0[rl][0] <= chi0[rl][0] <= BLANK_CHI0[rl][1] for rl in chi0):
        decision = "not detected"
    # contamination test
    S = pd.read_parquet("pf/sources.parquet", columns=["cell", "sid"] + [f"f_{b}" for b in F.BANDS])
    cell, sid = TARGET.rsplit("_", 1); cat = S[(S.cell == cell) & (S.sid == int(sid))].iloc[0]
    flux = {}
    for rl, v in res.items():
        sca = int(v["per_exp"][0].exp.iloc[0].split("_wfi")[1][:2]); det = F.Detector(sca)
        for b in ("f106", "f129", "f158"):
            flux[(rl, b)] = synth(v["comb"], det, b) / float(cat[f"f_{b}"])
    P("synthetic / catalogue flux:", {f"{rl} {b}": round(x, 3) for (rl, b), x in flux.items()})
    flux_bad = [k for k, x in flux.items() if k[1] in ("f129", "f158") and not (FLUX_LIM[0] <= x <= FLUX_LIM[1])]
    red = R["scopes"]["all"]["red_chi2"]
    if decision == "T" and (flux_bad or red > REDCHI_MAX):
        P(f"contamination test FAILS: flux outside {FLUX_LIM}: {flux_bad}; red chi2 {red:.2f} (max {REDCHI_MAX})")
        decision = "inconclusive (contaminated)"
    else:
        P(f"contamination test: flux outside limits {flux_bad or 'none'}; red chi2 {red:.2f} (max {REDCHI_MAX})")
    # reported only: self-check, box/profile, indices
    for exp in use:
        sc = json.load(open(f"{OUT}/{exp}_tile.json")).get("self_check")
        P(f"  self-check {exp}: {sc} (edge offset not meaningful for a T dwarf)")
    for rl, v in res.items():
        D = pd.concat(v["per_exp"]); m = (D.lam > 950) & (D.lam < 1750) & np.isfinite(D.f) & np.isfinite(D.fbox)
        P(f"  roll {rl}: median box/profile flux ratio 950-1750 nm {np.median(D.fbox[m] / D.f[m]):.3f}; S/N at 1250 (measured with 311 unblinded) {v['snr']:.1f}")
    for rl, Cb in rolls.items():
        c = Cb[np.isfinite(Cb.f)]
        P(f"  roll {rl} Burgasser indices (f_lambda):", {k: round(x, 3) for k, x in K.indices(c.lam.values, c.f.values / c.lam.values ** 2).items()})
    # plot
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(9, 7))
    bT, bN = R["scopes"]["all"]["best_T"], R["scopes"]["all"]["best_nonT"]
    for ax, (rl, Cb) in zip(axs, sorted(rolls.items())):
        c = Cb[(Cb.lam >= 850) & (Cb.lam <= 1800)]
        ax.errorbar(c.lam, c.f, c.sig, fmt="k.", ms=3, lw=0.5, label=f"311 roll {rl}")
        ax.plot(c.lam, c.pred, "c-", lw=0.8, label="catalogue SED")
        T = K.templates(c.lam.values)
        fit = (c.lam >= 950) & (c.lam <= 1750) & np.isfinite(c.f)
        for n, col in ((bT, "r"), (bN, "b")):
            t = T[n]; ok = fit & np.isfinite(t); w = 1 / c.sig[ok] ** 2
            a = (w * c.f[ok] * t[ok]).sum() / (w * t[ok] ** 2).sum()
            ax.plot(c.lam, a * t, col + "-", lw=1, label=n)
        ax.axvspan(950, 1750, color="y", alpha=0.07); ax.legend(fontsize=7); ax.set_ylabel("f_nu (nJy)")
    axs[-1].set_xlabel("wavelength (nm)")
    fig.suptitle(f"{TARGET}: decision {decision}", fontsize=10)
    plt.tight_layout(); plt.savefig(f"{OUT}/spec311.png", dpi=90)
    json.dump(dict(decision=decision, classifier=R, chi2_zero=chi0, flux_ratios={f"{a} {b}": x for (a, b), x in flux.items()}),
              open(f"{OUT}/result.json", "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
    P("FINAL DECISION:", decision)


if __name__ == "__main__":
    main()
