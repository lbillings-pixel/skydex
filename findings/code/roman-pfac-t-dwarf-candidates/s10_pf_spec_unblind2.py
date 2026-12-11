"""ONE-TIME UNBLINDING of one candidate's prism spectrum under pf/PLAN.md amendment S10 (procedure of S9, generalised from
pf_spec_unblind.py, which stays 311's record and must not be rerun).
Config (JSON, written and hashed BEFORE unblinding): target, specs (final exposure list), frozen_tiles (blinded tiles from the
frozen code), out, snr {roll: pre-registered step-3 S/N}, dchi, blank_chi0 {roll: [lo, hi]}, flux_lim [lo, hi], redchi_max,
frozen_code (folder with SHA256SUMS), widths (glob for PF_WIDTHS).
(0) tools must match <frozen_code>/SHA256SUMS; config and inputs are hashed and printed;
(1) blind list = the other 25 final candidates (asserted); the target's tiles refitted -> <out>;
(2) par of every tile must equal <frozen_tiles> exactly (the target strip is masked from every fit), else STOP; failing tiles are
    left out exactly as in the blinded run (their tile_pass must agree);
(3) extraction; ROLL COVERAGE (S10): a roll with < 75% finite bins in 950-1750 nm is reported but left out of the decision;
    classification with the pre-registered per-roll S/N and threshold; "T" needs >= 1 counted roll with S/N >= 5 (S10);
    detection condition (S8, the candidate's own blank ranges); contamination test (S9 / S10 limits); reported: F106 ratios,
    Burgasser indices, self-check, box/profile ratio, single-roll fits.
Usage: python -I pf_spec_unblind2.py <config.json>   (from _work/roman-survey)"""
import sys, os, glob, json, hashlib, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
CFG_PATH = sys.argv[1] if __name__ == "__main__" and len(sys.argv) > 1 else None  # importable (synth) without a config
CFG = json.load(open(CFG_PATH)) if CFG_PATH else None
if CFG:
    os.environ["PF_WIDTHS"] = CFG["widths"]; os.environ["PF_REFIT158"] = "1"


def run_tile(args):
    spec, blind, target, out, widths = args
    os.environ["PF_WIDTHS"] = widths; os.environ["PF_REFIT158"] = "1"  # set in the worker, not inherited
    import pf_spec_fm as F
    lines = []
    F.process(target, out, spec, blind, log=lambda *a: lines.append(" ".join(str(x) for x in a)))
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
    target, out = CFG["target"], CFG["out"]
    tag = target.rsplit("_", 1)[1]
    dry = os.environ.get("UNBLIND_DRYRUN")  # code test of step (3) on an injection folder; no candidate pixel is read
    logdir = os.path.dirname(out.rstrip("/"))
    kind = "dryrun" if dry else ("freeze" if os.environ.get("UNBLIND_FREEZE") else "")
    log = open(os.path.join(logdir, f"unblind{tag}_{kind}_log.txt" if kind else f"unblind{tag}_log.txt"), "w")
    def P(*a):
        s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()
    bad = []
    for line in open(os.path.join(CFG["frozen_code"], "SHA256SUMS")):
        h, f = line.split(); f = f.lstrip("*")
        if sha(os.path.join("tools", f)) != h: bad.append(f)
    if bad: P("STOP: tools differ from the frozen code:", bad); return
    P("code: tools match", CFG["frozen_code"], "SHA256SUMS; pf_spec_unblind2.py sha256", sha(os.path.abspath(__file__)))
    P("config", CFG_PATH, sha(CFG_PATH), json.dumps(CFG))
    specs = [l.strip() for l in open(CFG["specs"]) if l.strip()]
    inputs = [CFG["specs"], "pf/candidates_final.csv", "pf/PLAN.md"] + sorted(set(s.split(":")[2] for s in specs)) + sorted(glob.glob(CFG["widths"]))
    for f in inputs: P("input", f, sha(f))
    if dry:
        P("DRY RUN on", dry)
        use = [json.load(open(f))["exp"] for f in sorted(glob.glob(f"{dry}/*_tile.json")) if json.load(open(f))["tile_pass"]]
        return post(target, dry, use, P, tag)
    C = pd.read_csv("pf/candidates_final.csv")
    freeze = os.environ.get("UNBLIND_FREEZE")  # make the blinded reference tiles with the frozen code through this same path
    if freeze:
        blind, out = list(C.name), CFG["frozen_tiles"]
        assert len(blind) == 26 and target in blind
        P(f"FREEZE RUN: all 26 candidates blinded -> {out}")
    else:
        blind = [n for n in C.name if n != target]
        assert len(blind) == 25 and target not in blind and len(C) == 26
        P(f"blind list: {len(blind)} candidates ({tag} not among them)")
    os.makedirs(out, exist_ok=True)
    with Pool(8) as pool:
        logs = pool.map(run_tile, [(s, blind, target, out, CFG["widths"]) for s in specs])
    for l in logs: P(l)
    ref = CFG["blinded_tiles"] if freeze else CFG["frozen_tiles"]  # freeze: compare with the development run; unblind: with the frozen run
    use = []
    for s in specs:
        exp = os.path.basename(s.split(":")[0])[:-4]
        A = json.load(open(f"{out}/{exp}_tile.json")); B = json.load(open(f"{ref}/{exp}_tile.json"))
        Z = np.load(f"{out}/{exp}_tile.npz")
        if not freeze: assert not (Z["blinded"] & Z["tmask"]).any(), "target strip is blinded"
        keys = ("dx", "dt", "dk", "sig", "s", "chi2_red", "bg")
        diff = {k: (A["par"][k], B["par"][k]) for k in keys if A["par"][k] != B["par"][k]}
        if diff: P("STOP: par differs from the blinded run:", exp, diff); return
        if A["tile_pass"] != B["tile_pass"]: P("STOP: tile_pass differs from the blinded run:", exp); return
        if A["tile_pass"]: use.append(exp)
        else: P("  tile left out (as in the blinded run):", exp, A["fail_reasons"])
    P(f"par of all {len(specs)} tiles identical to {ref}; used {len(use)}")
    if freeze:
        import pf_spec_extract as X
        res, _ = X.run(out, f"{out}/snr{tag}", use=use, log=P)
        for rl, v in res.items():
            ok = abs(v["snr"] - float(CFG["snr"][rl])) <= 0.1
            P(f"  step-3 S/N roll {rl}: {v['snr']:.2f} vs pre-registered {CFG['snr'][rl]} -> {'reproduced' if ok else 'STOP: differs'}")
        return
    post(target, out, use, P, tag)


def post(target, out, use, P, tag):
    import pf_spec_fm as F, pf_spec_extract as X, pf_spec_classify as K
    SNR = {k: float(v) for k, v in CFG["snr"].items()}
    DCHI = float(CFG["dchi"]); FLUX_LIM = tuple(CFG["flux_lim"]); REDCHI_MAX = float(CFG["redchi_max"])
    BLANK_CHI0 = {k: tuple(v) for k, v in CFG["blank_chi0"].items()}
    res, tot = X.run(out, f"{out}/spec{tag}", use=use, log=P)
    rolls_all = {rl: v["comb"] for rl, v in res.items()}
    rolls = {}
    for rl, Cb in rolls_all.items():  # S10 roll coverage
        c = Cb[(Cb.lam >= 950) & (Cb.lam <= 1750)]
        frac = float(np.isfinite(c.f).mean()) if len(c) else 0.0
        P(f"  roll {rl}: {frac:.2f} of the 950-1750 nm bins finite -> {'counted' if frac >= 0.75 else 'NOT counted (S10 roll coverage)'}")
        if frac >= 0.75: rolls[rl] = Cb
    snr_used = {rl: SNR.get(rl, 0.0) for rl in rolls}
    R = K.fit(rolls, DCHI, snr_used)
    for sc, v in R["scopes"].items():
        P(f"  {sc}: best {v['best']} (red chi2 {v['red_chi2']:.2f}); best T {v['best_T']} range {v['T_range']}; best non-T {v['best_nonT']} "
          f"(best M/L {v['best_std_nonT']}); dchi2(nonT - T) {v['dchi_nonT_minus_T']:+.1f}; bins {v['npts']}")
    decision = R["decision"]
    P(f"classifier decision (threshold {DCHI}, rolls counted {sorted(rolls)}, rolls required {R['rolls_required']}): {decision}")
    if decision == "T" and not any(s >= 5 for s in snr_used.values()):
        decision = "inconclusive (no roll at S/N 5)"; P("S10: no counted roll has S/N >= 5 ->", decision)
    chi0 = {}
    for rl, Cb in rolls_all.items():
        c = Cb[(Cb.lam >= 950) & (Cb.lam <= 1750) & np.isfinite(Cb.f) & (Cb.sig > 0)]
        chi0[rl] = (float(((c.f / c.sig) ** 2).sum()), len(c))
    P("zero-flux chi2 / bins:", {k: (round(a, 1), n) for k, (a, n) in chi0.items()}, "blank ranges:", BLANK_CHI0)
    if all(BLANK_CHI0[rl][0] <= chi0[rl][0] <= BLANK_CHI0[rl][1] for rl in chi0 if rl in BLANK_CHI0):
        decision = "not detected"
    S = pd.read_parquet("pf/sources.parquet", columns=["cell", "sid"] + [f"f_{b}" for b in F.BANDS])
    cell, sid = target.rsplit("_", 1); cat = S[(S.cell == cell) & (S.sid == int(sid))].iloc[0]
    flux = {}
    for rl, v in res.items():
        sca = int(v["per_exp"][0].exp.iloc[0].split("_wfi")[1][:2]); det = F.Detector(sca)
        for b in ("f106", "f129", "f158"):
            flux[(rl, b)] = synth(v["comb"], det, b) / float(cat[f"f_{b}"])
    P("synthetic / catalogue flux:", {f"{rl} {b}": round(x, 3) for (rl, b), x in flux.items()})
    flux_bad = [k for k, x in flux.items() if k[0] in rolls and k[1] in ("f129", "f158") and not (FLUX_LIM[0] <= x <= FLUX_LIM[1])]
    red = R["scopes"]["all"]["red_chi2"]
    if decision == "T" and (flux_bad or red > REDCHI_MAX):
        P(f"contamination test FAILS: flux outside {FLUX_LIM}: {flux_bad}; red chi2 {red:.2f} (max {REDCHI_MAX})")
        decision = "inconclusive (contaminated)"
    else:
        P(f"contamination test: flux outside limits {flux_bad or 'none'}; red chi2 {red:.2f} (max {REDCHI_MAX})")
    for exp in use:
        sc = json.load(open(f"{out}/{exp}_tile.json")).get("self_check")
        P(f"  self-check {exp}: {sc} (edge offset not meaningful for a T dwarf)")
    for rl, v in res.items():
        D = pd.concat(v["per_exp"]); m = (D.lam > 950) & (D.lam < 1750) & np.isfinite(D.f) & np.isfinite(D.fbox)
        P(f"  roll {rl}: median box/profile flux ratio 950-1750 nm {np.median(D.fbox[m] / D.f[m]):.3f}; S/N at 1250 (measured unblinded) {v['snr']:.1f}")
    for rl, Cb in rolls_all.items():
        c = Cb[np.isfinite(Cb.f)]
        P(f"  roll {rl} Burgasser indices (f_lambda):", {k: round(x, 3) for k, x in K.indices(c.lam.values, c.f.values / c.lam.values ** 2).items()})
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(rolls_all), 1, figsize=(9, 3.5 * len(rolls_all)), squeeze=False)
    bT, bN = R["scopes"]["all"]["best_T"], R["scopes"]["all"]["best_nonT"]
    for ax, (rl, Cb) in zip(axs[:, 0], sorted(rolls_all.items())):
        c = Cb[(Cb.lam >= 850) & (Cb.lam <= 1800)]
        ax.errorbar(c.lam, c.f, c.sig, fmt="k.", ms=3, lw=0.5, label=f"{tag} roll {rl}")
        ax.plot(c.lam, c.pred, "c-", lw=0.8, label="catalogue SED")
        T = K.templates(c.lam.values)
        fit = (c.lam >= 950) & (c.lam <= 1750) & np.isfinite(c.f)
        for n, col in ((bT, "r"), (bN, "b")):
            t = T[n]; ok = fit & np.isfinite(t); w = 1 / c.sig[ok] ** 2
            a = (w * c.f[ok] * t[ok]).sum() / (w * t[ok] ** 2).sum()
            ax.plot(c.lam, a * t, col + "-", lw=1, label=n)
        ax.axvspan(950, 1750, color="y", alpha=0.07); ax.legend(fontsize=7); ax.set_ylabel("f_nu (nJy)")
    axs[-1, 0].set_xlabel("wavelength (nm)")
    fig.suptitle(f"{target}: decision {decision}", fontsize=10)
    plt.tight_layout(); plt.savefig(f"{out}/spec{tag}.png", dpi=90)
    json.dump(dict(decision=decision, classifier=R, chi2_zero=chi0, flux_ratios={f"{a} {b}": x for (a, b), x in flux.items()}, rolls_counted=sorted(rolls)),
              open(f"{out}/result.json", "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
    P("FINAL DECISION:", decision)


if __name__ == "__main__":
    main()
