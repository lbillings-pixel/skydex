"""Alias test recalibrated at each star's own frequencies (A4, after red team r1; exploratory).
The statistic dlnL (followup.dl: gain of f over 432 - f, summed over the star's frequencies) depends on frequency, so the planted sets of followup.py
(4-30 /d away) do not calibrate it. Here, per sector, the star's frequencies are fitted and removed; the same amplitudes are planted back with random
phases either at the fitted frequencies (kind f) or at 432 minus them (kind alias), 20 sets of each. Decided only if the star's value lies in the range
of one kind and not of the other (the rule of A3).
usage: alias2.py <lc_dir> <stars.json> <s_targets.json> <tics comma-separated> <out.json>"""
import json, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import search, followup as fu  # noqa: E402,E401

N_SETS = 20


def star(job):
    t, fs, secs, lc = job; L = []
    for s in secs:
        tt, y = search.load(Path(lc) / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"); a, b, _ = search.clean(tt, y); L.append((a - a.mean(), b - b.mean()))
    W = []
    for a, b in L:
        fb = [fu.peak([(a, b)], f)[0] for f in fs]; B = fu.design(a, fb); c = np.linalg.lstsq(B, b, rcond=None)[0]
        W.append((a, b - B @ c, [float(np.hypot(c[2 * i], c[2 * i + 1])) for i in range(len(fs))], fb))
    rng = np.random.default_rng(t); r = dict(f=fs, sectors=secs, dlnL=round(fu.dl(L, fs), 1), removed_only=round(fu.dl([(a, q) for a, q, _, _ in W], fs), 1))
    for kind in ("f", "alias"):
        v = []
        for _ in range(N_SETS):
            M = [(a, q + sum(A[i] * np.sin(2 * np.pi * ((432 - fb[i]) if kind == "alias" else fb[i]) * a + rng.uniform(0, 2 * np.pi)) for i in range(len(fs)))) for a, q, A, fb in W]
            v.append(round(fu.dl(M, fs), 1))
        r["planted_" + kind] = sorted(v)
    x = r["dlnL"]; inf = min(r["planted_f"]) <= x <= max(r["planted_f"]); ina = min(r["planted_alias"]) <= x <= max(r["planted_alias"])
    r["verdict"] = "f" if inf and not ina else "432-f" if ina and not inf else "undecided"
    return t, r


if __name__ == "__main__":
    S = json.load(open(sys.argv[2])); U = {r["tic"]: [s[0] for s in r["sectors"]] for r in json.load(open(sys.argv[3])) if r["n"]}; out = {}
    jobs = [(int(k), S[k][2], U[int(k)], sys.argv[1]) for k in sys.argv[4].split(",")]
    with ProcessPoolExecutor(len(jobs)) as ex:
        for t, r in ex.map(star, jobs):
            out[str(t)] = r; print(t, r["f"], "real", r["dlnL"], "removed", r["removed_only"], "f", r["planted_f"][0], r["planted_f"][-1], "alias", r["planted_alias"][0], r["planted_alias"][-1], "->", r["verdict"], flush=True)
    json.dump(out, open(sys.argv[5], "w"), indent=0)
