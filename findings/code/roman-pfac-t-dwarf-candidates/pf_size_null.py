"""Size null for the survivors with the right comparison sample (advisor review 2026-12-11): the fraction of sources
that pass the stage-1 QUALITY cuts Q2-Q5 (any colour) whose median F158 r50 lies in the stellar window 0.115-0.135",
per 0.5-mag F158 bin, summed over the candidates' bins = the number expected in the window if the candidates were
drawn like quality-passing sources of their magnitude. Reuses pf_select.py's Q2-Q5 code.
Second null (added 2026-12-11 while drafting the entry): the same with the comparison sources restricted to r50 <= 0.17",
because stage 2 removed every stage-1 source above it, so the faint candidates are compact by construction of the
outcome; this is the fairer null at F158 >= 24, where Q4 has no upper bound.
Usage: python -I pf_size_null.py pf/sources.parquet pf/merged12 pf/calib.json pf/rule.json pf/size_survivors.csv"""
import sys
cand = sys.argv[5]
sys.argv = [sys.argv[0]] + sys.argv[1:5] + ["-", "-"]
src = open("tools/pf_select.py", encoding="utf-8").read().split("\nflow = [")[0]
exec(compile(src, "pf_select_head", "exec"))
from scipy.stats import poisson
Qs = S[q2 & q3 & q4 & q5 & np.isfinite(S.r50_158)]
Z = pd.read_csv(cand)
W = (0.115, 0.135)
exp, rows = 0.0, []
for lo in sorted(set(np.floor(Z.m_f158 * 2) / 2)):
    x = Qs[(Qs.m_f158 >= lo) & (Qs.m_f158 < lo + 0.5)].r50_158
    f = float(((x >= W[0]) & (x < W[1])).mean())
    k = int(((Z.m_f158 >= lo) & (Z.m_f158 < lo + 0.5)).sum())
    exp += k * f
    rows.append(f"  F158 {lo:.1f}-{lo + 0.5:.1f}: {len(x):6d} Q2-Q5 sources, {f:.3f} in window; candidates {k}, in window "
                f"{int(((Z.m_f158 >= lo) & (Z.m_f158 < lo + 0.5) & Z.in_ridge).sum())}")
print("\n".join(rows))
n = int(Z.in_ridge.sum())
print(f"candidates in the window: {n} of {len(Z)}; expected if drawn like Q2-Q5 sources of the same F158: {exp:.1f} "
      f"(Poisson P(>= {n}) = {poisson.sf(n - 1, exp):.1e})")
for lo, hi in ((0, 25), (25, 30)):
    zz = Z[(Z.m_f158 >= lo) & (Z.m_f158 < hi)]
    e = sum(float(((Qs[(Qs.m_f158 >= b) & (Qs.m_f158 < b + 0.5)].r50_158.between(W[0], W[1], inclusive="left")).mean()))
            for b in np.floor(zz.m_f158 * 2) / 2)
    print(f"  F158 {lo}-{hi}: {int(zz.in_ridge.sum())} of {len(zz)} in the window, {e:.1f} expected")


def pb_tail(ps, k):
    """P(>= k successes) for independent Bernoulli trials with probabilities ps, by exact convolution (Poisson-binomial).
    Added 2026-12-11 (advisor review): the Poisson tail is conservative for a bounded count with large probabilities."""
    d = np.array([1.0])
    for p in ps:
        d = np.convolve(d, [1 - p, p])
    return float(d[k:].sum())


def exact_rows(Qref, label):
    frac = {}
    for b in sorted(set(np.floor(Z.m_f158 * 2) / 2)):
        x = Qref[(Qref.m_f158 >= b) & (Qref.m_f158 < b + 0.5)].r50_158
        frac[b] = float(((x >= W[0]) & (x < W[1])).mean())
    out = []
    for nm_, lo, hi in (("all 26", 0, 30), ("F158 0-25", 0, 25), ("F158 25-30", 25, 30)):
        zz = Z[(Z.m_f158 >= lo) & (Z.m_f158 < hi)]
        ps = [frac[b] for b in np.floor(zz.m_f158 * 2) / 2]
        k = int(zz.in_ridge.sum())
        out.append(f"{nm_} P(>= {k} of {len(zz)}) = {pb_tail(ps, k):.1e}")
    print(f"exact (Poisson-binomial) tails, {label}: " + "; ".join(out))


exact_rows(Qs, "all Q2-Q5 sources")
Qc = Qs[Qs.r50_158 <= 0.17]
exact_rows(Qc, "Q2-Q5 sources with r50 <= 0.17\"")
print("\nconditioned null: comparison sources restricted to r50 <= 0.17\" (stage 2 removed every stage-1 source above it)")
exp_c = 0.0
for lo in sorted(set(np.floor(Z.m_f158 * 2) / 2)):
    x = Qc[(Qc.m_f158 >= lo) & (Qc.m_f158 < lo + 0.5)].r50_158
    f = float(((x >= W[0]) & (x < W[1])).mean())
    k = int(((Z.m_f158 >= lo) & (Z.m_f158 < lo + 0.5)).sum())
    exp_c += k * f
    print(f"  F158 {lo:.1f}-{lo + 0.5:.1f}: {len(x):6d} Q2-Q5 sources with r50 <= 0.17\", {f:.3f} in window; candidates {k}")
print(f"conditioned: candidates in the window: {n} of {len(Z)}; expected {exp_c:.1f} (Poisson P(>= {n}) = {poisson.sf(n - 1, exp_c):.1e})")
for lo, hi in ((0, 25), (25, 30)):
    zz = Z[(Z.m_f158 >= lo) & (Z.m_f158 < hi)]
    e = sum(float(((Qc[(Qc.m_f158 >= b) & (Qc.m_f158 < b + 0.5)].r50_158.between(W[0], W[1], inclusive="left")).mean()))
            for b in np.floor(zz.m_f158 * 2) / 2)
    k_in = int(zz.in_ridge.sum())
    print(f"  conditioned F158 {lo}-{hi}: {k_in} of {len(zz)} in the window, {e:.1f} expected (Poisson P(>= {k_in}) = {poisson.sf(k_in - 1, e):.1e})")
