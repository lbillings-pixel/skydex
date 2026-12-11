"""Where the strong lines of the galaxy models that pass the colour box fall (added 2026-12-11 while drafting the entry, to
check the page's mechanism sentence against the grid). Reads pf/contam_sed_grid.npz (colours include the A4 offsets, as
pf_contam_sed.py writes them) and the Roman filter curves. For each redshift among the passing models it reports, for
[OII]3727, Hbeta, [OIII]5007, Halpha and [SIII]9069, the band whose transmission relative to its own peak is largest at
the observed wavelength, or "none" when no band reaches half its peak there. Then it groups redshifts with the same
[OIII] and Halpha bands.
Usage: python -I pf_contam_lines.py pf/dl_splat pf/rule.json pf/contam_sed_grid.npz"""
import gzip, json, os, sys
import numpy as np

d, R = sys.argv[1], json.load(open(sys.argv[2]))
Z = np.load(sys.argv[3])
G, GP = Z["G"], Z["GP"]  # GP columns: z, beta, D4000, A_V, E[OIII], r_Ha (pf_contam_sed.py)
BANDS = ["F087", "F106", "F129", "F158", "F184"]
w = np.linspace(0.70, 2.10, 2801)
T = {}
for b in BANDS:
    a = np.loadtxt(gzip.open(os.path.join(d, f"Roman-WFI_{b}.txt.gz"), "rt"), comments="#")
    t = np.interp(w, a[:, 0], a[:, 1], left=0, right=0)
    T[b] = t / t.max()


def band_at(lam):
    rel = {b: float(np.interp(lam, w, T[b])) for b in BANDS}
    b = max(rel, key=rel.get)
    return b if rel[b] >= 0.5 else "none"


ok = (G[:, 0] <= R["c129_158_max"]) & (G[:, 1] <= R["c158_184_max"]) & (G[:, 2] >= R["c106_129_min"]) & (G[:, 3] >= R["c087_129_min"])
zs = np.round(GP[ok, 0], 2)
print(f"galaxy models passing C1-C4: {int(ok.sum())}; z {zs.min():.2f}-{zs.max():.2f}")
LINES = [("[OII]3727", 0.3727), ("Hbeta", 0.4861), ("[OIII]5007", 0.5007), ("Halpha", 0.6563), ("[SIII]9069", 0.9069)]
groups = []
for z in np.unique(zs):
    n = int((zs == z).sum())
    where = {nm: band_at(l * (1 + z)) for nm, l in LINES}
    print(f"  z {z:.2f} ({n:4d} models): " + "; ".join(f"{nm} {l * (1 + z):.3f} um -> {where[nm]}" for nm, l in LINES))
    key = (where["[OIII]5007"], where["Halpha"])
    if groups and groups[-1][0] == key:
        groups[-1][2] = z; groups[-1][3] += n
    else:
        groups.append([key, z, z, n])
print("grouped by the bands holding [OIII]5007 and Halpha:")
for (o3, ha), z0, z1, n in groups:
    print(f"  z {z0:.2f}-{z1:.2f}: {n} models; [OIII] in {o3}, Halpha in {ha}")
