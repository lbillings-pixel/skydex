"""Stage-1 stars (prereg 'Positive controls'): PC1 = targets with a DR4 Orbital/OrbitalAlternative/AstroSpectroSB1
solution, 30 < P < 3000 d, significance > 20. PC2 = targets in gaiadr4.nearest_stars_dynamics with model_type 'acc' and
accel_tan_snr > 5. Comparison quantity fixed here, before any statistic: the table's accel_ra/accel_dec (mas/yr^2) vs our
curvature-fit acceleration terms (sin -> RA*, cos -> Dec in dr4epoch.design5); persp_accel_* also saved and reported.
Writes data/stage1.csv, data/nsd_acc.csv."""
import pandas as pd

from taphelp import q

T = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"})
ids = list(T.source_id)
rows = []
for i in range(0, len(ids), 400):
    s = ",".join(str(x) for x in ids[i:i + 400])
    rows += q("SELECT source_id, model_type, accel_ra, accel_ra_error, accel_dec, accel_dec_error, accel_tan_snr, "
              "persp_accel_ra, persp_accel_dec, jerk_ra, jerk_dec, chi2_dr4, astrometric_jitter "
              f"FROM gaiadr4.nearest_stars_dynamics WHERE source_id IN ({s})")
N = pd.DataFrame(rows)
N.to_csv("data/nsd_all_models.csv", index=False)
N = N.astype({"source_id": "int64"})
for c in N.columns[2:]:
    N[c] = pd.to_numeric(N[c], errors="coerce")
acc = N[(N.model_type == "acc") & (N.accel_tan_snr > 5)]
acc.to_csv("data/nsd_acc.csv", index=False)
T["pc2"] = T.source_id.isin(acc.source_id)
T["in_nsd"] = T.source_id.isin(N.source_id)
S1 = T[T.pc1 | T.pc2]
S1.to_csv("data/stage1.csv", index=False)
T.to_csv("data/targets.csv", index=False)
print("targets in nearest_stars_dynamics:", int(T.in_nsd.sum()), "| PC1:", int(T.pc1.sum()), "| PC2:", int(T.pc2.sum()),
      "| stage 1 stars:", len(S1))
