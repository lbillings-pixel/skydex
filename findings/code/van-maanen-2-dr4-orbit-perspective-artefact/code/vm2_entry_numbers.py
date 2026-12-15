"""Numbers for the van Maanen 2 entry: the DR4 acceleration compared with the perspective acceleration that the
invalid RVS velocity would produce, plus the RVS per-transit spread. Stdlib only; inputs are the attached files."""
import csv
import json
import math
import sys

d = sys.argv[1] if len(sys.argv) > 1 else "."
row = next(csv.DictReader(open(f"{d}/vm2_dr4_nss_multiple_orbits.csv", encoding="utf-8")))
rvs = [r for r in csv.DictReader(open(f"{d}/all_source_rvs_vm2_eggr199.csv", encoding="utf-8"))
       if r["source_id"] == "2552928187080872832"][0]
f = float
plx, pmra, pmdec = f(row["parallax"]), f(row["pmra"]), f(row["pmdec"])
ax, ay = f(row["acceleration_ra"]), f(row["acceleration_dec"])
vr = f(rvs["radial_velocity_single"])
mu = math.hypot(pmra, pmdec)
k = vr * (plx / 1000 / 206264.806) / 4.74047  # v_r / d in 1/yr
persp = 2 * k * mu  # magnitude of the perspective acceleration, mas/yr^2 (directed against the proper motion)
acc = math.hypot(ax, ay)
along = (ax * pmra + ay * pmdec) / mu
ang = math.degrees(math.acos(along / acc))
out = dict(mu_mas_yr=round(mu, 1), parallax_mas=round(plx, 2), rvs_single=round(vr, 1),
           rvs_single_err=round(f(rvs["radial_velocity_single_error"]), 1),
           rvs_valid=rvs["radial_velocity_single_is_valid"], rvs_invalid_reason=rvs["rv_invalid_reason"],
           rvs_transits=int(f(rvs["rv_nb_transits"])), rvs_min=round(f(rvs["rv_min"])), rvs_max=round(f(rvs["rv_max"])),
           rvs_std=round(f(rvs["rv_std_dev"])), rv_used=row["rv_used"],
           persp_acc_at_rvs=round(persp, 2), dr4_acc=round(acc, 2), dr4_acc_along_pm=round(along, 2),
           dr4_acc_angle_from_pm_deg=round(ang, 1), dr4_period_d=round(f(row["period"]), 3),
           dr4_a0_mas=round(f(row["semi_major_axis"]), 3), dr4_a0_err=round(f(row["semi_major_axis_error"]), 3),
           dr4_significance=round(f(row["significance"]), 2))
print(json.dumps(out, indent=1))
