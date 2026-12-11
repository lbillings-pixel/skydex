"""Phase B geometry for Dataset K (PID 1083, CAR-916.1/2/3), observed from Roman itself.

- Roman's heliocentric ICRF state at every exposure mid-time (JPL Horizons, -211).
- Field coordinates: ecliptic (J2000 mean ecliptic, the frame used throughout), galactic; solar elongation.
- Neptune: heliocentric ecliptic longitude, the L5 point (lambda_N - 60 deg) and how far the field's line of
  sight is from it at Neptune's distance; Pluto's separation from the field.
- Apparent rates and directions, seen from Roman, for bodies on the line of sight at a range of
  heliocentric distances: the circular ecliptic orbit, a Monte Carlo over plausible orbits for each
  population, and the bound-orbit envelope (any direction, |v| < v_escape).
- Track curvature: the largest offset of the true apparent track (Roman's real positions at all 120
  exposures, object integrated under solar gravity) from the best straight line, per distance.

Usage: python -I geometry.py <mast_exposures.ecsv> <outdir>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import BarycentricMeanEcliptic, SkyCoord
from astropy.table import Table
from astropy.time import Time
import astropy.units as u

from romankit import horizons

FIELD = SkyCoord(303.122787 * u.deg, -19.925675 * u.deg)   # visits_K.csv wfi_cen_ra/dec
GM = 2.959122082855911e-4                                  # au^3 / day^2
EPS = np.radians(84381.406 / 3600)                         # J2000 obliquity (IAU 2006)
ECL_POLE = np.array([0.0, -np.sin(EPS), np.cos(EPS)])      # ecliptic north pole in ICRF
AS_H = 206264.806 / 24.0                                   # rad/day -> arcsec/hour
RNG = np.random.default_rng(1083)

# population: heliocentric distances (au), eccentricity max, inclination max (deg)
POPS = [
    ("inner main belt", [2.2, 2.5], 0.2, 15),
    ("outer main belt", [2.8, 3.2], 0.2, 20),
    ("Hilda", [4.0], 0.3, 15),
    ("Jupiter Trojan", [5.2], 0.15, 35),
    ("Centaur", [10.0, 20.0], 0.5, 35),
    ("Neptune Trojan", [30.1], 0.1, 35),
    ("plutino / hot classical", [35.0, 40.0, 45.0], 0.3, 35),
    ("cold classical", [42.0, 44.0, 46.0], 0.1, 5),
    ("scattered / detached", [60.0, 100.0, 200.0], 0.7, 40),
]


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def east_north(c):
    a, d = c.ra.rad, c.dec.rad
    e = np.array([-np.sin(a), np.cos(a), 0.0])
    n = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return e, n


def ecl_lonlat(v):
    """ICRF vector -> J2000 mean-ecliptic longitude, latitude (deg)."""
    x = v[..., 0]
    y = np.cos(EPS) * v[..., 1] + np.sin(EPS) * v[..., 2]
    z = -np.sin(EPS) * v[..., 1] + np.cos(EPS) * v[..., 2]
    return np.degrees(np.arctan2(y, x)) % 360, np.degrees(np.arcsin(z / np.linalg.norm(v, axis=-1)))


def los_point(R, u_los, r):
    """Point at heliocentric distance r on the ray R + D u (D > 0)."""
    b = R @ u_los
    D = -b + np.sqrt(b * b - (R @ R - r * r))
    return R + D * u_los, D


def orbit_velocities(P, n, e_max, i_max_deg, prograde=True):
    """Heliocentric velocities at position P for n random orbits: e ~ U(0, e_max), i ~ U(0, i_max) (sin-weighted),
    both orbital planes containing P with that inclination to the ecliptic, a such that r lies in [q, Q],
    radial direction random in sign."""
    r = np.linalg.norm(P)
    rh = P / r
    out = []
    while len(out) < n:
        e = RNG.uniform(0, e_max)
        i = np.radians(i_max_deg) * np.sqrt(RNG.uniform())  # ~ sin i weighting for small i
        a = RNG.uniform(r / (1 + e), r / (1 - e)) if e > 0 else r
        # normal h with h.rh = 0 and h.pole = cos i: h = alpha*pole_perp + beta*w, w = rh x pole_perp
        pole_perp = unit(ECL_POLE - (ECL_POLE @ rh) * rh)
        cos_ang = np.cos(i) / np.sqrt(1 - (ECL_POLE @ rh) ** 2) if abs(ECL_POLE @ rh) < 1 else 1.0
        if abs(cos_ang) > 1:
            continue
        w = np.cross(rh, pole_perp)
        h = cos_ang * pole_perp + RNG.choice([-1, 1]) * np.sqrt(1 - cos_ang ** 2) * w
        if not prograde:
            h = -h
        t_hat = np.cross(h, rh)
        hmag = np.sqrt(GM * a * (1 - e * e))
        vt = hmag / r
        v2 = GM * (2 / r - 1 / a)
        vr2 = v2 - vt * vt
        if vr2 < -1e-12:
            continue
        vr = RNG.choice([-1, 1]) * np.sqrt(max(vr2, 0))
        out.append(vr * rh + vt * t_hat)
    return np.array(out)


def apparent_rate(P, V, R, VR, c):
    """Rate (arcsec/h), PA (deg E of N), and dRA*cosDec, dDec rates seen from Roman at R, VR."""
    d = P - R
    D = np.linalg.norm(d, axis=-1, keepdims=True)
    uu = d / D
    w = V - VR
    wt = w - np.sum(w * uu, axis=-1, keepdims=True) * uu
    rate = wt / D * AS_H
    e, n = east_north(c)
    re, rn = rate @ e, rate @ n
    return np.hypot(re, rn), np.degrees(np.arctan2(re, rn)) % 360, re, rn


def propagate(P, V, dt_days, step=0.01):
    """Positions at offsets dt_days (sorted, >= 0) under solar gravity (RK4)."""
    out = []
    t, x, v = 0.0, P.copy(), V.copy()
    for T in dt_days:
        while t < T - 1e-12:
            h = min(step, T - t)
            def acc(y):
                return -GM * y / np.linalg.norm(y) ** 3
            k1v, k1x = acc(x), v
            k2v, k2x = acc(x + 0.5 * h * k1x), v + 0.5 * h * k1v
            k3v, k3x = acc(x + 0.5 * h * k2x), v + 0.5 * h * k2v
            k4v, k4x = acc(x + h * k3x), v + h * k3v
            x = x + h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
            v = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
            t += h
        out.append(x.copy())
    return np.array(out)


def main():
    src, outdir = sys.argv[1], Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    t = Table.read(src).to_pandas()
    t["exp"] = t["fileSetName"].str[:25]
    ex = t.groupby("exp").agg(start=("exposure_start_time", "first"), end=("exposure_end_time", "first"),
                              filt=("optical_element", "first"), nres=("exposure_nresultants", "first"),
                              ma=("ma_table_name", "first"), texp=("exposure_time", "first"), ndet=("fileSetName", "size")).reset_index()
    ex["t0"] = Time(list(ex["start"].astype(str)), scale="utc")
    ex["t1"] = Time(list(ex["end"].astype(str)), scale="utc")
    ex = ex.sort_values("start").reset_index(drop=True)
    mid = Time([(a.jd + b.jd) / 2 for a, b in zip(ex["t0"], ex["t1"])], format="jd", scale="utc")
    ex["mid_utc"] = mid.isot
    ex["mid_jd"] = mid.jd
    ex["visit"] = ex["exp"].str[:20]
    ex["iexp"] = np.arange(len(ex))
    ex["t_h"] = (mid.jd - mid.jd[0]) * 24

    # Roman heliocentric ICRF state (au, au/day) at each mid-time (UT)
    st = np.array(horizons.vectors("-211", list(mid.jd), center="@10", units="AU-D", ttype="UT"))
    R_all, VR_all = st[:, :3], st[:, 3:]
    for k, c in enumerate("xyz"):
        ex[f"roman_{c}_au"] = R_all[:, k]
        ex[f"roman_v{c}_au_d"] = VR_all[:, k]
    ex.drop(columns=["t0", "t1"]).to_csv(outdir / "exposures_K.csv", index=False)

    jref = len(ex) // 2
    R, VR = R_all[jref], VR_all[jref]
    u_los = np.array(FIELD.cartesian.xyz)
    res = {"n_exposures": int(len(ex)), "first_start_utc": str(ex["start"].iloc[0]), "last_end_utc": str(ex["end"].iloc[-1]),
           "ref_time_utc": ex["mid_utc"].iloc[jref]}
    per_visit = ex.groupby("visit").agg(filt=("filt", "first"), n=("exp", "size"), start=("start", "first"), end=("end", "last"),
                                        texp=("texp", "first"), nres=("nres", "first"), ma=("ma", "first"), ndet=("ndet", "min"))
    per_visit["span_h"] = [(Time(str(e)).jd - Time(str(s)).jd) * 24 for s, e in zip(per_visit["start"], per_visit["end"])]
    per_visit["exposure_sum_h"] = per_visit["n"] * per_visit["texp"] / 3600
    res["visits"] = json.loads(per_visit.reset_index().to_json(orient="records"))
    gaps = np.diff(ex["mid_jd"].to_numpy()) * 86400
    res["cadence_s_median"] = float(np.median(gaps))
    res["largest_gaps_min"] = sorted((gaps / 60).round(1).tolist())[-3:]

    ecl = FIELD.transform_to(BarycentricMeanEcliptic(equinox="J2000"))
    res["field"] = {"ra": FIELD.ra.deg, "dec": FIELD.dec.deg, "ecl_lon_J2000": ecl.lon.deg, "ecl_lat_J2000": ecl.lat.deg,
                    "gal_l": FIELD.galactic.l.deg, "gal_b": FIELD.galactic.b.deg}
    sun_dir = unit(-R)
    res["field"]["solar_elongation_deg"] = float(np.degrees(np.arccos(sun_dir @ u_los)))
    res["roman"] = {"r_helio_au": float(np.linalg.norm(R)), "ecl_lon_of_roman_helio": float(ecl_lonlat(R)[0]),
                    "sun_ecl_lon_from_roman": float(ecl_lonlat(-R)[0])}

    # Planets: heliocentric ecliptic positions; sky positions from Roman
    jd = float(ex["mid_jd"].iloc[jref])
    planets = {}
    for name, cmd in (("Neptune", "899"), ("Pluto", "999")):
        v = np.array(horizons.vectors(cmd, [jd], center="@10", units="AU-D", ttype="UT")[0])
        row = horizons.observer(cmd, [jd], quantities="1,3,19,20,23")[0]
        ra, dec = float(row[3]), float(row[4])
        c = SkyCoord(ra * u.deg, dec * u.deg)
        lon, lat = ecl_lonlat(v[:3])
        planets[name] = {"helio_ecl_lon": float(lon), "helio_ecl_lat": float(lat), "r_au": float(np.linalg.norm(v[:3])),
                         "ra_from_roman": ra, "dec_from_roman": dec, "sep_from_field_deg": float(c.separation(FIELD).deg),
                         "pos_au": v[:3].tolist(), "vel_au_d": v[3:].tolist()}
    N = planets["Neptune"]
    rN = N["r_au"]
    lamL5 = (N["helio_ecl_lon"] - 60) % 360
    P30, D30 = los_point(R, u_los, rN)
    lon30, lat30 = ecl_lonlat(P30)
    # sky direction of the geometric L5 point (in Neptune's orbit plane approx: ecliptic, at r_N)
    L5 = rN * np.array([np.cos(np.radians(lamL5)), np.sin(np.radians(lamL5)), 0.0])
    L5_icrf = np.array([L5[0], np.cos(EPS) * L5[1] - np.sin(EPS) * L5[2], np.sin(EPS) * L5[1] + np.cos(EPS) * L5[2]])
    dL5 = L5_icrf - R
    cL5 = SkyCoord(*dL5, representation_type="cartesian").represent_as("unitspherical")
    cL5 = SkyCoord(cL5.lon, cL5.lat)
    res["neptune_L5"] = {"neptune_helio_ecl_lon": N["helio_ecl_lon"], "L5_helio_ecl_lon": lamL5,
                         "los_helio_lon_at_rN": float(lon30), "los_helio_lat_at_rN": float(lat30),
                         "los_minus_L5_helio_lon_deg": float(((lon30 - lamL5 + 180) % 360) - 180),
                         "L5_point_ra_dec_from_roman": [cL5.ra.deg, cL5.dec.deg],
                         "L5_point_sep_from_field_deg": float(cL5.separation(FIELD).deg), "D_at_rN_au": float(D30)}
    # L5 in Neptune's own orbital plane: rotate Neptune's heliocentric position by -60 deg about h = r x v
    rN_vec, vN_vec = np.array(N["pos_au"]), np.array(N["vel_au_d"])
    k = unit(np.cross(rN_vec, vN_vec))
    th = np.radians(-60.0)
    L5p = rN_vec * np.cos(th) + np.cross(k, rN_vec) * np.sin(th) + k * (k @ rN_vec) * (1 - np.cos(th))
    lonp, latp = ecl_lonlat(L5p)
    cp = SkyCoord(*(L5p - R), representation_type="cartesian").represent_as("unitspherical")
    cp = SkyCoord(cp.lon, cp.lat)
    P_rN, _ = los_point(R, u_los, float(np.linalg.norm(L5p)))
    helio_sep = float(np.degrees(np.arccos(np.clip(unit(P_rN) @ unit(L5p), -1, 1))))
    res["neptune_L5"]["inplane_L5_helio_ecl_lon_lat"] = [float(lonp), float(latp)]
    res["neptune_L5"]["inplane_L5_ra_dec_from_roman"] = [cp.ra.deg, cp.dec.deg]
    res["neptune_L5"]["inplane_L5_sep_from_field_deg"] = float(cp.separation(FIELD).deg)
    res["neptune_L5"]["inplane_L5_helio_angle_to_los_point_deg"] = helio_sep
    res["planets"] = planets

    # Rates: circular ecliptic prograde orbit, MC over population, bound envelope
    rows = []
    for pop, rs, emax, imax in POPS:
        for r in rs:
            P, D = los_point(R, u_los, r)
            vc = np.sqrt(GM / r)
            # circular orbit in the ecliptic, prograde
            t_hat = unit(np.cross(ECL_POLE, P))
            Vc = vc * t_hat
            rc, pac, rec, rnc = apparent_rate(P, Vc, R, VR, FIELD)
            V = orbit_velocities(P, 3000, emax, imax)
            rr, pa, _, _ = apparent_rate(np.repeat(P[None], len(V), 0), V, R, VR, FIELD)
            # stationary object (parallax only) and bound envelope
            r0, pa0, _, _ = apparent_rate(P, np.zeros(3), R, VR, FIELD)
            vesc = np.sqrt(2 * GM / r)
            dirs = unit(RNG.normal(size=(20000, 3)))
            Vb = dirs * vesc * RNG.uniform(size=(20000, 1)) ** (1 / 3)
            rb, pab, _, _ = apparent_rate(np.repeat(P[None], len(Vb), 0), Vb, R, VR, FIELD)
            # curvature of the circular-orbit track over all exposures
            dts = ex["mid_jd"].to_numpy() - ex["mid_jd"].iloc[0]
            P0 = P - Vc * (ex["mid_jd"].iloc[jref] - ex["mid_jd"].iloc[0])  # approx. start position
            Ps = propagate(P0, Vc, dts)
            dvec = Ps - R_all
            uu = unit(dvec)
            e_, n_ = east_north(FIELD)
            xe = np.degrees(uu @ e_) * 3600  # gnomonic-ish offsets (arcsec), adequate for < 1 deg
            yn = np.degrees(uu @ n_) * 3600
            tt = dts * 24
            res_lin = []
            for arr in (xe, yn):
                p = np.polyfit(tt, arr, 1)
                res_lin.append(arr - np.polyval(p, tt))
            curv = float(np.max(np.hypot(*res_lin)))
            per_block = []
            for v in ex["visit"].unique():
                m = (ex["visit"] == v).to_numpy()
                rl = []
                for arr in (xe, yn):
                    p = np.polyfit(tt[m], arr[m], 1)
                    rl.append(arr[m] - np.polyval(p, tt[m]))
                per_block.append(float(np.max(np.hypot(*rl))))
            rows.append({"population": pop, "r_au": r, "Delta_au": float(D),
                         "circ_rate": float(rc), "circ_pa": float(pac), "circ_dra": float(rec), "circ_ddec": float(rnc),
                         "mc_rate_p05": float(np.percentile(rr, 5)), "mc_rate_p50": float(np.percentile(rr, 50)),
                         "mc_rate_p95": float(np.percentile(rr, 95)),
                         "mc_pa_p05": float(np.percentile((pa - pac + 180) % 360 - 180, 5) + pac),
                         "mc_pa_p95": float(np.percentile((pa - pac + 180) % 360 - 180, 95) + pac),
                         "parallax_only_rate": float(r0), "parallax_only_pa": float(pa0),
                         "bound_max_rate": float(rb.max()),
                         "motion_13p8h_arcsec": float(rc * (ex["t_h"].iloc[-1])),
                         "curvature_full_arc_arcsec": curv, "curvature_max_per_block_arcsec": max(per_block)})
    rt = pd.DataFrame(rows)
    rt.to_csv(outdir / "rates.csv", index=False, float_format="%.4f")
    res["rates"] = rows
    json.dump(res, open(outdir / "geometry.json", "w"), indent=1, default=str)
    with open(outdir / "geometry.txt", "w", encoding="utf-8") as fh:
        fh.write(per_visit.to_string() + "\n\n")
        for k in ("n_exposures", "first_start_utc", "last_end_utc", "ref_time_utc", "cadence_s_median", "largest_gaps_min"):
            fh.write(f"{k}: {res[k]}\n")
        fh.write(f"field: {json.dumps(res['field'])}\nroman: {json.dumps(res['roman'])}\n")
        fh.write(f"neptune_L5: {json.dumps(res['neptune_L5'])}\n")
        for k, v in planets.items():
            fh.write(f"{k}: " + json.dumps({a: b for a, b in v.items() if a not in ('pos_au', 'vel_au_d')}) + "\n")
        fh.write("\n" + rt.round(3).to_string() + "\n")
    print(open(outdir / "geometry.txt", encoding="utf-8").read())


if __name__ == "__main__":
    main()
