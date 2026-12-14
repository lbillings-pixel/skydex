"""Stage A selection with amendment A4 (docs/prereg.md): reference/second visit pairing, per-cell relative calibration
of the second visit, absolute check of the reference visits against 2MASS. Selection rules are RULES.json (unchanged).

Usage: python -I select_a4.py <analysis dir> <cats dir>/<pid> <2MASS tiles dir> <out dir>
Outputs in <out dir>: passes.csv, calib_cells.csv, pairs.parquet, stageA.csv, cutflow.json (as select.py, plus calib).
Refuses to run if RULES.json or CALIB.json differ from their committed sha256.
"""
import glob
import hashlib
import io
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

RULES_SHA256 = "0a81dbc1cca227592629f5cad19a11b9d07ccc0eb3a382cb48adfd5dae5e0937"
CALIB_SHA256 = "d36a339b9870e96933c483ea66a80592f0401de71c40f7ef76a6e2037a514623"
FLAGS = ["D1", "D2", "Q1", "Q2", "K1", "K2", "V1"]


def checked_json(path, sha):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    h = hashlib.sha256(raw).hexdigest()
    if h != sha:
        sys.exit(f"{path.name} sha256 {h} differs from the committed {sha}; refusing to run")
    return json.loads(raw)


def build_passes(index, C):
    by = defaultdict(lambda: defaultdict(list))
    for r in index:
        if r.get("rows", 0) == 0 or not r["coadd_info.time_mean"]:
            continue
        by[r["cell"]][r["filter"]].append((pd.Timestamp(r["coadd_info.time_mean"]), float(r["coadd_info.exposure_time"]), r["visit"]))
    rows, skipped = [], {}
    for cell, d in sorted(by.items()):
        rec = {"cell": cell}
        ok = True
        for f in ("f129", "f184", "f062"):
            v = sorted(d.get(f, []))
            if not v:
                rec[f"ref_{f}"] = rec[f"sec_{f}"] = None
                ok &= f == "f062"
                continue
            emin = min(x[1] for x in v)
            ref = [x for x in v if x[1] <= emin * (1 + C["exp_tol_frac"])][0]
            later = [x for x in v if x[0] > ref[0]]
            rec[f"ref_{f}"], rec[f"t_ref_{f}"], rec[f"exp_ref_{f}"] = ref[2], ref[0], ref[1]
            rec[f"sec_{f}"] = later[0][2] if later else None
            rec[f"t_sec_{f}"] = later[0][0] if later else None
            rec[f"exp_sec_{f}"] = later[0][1] if later else None
            if f != "f062" and not later:
                ok = False
        if ok:
            rows.append(rec)
        else:
            skipped[cell] = "no reference/second visit in F129 or F184"
    return pd.DataFrame(rows), skipped


def read(cdir, cell, visit, filt):
    if visit is None or (isinstance(visit, float) and np.isnan(visit)):
        return None
    t = pq.read_table(cdir / cell / f"{visit}_{filt}.parquet").to_pandas()
    if not len(t) or "ra_psf" not in t:
        return None
    t["ra_u"] = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
    t["dec_u"] = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
    return t[np.isfinite(t.ra_u) & np.isfinite(t.dec_u)].reset_index(drop=True)


def xy(t, ra0, dec0):
    return np.c_[(t.ra_u.values - ra0) * np.cos(np.radians(dec0)) * 3600.0, (t.dec_u.values - dec0) * 3600.0]


def mag(f, zp):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, zp - 2.5 * np.log10(f), np.nan)


def isolated(t, p, r=0.5):
    return np.array([len(x) for x in cKDTree(p).query_ball_point(p, r)]) == 1


def relcal(ref, sec, C, R, point_col):
    ra0, dec0 = float(ref.ra_u.median()), float(ref.dec_u.median())
    pr, ps = xy(ref, ra0, dec0), xy(sec, ra0, dec0)
    d, i = cKDTree(ps).query(pr, k=1)
    i = np.where(np.isfinite(d), i, 0)
    s2 = sec.iloc[i].reset_index(drop=True)
    good = (d <= C["relcal_match_arcsec"]) & isolated(ref, pr) & isolated(sec, ps)[i]
    good &= (ref.psf_flux / ref.psf_flux_err >= C["relcal_snr_min"]).values & (s2.psf_flux / s2.psf_flux_err >= C["relcal_snr_min"]).values
    good &= (ref.psf_flux > 0).values & (s2.psf_flux > 0).values
    if point_col:
        good &= ~ref.is_extended.astype(bool).values & ~s2.is_extended.astype(bool).values
    n = int(good.sum())
    if n < C["relcal_min_stars"]:
        return np.nan, n
    dm = mag(s2.psf_flux.values[good], R["ab_zeropoint_njy"]) - mag(ref.psf_flux.values[good], R["ab_zeropoint_njy"])
    return float(np.median(dm)), n


def load_tmass(tdir, C):
    frames = []
    for f in sorted(glob.glob(str(Path(tdir) / "tmass_*.tsv"))):
        txt = Path(f).read_text(encoding="utf-8", errors="replace")
        if "#INFO\trequest=" not in txt or "II/246" not in txt:
            continue
        rows = [l for l in txt.splitlines() if l and not l.startswith("#")]
        if len(rows) < 4:
            continue
        t = pd.read_csv(io.StringIO("\n".join([rows[0]] + rows[3:])), sep="\t", dtype=str)
        for c in ["RAJ2000", "DEJ2000", "Jmag", "Hmag"]:
            t[c] = pd.to_numeric(t[c], errors="coerce")
        frames.append(t)
    t = pd.concat(frames, ignore_index=True).drop_duplicates(["RAJ2000", "DEJ2000"])
    lo, hi = C["abs_tmass_J_range"]
    t = t[(t.Qflg.astype(str).str[:2] == "AA") & (t.Cflg.astype(str).str[:2] == "00") & t.Jmag.between(lo, hi)].reset_index(drop=True)
    ra, dec = np.radians(t.RAJ2000.values), np.radians(t.DEJ2000.values)
    return t, cKDTree(np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def tmass_offsets(ref129, ref184, tm, ttree, C, R):
    # amendment A5: only isolated (no F129 neighbour within 0.5 arcsec), point-like, S/N >= relcal_snr_min sources
    ra0_, dec0_ = float(ref129.ra_u.median()), float(ref129.dec_u.median())
    sel = isolated(ref129, xy(ref129, ra0_, dec0_)) & ~ref129.is_extended.astype(bool).values
    sel &= (ref129.psf_flux / ref129.psf_flux_err >= C["relcal_snr_min"]).values
    ref129 = ref129[sel].reset_index(drop=True)
    ra, dec = np.radians(ref129.ra_u.values), np.radians(ref129.dec_u.values)
    d, i = ttree.query(np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], k=1)
    d = np.degrees(d) * 3600
    m = d <= C["abs_tmass_match_arcsec"]
    if m.sum() < C["abs_min_matches"]:
        return np.nan, np.nan, int(m.sum())
    j = tm.Jmag.values[i[m]]
    off129 = float(np.nanmedian(mag(ref129.psf_flux.values[m], R["ab_zeropoint_njy"]) - j))
    ra0, dec0 = float(ref129.ra_u.median()), float(ref129.dec_u.median())
    d2, i2 = cKDTree(xy(ref184, ra0, dec0)).query(xy(ref129[m].reset_index(drop=True), ra0, dec0), k=1)
    ok = d2 <= R["match_f184_arcsec"]
    h = tm.Hmag.values[i[m]][ok]
    off184 = float(np.nanmedian(mag(ref184.psf_flux.values[i2[ok]], R["ab_zeropoint_njy"]) - h)) if ok.sum() >= C["abs_min_matches"] else np.nan
    return off129, off184, int(m.sum())


def one_pass(a, b, c, R):
    ra0, dec0 = float(a.ra_u.median()), float(a.dec_u.median())
    pa_, pb = xy(a, ra0, dec0), xy(b, ra0, dec0)
    ta, tb = cKDTree(pa_), cKDTree(pb)
    zp = R["ab_zeropoint_njy"]
    out = pd.DataFrame({"ra": a.ra_u, "dec": a.dec_u, "f129": a.psf_flux, "e129": a.psf_flux_err,
                        "ext129": a.is_extended.astype(bool), "flags129": a.psf_flags, "img129": a.image_flags})
    d184, i184 = tb.query(pa_, k=1)
    i184 = np.where(np.isfinite(d184), i184, 0)
    out["d184"] = d184
    out["f184"] = b.psf_flux.values[i184]
    out["e184"] = b.psf_flux_err.values[i184]
    out["flags184"] = b.psf_flags.values[i184]
    out["sn129"], out["sn184"] = out.f129 / out.e129, out.f184 / out.e184
    out["m129"], out["m184"] = mag(out.f129.values, zp), mag(out.f184.values, zp)
    out["c"] = out.m129 - out.m184
    with np.errstate(divide="ignore", invalid="ignore"):
        out["sig_c"] = 1.0857 * np.sqrt((out.e129 / out.f129) ** 2 + (out.e184 / out.f184) ** 2)
    rb = R["blend_radius_arcsec"]
    n129 = np.array([len(x) for x in ta.query_ball_point(pa_, rb)]) - 1
    n184 = np.array([len(x) for x in tb.query_ball_point(pa_, rb)]) - (d184 <= rb)
    out["nbr"] = n129 + n184
    out["D1"] = out.d184 <= R["match_f184_arcsec"]
    out["D2"] = (out.sn129 >= R["snr_f129_min"]) & (out.sn184 >= R["snr_f184_min"]) & (out.f129 > 0) & (out.f184 > 0)
    out["Q1"] = ~out.ext129
    out["Q2"] = out.nbr == 0
    out["K1"] = out.c < R["k1_c_max"]
    out["K2"] = (out.c + 2 * out.sig_c) < R["k2_c_plus_2sig_max"]
    out["m062"] = np.nan
    v1 = np.ones(len(out), bool)
    out["has062"] = c is not None
    if c is not None:
        d062, i062 = cKDTree(xy(c, ra0, dec0)).query(pa_, k=1)
        i062 = np.where(np.isfinite(d062), i062, 0)
        m062 = mag(c.psf_flux.values[i062], zp)
        near = d062 <= R["v1_f062_radius_arcsec"]
        out.loc[near, "m062"] = m062[near]
        v1 = ~(near & np.isfinite(m062) & ((m062 - out.m129.values) < R["v1_f062_minus_f129_min"]))
    out["V1"] = v1
    out["ok"] = out[FLAGS].all(axis=1)
    return out, ra0, dec0


def scaled(t, dm):
    t = t.copy()
    k = 10 ** (0.4 * dm)
    t["psf_flux"] *= k
    t["psf_flux_err"] *= k
    return t


def main():
    adir, cdir, tdir, odir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
    odir.mkdir(parents=True, exist_ok=True)
    R = checked_json(adir / "RULES.json", RULES_SHA256)
    C = checked_json(adir / "CALIB.json", CALIB_SHA256)
    index = [json.loads(x) for x in (cdir / "index.jsonl").read_text().splitlines()]
    passes, skipped = build_passes(index, C)
    passes.to_csv(odir / "passes.csv", index=False)
    tm, ttree = load_tmass(tdir, C)
    cal = []
    for _, r in passes.iterrows():
        a, a2 = read(cdir, r.cell, r.ref_f129, "f129"), read(cdir, r.cell, r.sec_f129, "f129")
        b, b2 = read(cdir, r.cell, r.ref_f184, "f184"), read(cdir, r.cell, r.sec_f184, "f184")
        rec = {"cell": r.cell}
        if a is None or a2 is None or b is None or b2 is None:
            rec["status"] = "missing catalogue"
            cal.append(rec)
            continue
        rec["dm129"], rec["n129"] = relcal(a, a2, C, R, True)
        rec["dm184"], rec["n184"] = relcal(b, b2, C, R, False)
        rec["abs129"], rec["abs184"], rec["n_tmass"] = tmass_offsets(a, b, tm, ttree, C, R)
        cal.append(rec)
    cal = pd.DataFrame(cal)
    med129, med184 = float(np.nanmedian(cal.abs129)), float(np.nanmedian(cal.abs184))
    dev = C["abs_max_dev_mag"]

    def status(x):
        if isinstance(x.get("status"), str):
            return x["status"]
        if not np.isfinite(x.dm129) or not np.isfinite(x.dm184):
            return "relcal: too few stars"
        if np.isfinite(x.abs129) and abs(x.abs129 - med129) > dev:
            return "abs F129 off"
        if np.isfinite(x.abs184) and abs(x.abs184 - med184) > dev:
            return "abs F184 off"
        return "ok" if (np.isfinite(x.abs129) and np.isfinite(x.abs184)) else "ok (abs unchecked)"
    cal["status"] = cal.apply(status, axis=1)
    cal["abs129_median_all"], cal["abs184_median_all"] = med129, med184
    cal.to_csv(odir / "calib_cells.csv", index=False)
    use = set(cal.cell[cal.status.str.startswith("ok")])
    cut = {"cells_with_passes": len(passes), "cells_skipped_no_visits": len(skipped),
           "calib_status": cal.status.value_counts().to_dict(), "abs129_median": med129, "abs184_median": med184,
           "cells_searched": 0, "f129_rows": 0, "sn_ok_pairs": 0}
    seq = {f"{p}_{k}": 0 for p in "AB" for k in ["D1", "D1D2", "D1D2Q1", "D1D2Q1Q2", "+K1", "+K2", "+V1"]}
    pair_tabs, cands = [], []
    cal_i = cal.set_index("cell")
    for _, r in passes.iterrows():
        if r.cell not in use:
            continue
        c062 = read(cdir, r.cell, r.ref_f062, "f062")
        A, ra0, dec0 = one_pass(read(cdir, r.cell, r.ref_f129, "f129"), read(cdir, r.cell, r.ref_f184, "f184"), c062, R)
        B, _, _ = one_pass(scaled(read(cdir, r.cell, r.sec_f129, "f129"), cal_i.loc[r.cell, "dm129"]),
                           scaled(read(cdir, r.cell, r.sec_f184, "f184"), cal_i.loc[r.cell, "dm184"]), c062, R)
        cut["cells_searched"] += 1
        cut["f129_rows"] += len(A) + len(B)
        for p, T in (("A", A), ("B", B)):
            m = T.D1.copy(); seq[f"{p}_D1"] += int(m.sum())
            m &= T.D2; seq[f"{p}_D1D2"] += int(m.sum())
            m &= T.Q1; seq[f"{p}_D1D2Q1"] += int(m.sum())
            m &= T.Q2; seq[f"{p}_D1D2Q1Q2"] += int(m.sum())
            for k in ("K1", "K2", "V1"):
                m &= T[k]; seq[f"{p}_+{k}"] += int(m.sum())
        As = A[A.sn129 >= R["snr_f129_min"]].reset_index(drop=True)
        Bs = B[B.sn129 >= R["snr_f129_min"]].reset_index(drop=True)
        if not len(As) or not len(Bs):
            continue
        cosd = np.cos(np.radians(dec0))
        d, i = cKDTree(np.c_[(Bs.ra.values - ra0) * cosd * 3600, (Bs.dec.values - dec0) * 3600]).query(
            np.c_[(As.ra.values - ra0) * cosd * 3600, (As.dec.values - dec0) * 3600], k=1)
        ok = d <= R["pass_match_arcsec"]
        pa_, pb = As[ok].reset_index(drop=True), Bs.iloc[i[ok]].reset_index(drop=True)
        keep = ["ra", "dec", "m129", "m184", "c", "sig_c", "sn129", "sn184", "m062", "has062", "nbr", "ext129",
                "flags129", "flags184", "img129"] + FLAGS + ["ok"]
        pt = pd.concat([pa_[keep].add_suffix("_A"), pb[keep].add_suffix("_B")], axis=1)
        pt.insert(0, "cell", r.cell)
        pt["sep_AB"] = d[ok]
        cut["sn_ok_pairs"] += len(pt)
        pair_tabs.append(pt)
        both = pt[pt.ok_A & pt.ok_B]
        if len(both):
            cands.append(both)
    pd.concat(pair_tabs, ignore_index=True).to_parquet(odir / "pairs.parquet", index=False)
    cut["sequential"] = seq
    stage = pd.DataFrame()
    if cands:
        cand = pd.concat(cands, ignore_index=True)
        cand["sn_min"] = cand[["sn129_A", "sn129_B"]].min(axis=1)
        cand = cand.sort_values("sn_min", ascending=False).reset_index(drop=True)
        x = np.c_[cand.ra_A.values * np.cos(np.radians(cand.dec_A.values)) * 3600, cand.dec_A.values * 3600]
        groups = cKDTree(x).query_ball_point(x, R["merge_arcsec"])
        taken, rows = set(), []
        for j, grp in enumerate(groups):
            if j in taken:
                continue
            taken.update(grp)
            rr = cand.iloc[j].copy()
            rr["n_cells"] = len({cand.cell.iloc[q] for q in grp})
            rows.append(rr)
        stage = pd.DataFrame(rows).reset_index(drop=True)
        cmax = stage[["c_A", "c_B"]].max(axis=1)
        stage["tier"] = np.where(cmax <= -0.90, 1, np.where(cmax <= -0.55, 2, 3))  # amendment A3
    stage.to_csv(odir / "stageA.csv", index=False)
    cut["stageA_merged"] = len(stage)
    if len(stage):
        cut["stageA_by_tier"] = stage.tier.value_counts().sort_index().to_dict()
    (odir / "cutflow.json").write_text(json.dumps(cut, indent=1, default=str))
    print(json.dumps(cut, indent=1, default=str))


if __name__ == "__main__":
    main()
