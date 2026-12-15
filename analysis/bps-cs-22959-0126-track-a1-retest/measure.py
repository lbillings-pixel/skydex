"""Line measurements for the GALAH DR4 Przybylski-analog re-test (rules: RULES.json, amendments: docs/prereg.md).

Usage:
  python -I measure.py stage1 <sets.json> <spec dir> <allspec.fits> <RULES.json> <out stage1.json>
  python -I measure.py stage2 <sets.json> <spec dir> <allspec.fits> <RULES.json> <out stage2.json> <stage1.json>

stage1: wavelength-frame check, positive controls (Ap), Am stars, null stars (PC ensemble members), injection-recovery,
        and the PC / injection / null verdicts. No target spectrum is read.
stage2: refuses to run unless stage1 passed; then targets, claimed twins (null), repeats (K1), K3 and classification.

Implementation notes (choices RULES.json leaves open; fixed here before any measurement):
  N1 multi-line features (PrNdIII_5844, OI_7774): the centroid passes if it lies within [min line - 0.15, max line + 0.15].
  N2 injection profile: Gaussian, FWHM = sqrt((lambda/28000)^2 + (1.5 * lambda * vsini/c)^2).
  N3 one residual lag per spectrum (from 6400-6700 A) is applied to all four arms.
  N4 classification: exceeds the max PC EW (PCs within +-700 K) in NdIII_5852 AND in at least one of
     PrNdIII_5844 / PrIII_6707; the same comparison on excess EW (EW - narrow median) is reported as a sensitivity check.
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

C_KMS = 299792.458
RNG = np.random.default_rng(20261215)


# ---------------------------------------------------------------- I/O
def load_spec(spec_dir, sid):
    p = Path(spec_dir) / f"{sid}_single_fit_spectrum.fits"
    if not p.exists():
        return None
    with fits.open(p) as h:
        d = h[1].data
        w, f, e = (np.asarray(d[c], dtype=float) for c in ("wave", "sob", "uob"))
    ok = np.isfinite(w) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    return {"w": w[ok], "f": f[ok], "e": e[ok]}


def allspec_params(path, sids):
    sids = np.asarray(sorted(set(int(s) for s in sids)), dtype=np.int64)
    with fits.open(path, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["sobject_id"]).astype(np.int64)
        m = np.isin(sid, sids)
        idx = np.where(m)[0]
        out = {}
        for i in idx:
            out[int(sid[i])] = {k: float(d[k][i]) for k in ("teff", "logg", "fe_h", "vsini", "snr_px_ccd2", "rv_comp_1")}
            out[int(sid[i])]["rv_comp_nr"] = int(d["rv_comp_nr"][i])
    return out


# ---------------------------------------------------------------- features
def feature_windows(rules, vsini):
    feats = {}
    for grp in ("REE_III", "REE_II", "check", "control"):
        for name, lines in rules["features_air_A"][grp].items():
            ivs = []
            for l0 in lines:
                w = max(0.30, 1.2 * l0 * vsini / C_KMS + 0.15)
                ivs.append([l0 - w, l0 + w])
            ivs.sort()
            merged = [ivs[0]]
            for a, b in ivs[1:]:
                if a <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], b)
                else:
                    merged.append([a, b])
            feats[name] = {"group": grp, "lines": lines, "win": merged,
                           "cont": [min(lines) - 4.0 - (merged[0][1] - merged[0][0]) / 2,
                                    max(lines) + 4.0 + (merged[-1][1] - merged[-1][0]) / 2]}
    return feats


def in_any(w, ivs):
    m = np.zeros_like(w, dtype=bool)
    for a, b in ivs:
        m |= (w >= a) & (w <= b)
    return m


CONT_MODE = "C1_p90"  # A3 (RULES_A3.json continua_A3): "C1_p90" (v1/A2), "C2_p80", "C3_lin"


def continuum(w, f, cm, wm):
    """pseudo-continuum: (scalar, None) for percentile modes, (scalar at window centre, poly) for the linear mode"""
    if CONT_MODE == "C1_p90":
        return np.percentile(f[cm], 90), None
    if CONT_MODE == "C2_p80":
        return np.percentile(f[cm], 80), None
    if CONT_MODE == "C3_lin":
        lo, hi = w[cm].min(), w[cm].max()
        good = cm & ~wm & np.isfinite(f)
        xs, ys = [], []
        for a in np.arange(lo, hi, 1.0):
            b = good & (w >= a) & (w < a + 1.0)
            if b.sum() >= 5:
                xs.append(float(np.mean(w[b])))
                ys.append(float(np.percentile(f[b], 90)))
        if len(xs) < 3:
            return None, None
        poly = np.polyfit(xs, ys, 1)
        return float(np.polyval(poly, np.mean(w[wm]))), poly
    raise ValueError(CONT_MODE)


def measure_feature(s, ft, lag=0.0):
    w = s["w"] - lag
    cm = (w >= ft["cont"][0]) & (w <= ft["cont"][1])
    wm = in_any(w, ft["win"])
    if cm.sum() < 20 or wm.sum() < 3:
        return None
    cont, poly = continuum(w, s["f"], cm, wm)
    if cont is None:
        return None
    cv = cont if poly is None else np.polyval(poly, w[wm])
    dw = np.gradient(w)
    ew = 1000.0 * np.sum((1 - s["f"][wm] / cv) * dw[wm])
    err = 1000.0 * np.sqrt(np.sum((s["e"][wm] / cv * dw[wm]) ** 2))
    return {"ew": float(ew), "err": float(err), "cont": float(cont), "poly": poly}


def norm_flux_on(s, lag, grid, ft):
    """continuum-normalised flux of s (shifted by lag) on grid, using the feature's pseudo-continuum"""
    m = measure_feature(s, ft, lag)
    if m is None:
        return None
    c = m["cont"] if m["poly"] is None else np.polyval(m["poly"], s["w"] - lag)
    return np.interp(grid, s["w"] - lag, s["f"] / c, left=np.nan, right=np.nan)


# ---------------------------------------------------------------- lags
LAG_GRID = np.round(np.arange(-0.5, 0.5001, 0.01), 2)


def lag_region_mask(grid):
    return ~in_any(grid, [[6645.10 - 3, 6645.10 + 3], [6706.70 - 3, 6706.70 + 3]])


def best_lag(s, grid, ref, mask):
    best, bl = np.inf, 0.0
    for L in LAG_GRID:
        x = np.interp(grid, s["w"] - L, s["f"], left=np.nan, right=np.nan)
        r = (x - ref)[mask]
        r = r[np.isfinite(r)]
        if len(r) < 100:
            continue
        v = np.mean(r ** 2)
        if v < best:
            best, bl = v, float(L)
    return bl


def compute_lags(star, members):
    """lags of the star and its (narrow) members against the members' median, iterated once (RULES measure)"""
    grid = star["w"][(star["w"] >= 6400) & (star["w"] <= 6700)]
    mask = lag_region_mask(grid)

    def med(lags):
        arr = [np.interp(grid, m["w"] - lags.get(k, 0.0), m["f"], left=np.nan, right=np.nan) for k, m in members.items()]
        return np.nanmedian(np.array(arr), axis=0)

    lags = {k: 0.0 for k in members}
    ref = med(lags)
    lags = {k: best_lag(m, grid, ref, mask) for k, m in members.items()}
    ref = med(lags)
    lags = {k: best_lag(m, grid, ref, mask) for k, m in members.items()}
    return best_lag(star, grid, ref, mask), lags, (grid, ref, mask)


# ---------------------------------------------------------------- scoring
def robust(x):
    x = np.asarray(x, float)
    med = np.median(x)
    return med, 1.4826 * np.median(np.abs(x - med))


def centroid_ok(ft, cen):
    return cen is not None and (min(ft["lines"]) - 0.15) <= cen <= (max(ft["lines"]) + 0.15)


def score_star(star, star_lag, narrow, nlags, broad, blags, feats):
    """star/narrow/broad: spectra dicts; returns per-feature dict"""
    res = {}
    for name, ft in feats.items():
        ms = measure_feature(star, ft, star_lag)
        en = [measure_feature(narrow[k], ft, nlags[k]) for k in narrow]
        en = [x["ew"] for x in en if x is not None]
        eb = [measure_feature(broad[k], ft, blags[k]) for k in broad]
        eb = [x["ew"] for x in eb if x is not None]
        if ms is None or len(en) < 10 or len(eb) < 10:
            res[name] = {"ok": False}
            continue
        med, sig = robust(en)
        z = (ms["ew"] - med) / np.sqrt(sig ** 2 + ms["err"] ** 2)
        pct = float(np.mean(np.array(eb) < ms["ew"]) * 100)
        p995 = float(np.percentile(eb, 99.5))
        # centroid of (ensemble median - star) normalised flux over the window
        lo, hi = ft["win"][0][0], ft["win"][-1][1]
        grid = star["w"][(star["w"] - star_lag >= lo) & (star["w"] - star_lag <= hi)] - star_lag
        cen = None
        if len(grid) >= 3:
            fs = norm_flux_on(star, star_lag, grid, ft)
            fe = [norm_flux_on(narrow[k], ft=ft, lag=nlags[k], grid=grid) for k in narrow]
            fe = np.nanmedian(np.array([x for x in fe if x is not None]), axis=0)
            D = fe - fs
            D = np.where(in_any(grid, ft["win"]) & np.isfinite(D) & (D > 0), D, 0.0)
            if D.sum() > 0:
                cen = float(np.sum(grid * D) / D.sum())
        medb, sigb = robust(eb)
        zb = (ms["ew"] - medb) / np.sqrt(sigb ** 2 + ms["err"] ** 2)
        is_ree = ft["group"].startswith("REE")
        h_v1 = bool(z >= 5 and ms["ew"] > p995 and centroid_ok(ft, cen)) if is_ree else None
        h_a2 = bool(z >= 5 and zb >= 5 and centroid_ok(ft, cen)) if is_ree else None
        res[name] = {"ok": True, "ew": ms["ew"], "err": ms["err"], "narrow_med": float(med), "narrow_sig": float(sig),
                     "z": float(z), "broad_pct": pct, "broad_p995": p995, "broad_med": float(medb),
                     "z_broad": float(zb), "centroid": cen, "centroid_ok": centroid_ok(ft, cen),
                     "holds_v1": h_v1, "holds_A2": h_a2, "holds": h_a2 if RULESET == "A2" else h_v1,
                     "n_narrow": len(en), "n_broad": len(eb),
                     "narrow_ews": [float(x) for x in en], "broad_ews": [float(x) for x in eb]}
    return res


RULESET = "v1"          # "A2" in stage1a2 / stage2a2 (amendment A2, docs/prereg.md)
INJ_EWS = (20, 40, 80)  # A2: (20, 40, 60, 80, 100, 120, 160)
PC_A2_SID = 171207004601331  # HD 69013 = Renson 19140, the only Ghazaryan+2019 roAp star in GALAH DR4


def reproduced(r):
    def h(k):
        return bool(r.get(k, {}).get("holds"))
    return h("EuII_6645") and h("NdIII_5852") and (h("PrNdIII_5844") or h("PrIII_6707") or h("PrIII_7782"))


def evaluate(entry, spec_dir, params, rules, extra_exclude=()):
    """measure one star with its narrow/broad ensembles (members in extra_exclude are dropped)"""
    star = load_spec(spec_dir, entry["sobject_id"])
    if star is None:
        return {"error": "spectrum missing"}
    excl = set(extra_exclude) | {entry["sobject_id"]}
    narrow = {k: load_spec(spec_dir, k) for k in entry["narrow"] if k not in excl}
    narrow = {k: v for k, v in narrow.items() if v is not None}
    broad = {k: load_spec(spec_dir, k) for k in entry["broad"] if k not in excl}
    broad = {k: v for k, v in broad.items() if v is not None}
    star_lag, nlags, ref = compute_lags(star, narrow)
    grid, refm, mask = ref
    blags = {k: (nlags[k] if k in nlags else best_lag(v, grid, refm, mask)) for k, v in broad.items()}
    feats = feature_windows(rules, entry["vsini"])
    r = score_star(star, star_lag, narrow, nlags, broad, blags, feats)
    return {"lag": star_lag, "n_narrow": len(narrow), "n_broad": len(broad), "features": r,
            "reproduced": reproduced(r), "_cache": (star, star_lag, narrow, nlags, broad, blags, feats)}


def strip(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


# ---------------------------------------------------------------- stage 1
def stage1(sets, spec_dir, allspec, rules):
    out = {"pcs": [], "ams": [], "null": [], "injection": [], "frame_check": None}
    # frame check: H-alpha core of the first PC's narrow ensemble median
    pc0 = sets["pcs"][0]
    specs = [load_spec(spec_dir, k) for k in pc0["narrow"]]
    specs = [s for s in specs if s is not None]
    g = np.arange(6555.0, 6570.0, 0.01)
    medf = np.nanmedian(np.array([np.interp(g, s["w"], s["f"], left=np.nan, right=np.nan) for s in specs]), axis=0)
    ha = float(g[np.nanargmin(medf)])
    out["frame_check"] = {"halpha_min_A": ha, "pass": abs(ha - 6562.80) <= 0.3}
    print("frame check: H-alpha core at", round(ha, 3), "pass" if out["frame_check"]["pass"] else "FAIL", flush=True)
    if not out["frame_check"]["pass"]:
        return out

    params = None
    for grp in ("pcs", "ams"):
        for e in sets[grp]:
            r = evaluate(e, spec_dir, params, rules)
            cache = r.pop("_cache", None)
            out[grp].append({"name": e["name"], "sobject_id": e["sobject_id"], "teff": e["teff"], "vsini": e["vsini"], **r})
            print(f"{grp} {e['name'][:34]:34s} reproduced={r.get('reproduced')} "
                  + " ".join(f"{k}:{v['z']:.1f}{'*' if v.get('holds') else ''}" for k, v in r.get('features', {}).items()
                             if v.get('ok') and k.split('_')[0] in ('NdIII', 'PrNdIII', 'PrIII', 'CeII', 'EuII')), flush=True)
            if grp == "pcs" and cache is not None:
                star, slag, narrow, nlags, broad, blags, feats = cache
                # null stars: up to 20 random narrow members, scored against the remaining ensembles
                keys = list(narrow)
                pick = RNG.choice(keys, size=min(20, len(keys)), replace=False)
                for k in pick:
                    k = int(k)
                    nn = {j: v for j, v in narrow.items() if j != k}
                    bb = {j: v for j, v in broad.items() if j != k}
                    rr = score_star(narrow[k], nlags[k], nn, {j: nlags[j] for j in nn}, bb, {j: blags[j] for j in bb}, feats)
                    out["null"].append({"pc": e["name"], "sobject_id": k, "reproduced": reproduced(rr),
                                        "n_holds": sum(1 for v in rr.values() if v.get("holds")),
                                        "max_ree_z": max([v["z"] for n_, v in rr.items() if v.get("ok") and
                                                          feats[n_]["group"].startswith("REE")] or [np.nan])})
    # A3: extra positive controls (reported only)
    out["extra_pcs"] = []
    for e in sets.get("extra_pcs", []):
        r = evaluate(e, spec_dir, params, rules)
        r.pop("_cache", None)
        out["extra_pcs"].append({"name": e["name"], "sobject_id": e["sobject_id"], "teff": e["teff"], "vsini": e["vsini"], **r})
        print("extra PC", e["name"], "reproduced=", r.get("reproduced"), flush=True)
    # injection
    out["injection"] = injection(sets, spec_dir, allspec, rules)
    # verdicts
    pcs = [p for p in out["pcs"] if "features" in p]
    n = len(pcs)
    eu = sum(1 for p in pcs if p["features"].get("EuII_6645", {}).get("holds"))
    r3 = sum(1 for p in pcs if any(p["features"].get(k, {}).get("holds") for k in rules["features_air_A"]["REE_III"]))
    pc_pass = n >= 3 and eu >= 0.5 * n and r3 >= 0.3 * n
    nul = out["null"]
    null_rate = sum(1 for x in nul if x["reproduced"]) / max(1, len(nul))
    inj = out["injection"]

    def inj_stats(ew):
        rows = [x for x in inj if x["ew_in"] == ew]
        rec = [x["ew_rec"] / ew for x in rows]
        return {"n": len(rows), "median_ratio": float(np.median(rec)) if rec else None,
                "frac_z_ge5": float(np.mean([x["z"] >= 5 for x in rows])) if rows else None}
    ist = {str(ew): inj_stats(ew) for ew in (20, 40, 80)}
    inj_pass = all(ist[k]["median_ratio"] is not None and abs(ist[k]["median_ratio"] - 1) <= 0.25 for k in ("40", "80")) \
        and (ist["80"]["frac_z_ge5"] or 0) >= 0.9
    out["verdict"] = {"n_pcs": n, "pc_euII_holds": eu, "pc_any_reeIII_holds": r3, "pc_pass": bool(pc_pass),
                      "null_n": len(nul), "null_reproduced_rate": null_rate, "injection": ist,
                      "injection_pass": bool(inj_pass),
                      "stage1_pass": bool(pc_pass and inj_pass and out["frame_check"]["pass"])}
    if RULESET == "A2":
        out["verdict_A2"] = verdict_a2(out)
    return out


def verdict_a2(out):
    """Amendment A2 (docs/prereg.md): PC = HD 69013 reproduced; null rate <= 1%; injection gives a sensitivity curve."""
    pc = next((p for p in out["pcs"] if p["sobject_id"] == PC_A2_SID), None)
    pc_ok = bool(pc and pc.get("reproduced"))
    nul = out["null"]
    null_rate = sum(1 for x in nul if x["reproduced"]) / max(1, len(nul))
    curve = {}
    for fname in ("NdIII_5852", "EuII_6645"):
        curve[fname] = {}
        for ew in INJ_EWS:
            rows = [x for x in out["injection"] if x["ew_in"] == ew and x["feature"] == fname]
            if not rows:
                continue
            curve[fname][str(ew)] = {
                "n": len(rows),
                "median_ratio": float(np.median([x["ew_rec"] / ew for x in rows])),
                "frac_detect": float(np.mean([(x["z"] or 0) >= 5 and (x["z_broad"] or 0) >= 5 for x in rows]))}
        ews = [int(k) for k, v in curve[fname].items() if v["frac_detect"] >= 0.9]
        curve[fname]["EW90_mA"] = min(ews) if ews else None
    ratio_ok = all(abs(v["median_ratio"] - 1) <= 0.25 for f in curve.values() for k, v in f.items()
                   if k != "EW90_mA" and int(k) >= 40)
    return {"pc_HD69013_reproduced": pc_ok, "null_n": len(nul), "null_reproduced_rate": null_rate,
            "null_ok": null_rate <= 0.01, "injection_curve": curve, "injection_ratio_ok": bool(ratio_ok),
            "stage1_pass": bool(out["frame_check"]["pass"] and pc_ok and null_rate <= 0.01 and ratio_ok)}


def injection(sets, spec_dir, allspec, rules):
    hosts = []
    for e in sets["pcs"]:
        for k in e["narrow"]:
            hosts.append((e, int(k)))
    idx = RNG.choice(len(hosts), size=min(40, len(hosts)), replace=False)
    hosts = [hosts[i] for i in idx]
    params = allspec_params(allspec, [h[1] for h in hosts])
    rows = []
    for e, k in hosts:
        host = load_spec(spec_dir, k)
        if host is None or k not in params:
            continue
        vs = params[k]["vsini"]
        narrow = {j: load_spec(spec_dir, j) for j in e["narrow"] if j != k}
        narrow = {j: v for j, v in narrow.items() if v is not None}
        broad = {j: load_spec(spec_dir, j) for j in e["broad"] if j != k}
        broad = {j: v for j, v in broad.items() if v is not None}
        hlag, nlags, (grid, refm, mask) = compute_lags(host, narrow)
        blags = {j: (nlags[j] if j in nlags else best_lag(v, grid, refm, mask)) for j, v in broad.items()}
        feats = feature_windows(rules, vs)
        for fname, l0 in (("NdIII_5852", 5851.54), ("EuII_6645", 6645.10)):
            ft = {fname: feats[fname]}
            base = measure_feature(host, feats[fname], hlag)
            for ew in INJ_EWS:
                fwhm = np.sqrt((l0 / 28000) ** 2 + (1.5 * l0 * vs / C_KMS) ** 2)
                sg = fwhm / 2.3548
                depth = (ew / 1000.0) / (sg * np.sqrt(2 * np.pi))
                inj = dict(host)
                inj["f"] = host["f"] * (1 - depth * np.exp(-0.5 * ((host["w"] - hlag - l0) / sg) ** 2))
                rr = score_star(inj, hlag, narrow, nlags, broad, blags, ft)[fname]
                after = measure_feature(inj, feats[fname], hlag)
                rows.append({"host": k, "feature": fname, "ew_in": ew,
                             "ew_rec": after["ew"] - base["ew"], "z": rr.get("z", np.nan),
                             "z_broad": rr.get("z_broad", np.nan)})
    return rows


# ---------------------------------------------------------------- stage 2
def stage2(sets, spec_dir, allspec, rules, s1):
    key = "verdict_A2" if RULESET == "A2" else "verdict"
    if not s1.get(key, {}).get("stage1_pass"):
        raise SystemExit(f"stage1 ({key}) did not pass: targets are not measured (pre-registered stop)")
    out = {"targets": [], "claimed_twin_null": [], "repeats": []}
    for t in sets["targets"]:
        r = evaluate(t, spec_dir, None, rules, extra_exclude=[x for x in [t.get("claimed_twin")] if x is not None])
        cache = r.pop("_cache")
        star, slag, narrow, nlags, broad, blags, feats = cache
        out["targets"].append({"name": t["name"], "sobject_id": t["sobject_id"], "teff": t["teff"], "vsini": t["vsini"], **r})
        # claimed twin as a null star against the target's ensembles
        tw = load_spec(spec_dir, t["claimed_twin"]) if t.get("claimed_twin") is not None else None  # run B: no twins
        if tw is not None:
            grid, refm, mask = (star["w"][(star["w"] >= 6400) & (star["w"] <= 6700)], None, None)
            g = star["w"][(star["w"] >= 6400) & (star["w"] <= 6700)]
            ref = np.nanmedian(np.array([np.interp(g, v["w"] - nlags[j], v["f"], left=np.nan, right=np.nan)
                                         for j, v in narrow.items()]), axis=0)
            tlag = best_lag(tw, g, ref, lag_region_mask(g))
            rr = score_star(tw, tlag, narrow, nlags, broad, blags, feats)
            # K3: target - claimed twin EW for Eu II 6645 (our measurement)
            m_t = measure_feature(star, feats["EuII_6645"], slag)
            m_w = measure_feature(tw, feats["EuII_6645"], tlag)
            out["claimed_twin_null"].append({"target": t["name"], "twin": t["claimed_twin"], "reproduced": reproduced(rr),
                                             "n_holds": sum(1 for v in rr.values() if v.get("holds")),
                                             "eu6645_target_minus_twin_mA": m_t["ew"] - m_w["ew"]})
        # K1 repeats
        for rep in t.get("repeats", []):
            if rep["snr_px_ccd2"] < 30:
                continue
            rs = load_spec(spec_dir, rep["sobject_id"])
            if rs is None:
                out["repeats"].append({"target": t["name"], "sobject_id": rep["sobject_id"], "error": "missing"})
                continue
            g = star["w"][(star["w"] >= 6400) & (star["w"] <= 6700)]
            ref = np.nanmedian(np.array([np.interp(g, v["w"] - nlags[j], v["f"], left=np.nan, right=np.nan)
                                         for j, v in narrow.items()]), axis=0)
            rlag = best_lag(rs, g, ref, lag_region_mask(g))
            rr = score_star(rs, rlag, narrow, nlags, broad, blags, feats)
            out["repeats"].append({"target": t["name"], "sobject_id": rep["sobject_id"], "snr2": rep["snr_px_ccd2"],
                                   "rv_comp_1": rep["rv_comp_1"], "rv_comp_nr": rep["rv_comp_nr"],
                                   "z": {k: v.get("z") for k, v in rr.items() if v.get("ok")}})
    if RULESET == "A2":
        out["classification_A2"] = classify_a2(out, s1)
    return out


def classify_a2(out, s1):
    """A2 classification: excess EW (EW - narrow median) vs the strong-REE reference (PCs reproduced under A2)."""
    ref = [p for p in s1["pcs"] if p.get("reproduced")]
    res = {"reference": [{"name": p["name"], "teff": p["teff"]} for p in ref], "targets": {}}
    pr = ("PrNdIII_5844", "PrIII_6707", "PrIII_7782")
    for t in out["targets"]:
        f = t["features"]
        exc = {k: f[k]["ew"] - f[k]["narrow_med"] for k in ("NdIII_5852",) + pr if f.get(k, {}).get("ok")}
        refmax = {k: max(p["features"][k]["ew"] - p["features"][k]["narrow_med"] for p in ref) for k in exc}
        nd = exc.get("NdIII_5852", -1e9) > refmax.get("NdIII_5852", 1e9)
        prx = any(exc[k] > refmax[k] for k in pr if k in exc)
        res["targets"][t["name"]] = {"reproduced": t["reproduced"], "excess_mA": exc, "reference_max_excess_mA": refmax,
                                     "label": ("analog_extreme" if (t["reproduced"] and nd and prx) else
                                               "comparable_to_strong_REE_Ap" if t["reproduced"] else "not_reproduced")}
    return res


if __name__ == "__main__":
    mode = sys.argv[1]
    sets = json.load(open(sys.argv[2], encoding="utf-8"))
    spec_dir, allspec = sys.argv[3], sys.argv[4]
    rules = json.load(open(sys.argv[5], encoding="utf-8"))
    if ":" in mode:  # A3: e.g. "stage1a3:C2_p80"; A2 line rule under the given continuum
        mode, CONT_MODE = mode.split(":")
        assert mode.endswith("a3") and CONT_MODE in ("C1_p90", "C2_p80", "C3_lin")
        mode = mode[:-1] + "2"
        A3_GATE = sys.argv[8] if len(sys.argv) > 8 else None
        if mode == "stage2a2":
            gate = json.load(open(A3_GATE, encoding="utf-8"))
            if not gate.get("stage1_pass"):
                raise SystemExit("A3 stage-1 gate did not pass: targets are not measured (pre-registered stop)")
    if mode.endswith("a2"):
        RULESET = "A2"
        INJ_EWS = (20, 40, 60, 80, 100, 120, 160)
        mode = mode[:-2]
    if mode == "stage1":
        res = stage1(sets, spec_dir, allspec, rules)
    elif mode == "stage2":
        res = stage2(sets, spec_dir, allspec, rules, json.load(open(sys.argv[7], encoding="utf-8")))
    else:
        raise SystemExit("mode must be stage1 or stage2")

    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items() if not str(k).startswith("_")}
        if isinstance(o, list):
            return [clean(v) for v in o]
        if isinstance(o, np.ndarray):
            return [float(x) for x in o]
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o
    json.dump(clean(res), open(sys.argv[6], "w", encoding="utf-8"), indent=1)
    for key in ("verdict", "verdict_A2", "classification_A2"):
        if key in res:
            print(key, json.dumps(clean(res[key]), indent=1))
