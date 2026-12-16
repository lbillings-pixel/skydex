"""Standard-library verifier for the follow-up page (offline, < 5 s).

Usage: python3 verify.py <attachments dir> <page.md>
Recomputes from the attached tables: every z (narrow and broad ensembles), line and star verdicts under the three
continua, robust/partial counts, the extreme test against the 4 reference Ap stars, the flagship-vs-HD 69013
comparison, the TESS verdict and ranges, and the earlier-record verdicts; then checks every number quoted on the page.
Taken as given (need the spectra or light curves): equivalent widths, their errors, line centroids, TESS peak values.
"""
import json
import math
import sys
from pathlib import Path

CONT = ("C1_p90", "C2_p80", "C3_lin")
REE = ("NdIII_5677", "NdIII_5802", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782", "CeII_4774", "EuII_6645")
PR = ("PrNdIII_5844", "PrIII_6707", "PrIII_7782")
FLAG = "BPS CS 22959-0126"
MIN_NARROW = 15


def median(x):
    s = sorted(x)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def robust(x):
    m = median(x)
    return m, 1.4826 * median([abs(v - m) for v in x])


def rng(a, b, fmt):
    """'a to b', or a single value when both round the same"""
    x, y = format(a, fmt), format(b, fmt)
    return x if x == y else f"{x} to {y}"


def line(f, lab):
    """recompute z, z_broad and the A2 line rule for one feature row"""
    med, sig = robust(f["narrow_ews"])
    medb, sigb = robust(f["broad_ews"])
    z = (f["ew"] - med) / math.sqrt(sig ** 2 + f["err"] ** 2)
    zb = (f["ew"] - medb) / math.sqrt(sigb ** 2 + f["err"] ** 2)
    cen = f.get("centroid")
    cok = cen is not None and min(lab) - 0.15 <= cen <= max(lab) + 0.15
    return {"z": z, "zb": zb, "excess": f["ew"] - med, "holds": z >= 5 and zb >= 5 and cok}


def compute(d):
    d = Path(d)
    rules = json.load(open(d / "RULES_B.json", encoding="utf-8"))
    lab = {k: v for g in rules["features_air_A"].values() if isinstance(g, dict) for k, v in g.items()}
    B = {c: json.load(open(d / f"b_{c}.json", encoding="utf-8")) for c in CONT}
    summ = json.load(open(d / "b_summary.json", encoding="utf-8"))
    F = {}
    T = {}
    for c in CONT:
        refs = {}
        for r in B[c]["references"]:
            refs[r["name"]] = {f: line(r["features"][f], lab[f]) for f in REE if r["features"].get(f, {}).get("ok")}
        for t in B[c]["targets"]:
            L = {f: line(t["features"][f], lab[f]) for f in REE + ("BaII_5854", "BaII_6497", "OI_7774")
                 if t["features"][f].get("ok")}
            for f in L:  # stored z must match the recomputation
                assert abs(L[f]["z"] - t["features"][f]["z"]) < 0.01, (t["name"], c, f)  # ensemble EWs rounded to 0.001 mA
            h = {f: L[f]["holds"] for f in REE if f in L}
            rep = h.get("EuII_6645", False) and h.get("NdIII_5852", False) and any(h.get(p, False) for p in PR)
            assert rep == t["reproduced"], (t["name"], c)
            refmax = {f: max(refs[r][f]["excess"] for r in refs if f in refs[r]) for f in REE}
            ext = rep and L["NdIII_5852"]["excess"] > refmax["NdIII_5852"] and \
                any(p in L and L[p]["excess"] > refmax[p] for p in PR)
            T.setdefault(t["name"], {})[c] = {"rep": rep, "L": L, "ext": ext, "refmax": refmax, "refs": refs,
                                             "n_narrow": t["n_narrow"]}
    names = list(T)
    st = {}
    for n in names:
        k = sum(T[n][c]["rep"] for c in CONT)
        e = sum(T[n][c]["ext"] for c in CONT)
        st[n] = {"k": k, "status": "robust" if k == 3 else "partial" if k else "not reproduced",
                 "label": None if k == 0 else "analog_extreme" if e == 3 else "comparable" if e == 0 else "mixed",
                 "below_min": summ["targets"][n]["n_narrow_built"] < MIN_NARROW}
        assert st[n]["status"].replace(" ", "_") == summ["targets"][n]["status"], n
    meas = [n for n in names if not st[n]["below_min"]]
    F["n_measurable"] = str(len(meas))
    F["n_robust"] = str(sum(st[n]["status"] == "robust" for n in meas))
    F["n_partial"] = str(sum(st[n]["status"] == "partial" for n in meas))
    F["n_notrep"] = str(sum(st[n]["status"] == "not reproduced" for n in meas))
    F["n_extreme"] = str(sum(st[n]["label"] == "analog_extreme" for n in names))
    F["partial_names"] = [n for n in meas if st[n]["status"] == "partial"]
    F["notrep_names"] = [n for n in meas if st[n]["status"] == "not reproduced"]
    F["below_min_names"] = [n for n in names if st[n]["below_min"]]
    # flagship
    fl = T[FLAG]
    F["flag_status"] = st[FLAG]["status"]
    F["flag_label"] = st[FLAG]["label"]
    hd = "Renson 19140 (A2 Sr Eu)"
    diff = {f: [fl[c]["L"][f]["excess"] - fl[c]["refs"][hd][f]["excess"] for c in CONT] for f in REE}
    above = [f for f in REE if all(v > 0 for v in diff[f])]
    F["flag_above_hd69013"] = f"{len(above)} of {len(REE)}"
    F["flag_above_hd69013_list"] = above
    F["flag_pr6707_vs_hd69013"] = rng(min(diff['PrIII_6707']), max(diff['PrIII_6707']), "+.1f")
    # is that lead within the EW errors? (flagship and HD 69013 EW errors added in quadrature, smallest over continua)
    def err67(c, who):
        rows_ = B[c]["targets"] if who == FLAG else B[c]["references"]
        return [r for r in rows_ if r["name"] == who][0]["features"]["PrIII_6707"]["err"]
    e67 = min(math.hypot(err67(c, FLAG), err67(c, hd)) for c in CONT)
    assert max(diff["PrIII_6707"]) < e67
    F["pr6707_err"] = f"{e67:.1f}"
    F["flag_pr7782_vs_hd69013"] = f"{min(diff['PrIII_7782']):+.0f} to {max(diff['PrIII_7782']):+.0f}"
    F["flag_eu_excess"] = f"{min(fl[c]['L']['EuII_6645']['excess'] for c in CONT):.0f}-{max(fl[c]['L']['EuII_6645']['excess'] for c in CONT):.0f}"
    F["refs_eu_excess_max"] = f"{max(max(fl[c]['refs'][r]['EuII_6645']['excess'] for r in fl[c]['refs']) for c in CONT):.0f}"
    F["flag_nd5852_excess"] = f"{min(fl[c]['L']['NdIII_5852']['excess'] for c in CONT):.0f}-{max(fl[c]['L']['NdIII_5852']['excess'] for c in CONT):.0f}"
    r28 = "Renson 28270 (F5 Sr Eu)"
    F["r28270_nd5852_excess"] = f"{min(fl[c]['refs'][r28]['NdIII_5852']['excess'] for c in CONT):.0f}-{max(fl[c]['refs'][r28]['NdIII_5852']['excess'] for c in CONT):.0f}"
    F["flag_below_refmax"] = all(fl[c]["L"][f]["excess"] < fl[c]["refmax"][f] for c in CONT for f in ("NdIII_5852",) + PR)
    F["flag_nd5852_z_range"] = f"{min(fl[c]['L']['NdIII_5852']['z'] for c in CONT):.1f}-{max(fl[c]['L']['NdIII_5852']['z'] for c in CONT):.1f}"
    F["flag_eu_z_range"] = f"{min(fl[c]['L']['EuII_6645']['z'] for c in CONT):.1f}-{max(fl[c]['L']['EuII_6645']['z'] for c in CONT):.1f}"
    # table rows (continuum C1)
    rows = []
    for n in names:
        L = T[n]["C1_p90"]["L"]
        rows.append((n, f"{st[n]['k']} of 3", *(f"{L[f]['z']:.1f}" if f in L else "-" for f in
                     ("EuII_6645", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782")),
                     f"{L['NdIII_5852']['excess']:.0f}" if "NdIII_5852" in L else "-"))
    refrows = []
    for r in B["C1_p90"]["references"]:
        L = T[FLAG]["C1_p90"]["refs"][r["name"]]
        rr = {f: line(r["features"][f], lab[f])["z"] for f in REE if f in r["features"]}
        kref = 0
        for c in CONT:
            rc = [x for x in B[c]["references"] if x["name"] == r["name"]][0]
            hh = {f: line(rc["features"][f], lab[f])["holds"] for f in REE if f in rc["features"]}
            ok = hh.get("EuII_6645", False) and hh.get("NdIII_5852", False) and any(hh.get(p, False) for p in PR)
            assert ok == rc["reproduced"], (r["name"], c)
            kref += ok
        refrows.append((r["name"], f"{kref} of 3", *(f"{rr[f]:.1f}" if f in rr else "-" for f in
                        ("EuII_6645", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782")),
                        f"{L['NdIII_5852']['excess']:.0f}"))
    F["rows"], F["refrows"] = rows, refrows
    F["table_rows"] = None  # filled after the earlier records are read
    F["refs_nd5852_range"] = f"{min(float(x[-1]) for x in refrows):.0f}-{max(float(x[-1]) for x in refrows):.0f}"
    # weakest failing line of the not-reproduced stars (C1..C3 ranges of Eu II z)
    F["eu_z_ranges"] = {n: rng(min(T[n][c]['L']['EuII_6645']['z'] for c in CONT),
                               max(T[n][c]['L']['EuII_6645']['z'] for c in CONT), ".1f") for n in names}
    # which star-rule test fails, per not-reproduced star: Eu II 6645, Nd III 5852, any Pr feature (continua failing)
    fails = {}
    for n in F["notrep_names"]:
        fe = sum(not T[n][c]["L"]["EuII_6645"]["holds"] for c in CONT)
        fn = sum(not T[n][c]["L"]["NdIII_5852"]["holds"] for c in CONT)
        fp = sum(not any(T[n][c]["L"][p]["holds"] for p in PR if p in T[n][c]["L"]) for c in CONT)
        fails[n] = (fe, fn, fp)
        parts = [f"Eu II 6645 in {fe} of 3"]
        if fn:
            parts.append(f"Nd III 5852 in {fn} of 3")
        if fp:
            parts.append(f"every Pr feature in {fp} of 3")
        F.setdefault("fail_text", {})[n] = "fails " + ", ".join(parts) + " continua"
    F["eu_only"] = [n for n in fails if fails[n][1] == 0 and fails[n][2] == 0]
    # strongest Eu II excess among the Track A1 stars
    eux = {n: [T[n][c]["L"]["EuII_6645"]["excess"] for c in CONT] for n in names}
    top = max(names, key=lambda n: min(eux[n]))
    F["eu_top_star"] = top
    F["eu_top_excess"] = f"{min(eux[top]):.0f}-{max(eux[top]):.0f}"
    assert min(eux[top]) > max(eux[FLAG]) and top != FLAG
    # controls
    F["null"] = f"{max(B[c]['null']['n_reproduced'] for c in CONT)} of {B['C1_p90']['null']['n']}"
    gate = json.load(open(d / "stage1_b_gate.json", encoding="utf-8"))
    assert gate["stage1_pass"] and all(gate["HD69013_reproduced"].values())
    F["null_any"] = f"{gate['null_reproduced_any_continuum']} of {gate['null_n']}"
    # TESS
    ts = json.load(open(d / "tess_b2.json", encoding="utf-8"))
    b, h = ts["stars"]["BPS_CS_22959-0126"], ts["stars"]["HD_69013"]
    ok = [r for r in b["sectors"] if "snr" in r]
    det = [r for r in ok if r["snr"] >= 4.0 and abs(r["f_peak"] - 129.1738) <= 0.05]
    on = [r for r in det if r.get("on_star")]
    hdet = [r for r in h["sectors"] if "snr" in r and r["snr"] >= 4.0 and abs(r["f_peak"] - 125.195) <= 0.05]
    assert len(det) == b["n_detected"] and len(on) == b["n_detected_on_star"] and len(hdet) == h["n_detected"]
    v = ("pulsation reproduced in our own photometry" if hdet and len(on) >= 4 else
         "not reproduced" if hdet and len(det) <= 1 else "uninformative")
    assert v == ts["verdict"]["verdict"]
    F["tess_det"] = f"{len(on)} of {len(ok)}"
    F["tess_snr"] = f"{min(r['snr'] for r in det):.1f}-{max(r['snr'] for r in det):.1f}"
    F["tess_amp"] = f"{min(r['amp_ppm'] for r in det):.0f}-{max(r['amp_ppm'] for r in det):.0f}"
    F["tess_f"] = f"{min(r['f_peak'] for r in det):.3f}-{max(r['f_peak'] for r in det):.3f}"
    F["tess_null"] = f"{sum(r['null_n_ge4'] for r in ok)} of {10 * len(ok)}"
    F["tess_unusable"] = [r["sector"] for r in b["sectors"] if "error" in r]
    F["tess_hd"] = f"{len(hdet)} of {sum(1 for r in h['sectors'] if 'snr' in r)}"
    F["tess_hd_snr"] = f"{min(r['snr'] for r in hdet):.1f}-{max(r['snr'] for r in hdet):.1f}"
    F["tess_rows"] = [(r["sector"], f"{r['f_peak']:.3f}", f"{r['amp_ppm']:.0f}", f"{r['snr']:.1f}",
                       f"{r.get('max_pixel_offset_px', float('nan')):.0f}") for r in ok]
    nb = json.load(open(d / "gaia_neighbours_b2.json", encoding="utf-8"))
    F["neighbours_g16"] = str(sum(1 for s in nb["sources"] if s["sep_arcsec"] > 2.0))
    # earlier records
    pr = json.load(open(d / "prior_records.json", encoding="utf-8"))
    ver = {}
    for n, s in pr["stars"].items():
        g = s["galah_dr3"]
        dr3 = [e for e in ("La", "Ce", "Nd", "Eu") if g and g[e]["x_fe"] is not None and g[e]["x_fe"] >= 1.0
               and g[e]["flag"] == 0]
        assert dr3 == s["dr3_rule_hits"], n
        ver[n] = bool(dr3 or s["catalogue_hits"])
    F["n_prior"] = f"{sum(ver.values())} of {len(ver)}"
    F["no_prior"] = [n for n in ver if not ver[n]]
    F["n_no_prior"] = f"{len(F['no_prior'])} of {len(ver)}"
    F["prior_dr3"] = str(sum(1 for n, s in pr["stars"].items() if s["dr3_rule_hits"]))
    F["prior_rows"] = {n: (", ".join(f"[{e}/Fe] {s['galah_dr3'][e]['x_fe']:+.2f}" for e in s["dr3_rule_hits"]) or "-",
                           "; ".join(s["catalogue_hits"]) or "-") for n, s in pr["stars"].items()}
    F["table_rows"] = ["| " + " | ".join(r) + f" | {F['prior_rows'][r[0]][0]} | {F['prior_rows'][r[0]][1]} |" for r in rows] + \
        ["| " + " | ".join(r) + " | - | catalogued Ap (Renson) |" for r in refrows]
    g = pr["stars"][FLAG]["galah_dr3"]
    F["flag_flag_sp"] = str(summ["params"][FLAG]["flag_sp"])
    F["n_flagged"] = str(sum(1 for p in summ["params"].values() if p["flag_sp"]))
    F["n_params"] = str(len(summ["params"]))
    F["flag_dr3_teff"] = f"{g['teff']:,.0f}"
    F["flag_sm"] = f"{g['Sm']['x_fe']:+.2f}" if g and g["Sm"]["x_fe"] is not None and g["Sm"]["flag"] == 0 else None
    F["flag_holds_per_cont"] = sorted((sum(fl[c]["L"][f]["holds"] for f in REE) for c in CONT), reverse=True)
    F["r28270_stronger"] = all(fl[c]["refs"][r28][f]["excess"] > fl[c]["L"][f]["excess"] for c in CONT
                               for f in ("NdIII_5852",) + PR)
    F["notrep_eu_zmax"] = f"{max(T[n][c]['L']['EuII_6645']['z'] for n in F['notrep_names'] for c in CONT):.1f}"
    F["below_min_detail"] = {n: (summ["targets"][n]["n_narrow_built"], f"{st[n]['k']} of 3") for n in F["below_min_names"]}
    # assertions behind the page's wording
    assert F["r28270_stronger"] and F["flag_below_refmax"] and F["flag_holds_per_cont"] == [8, 8, 7]
    nbeat = [sum(fl[c]["L"]["NdIII_5852"]["excess"] > fl[c]["refs"][r]["NdIII_5852"]["excess"] for r in fl[c]["refs"]) for c in CONT]
    assert len(set(nbeat)) == 1
    F["flag_nd_beats"] = f"{nbeat[0]} of {len(fl['C1_p90']['refs'])}"
    eu_rank = all(fl[c]["L"]["EuII_6645"]["excess"] > max(fl[c]["refs"][r]["EuII_6645"]["excess"] for r in fl[c]["refs"]) for c in CONT)
    assert eu_rank
    # stellar parameters (GALAH DR4) and the Teff grid edge
    par = summ["params"]
    tf = par[FLAG]["teff"]
    dts = [par[r]["teff"] - tf for r in par if r.startswith("Renson")]
    assert min(dts) > 0
    F["flag_teff"] = f"{tf:,.0f}"
    F["refs_hotter"] = f"{min(dts):,.0f}-{max(dts):,.0f}"
    F["r28270_teff"] = f"{par[r28]['teff']:,.0f}"
    F["grid_edge"] = [n for n in names if par[n]["teff"] >= summ["allspec_teff_max"] - 0.5]
    F["grid_tmax"] = f"{summ['allspec_teff_max']:,.0f}"
    F["grid_n"] = f"{summ['allspec_n_at_teff_max']:,}"
    # the not-reproduced stars: Eu II excess vs the injection detection level, and our EW vs the entry's
    gate = json.load(open(d / "stage1_b_gate.json", encoding="utf-8"))
    ew90 = [gate["EW90_mA"][c]["EuII_6645"] for c in CONT]
    F["ew90_eu"] = f"{min(ew90)}-{max(ew90)}"
    exs = [T[n][c]["L"]["EuII_6645"]["excess"] for n in F["notrep_names"] for c in CONT]
    assert max(exs) < min(ew90)
    F["notrep_eu_excess"] = f"{min(exs):.0f}-{max(exs):.0f}"
    pv = json.load(open(d / "parent_values.json", encoding="utf-8"))["galah_eu6645_mA"]
    sid = {t["name"]: str(t["sobject_id"]) for t in B["C1_p90"]["targets"]}
    lst = json.load(open(d / "parent_values.json", encoding="utf-8"))["reference_sobject_ids_listed"]
    F["r28_listed"] = lst["180102005101096"]
    F["hd69_listed"] = lst["171207004601331"]
    assert [r["sobject_id"] for r in B["C1_p90"]["references"] if r["name"] == r28] == [180102005101096]
    ewc1 = {t["name"]: t["features"]["EuII_6645"]["ew"] for t in B["C1_p90"]["targets"]}
    F["notrep_ew_vs_entry"] = ", ".join(f"{n} {ewc1[n]:.1f} vs {pv[sid[n]]:.1f}" for n in F["notrep_names"])
    # K1: repeat spectra (z of the REE lines the main spectrum passes, all continua)
    reps = [(c, r) for c in CONT for r in B[c]["repeats"] if r.get("z")]
    F["k1_stars"] = sorted({r["target"] for _, r in reps})
    F["k1_n_spectra"] = str(len({r["sobject_id"] for _, r in reps}))
    F["k1_min_z"] = f"{math.floor(10 * min(v for c, r in reps for f, v in r['z'].items() if T[r['target']][c]['L'].get(f, {}).get('holds'))) / 10:.1f}"  # rounded down
    # plot: Nd III 5852 vs Eu II 6645 excess, continuum C1
    F["plot_targets"] = [[round(T[n]["C1_p90"]["L"]["NdIII_5852"]["excess"], 1), round(T[n]["C1_p90"]["L"]["EuII_6645"]["excess"], 1)]
                         for n in names if n != FLAG]
    F["plot_flag"] = [[round(T[FLAG]["C1_p90"]["L"]["NdIII_5852"]["excess"], 1), round(T[FLAG]["C1_p90"]["L"]["EuII_6645"]["excess"], 1)]]
    F["plot_refs"] = [[round(T[FLAG]["C1_p90"]["refs"][r]["NdIII_5852"]["excess"], 1), round(T[FLAG]["C1_p90"]["refs"][r]["EuII_6645"]["excess"], 1)]
                      for r in T[FLAG]["C1_p90"]["refs"]]
    k2 = json.load(open(d / "k2_binarity_b.json", encoding="utf-8"))
    F["k2_flagged"] = [n for n in k2 if k2[n]["flags"]]
    # wording that depends on computed results; the page must contain each phrase exactly
    H = F["flag_holds_per_cont"]
    bm_n, bm_k = F["below_min_detail"]["TYC 5607-741-1"]
    ER = F["eu_z_ranges"]
    assert len(F["tess_unusable"]) == 1 and F["neighbours_g16"] == "0"
    F["ph"] = {
        "counts": f"Of {F['n_measurable']} measurable stars, {F['n_robust']} are robust, {F['n_partial']} partial",
        "notrep": f"and {F['n_notrep']} not reproduced",
        "holds": f"All {H[0]} REE features hold under two continua and {H[2]} under the third",
        "r28": "is stronger in Nd III 5852",
        "r28pr": "and in all three Pr features",
        "hd69": f"exceeds HD 69013's in {F['flag_above_hd69013']} REE features",
        "within": f"by {F['flag_pr6707_vs_hd69013']} mA, within the combined EW error of {F['pr6707_err']} mA",
        "agrees": f"our line-by-line comparison agrees for {F['flag_above_hd69013']} features",
        "recorded": f"but {F['n_prior']} were already recorded as such",
        "hddet": f"The control roAp star HD 69013 is detected in {F['tess_hd']} of its sectors",
        "dr3teff": f"GALAH DR3 gives the flagship Teff = {F['flag_dr3_teff']} K",
        "k1": f"whose {F['k1_n_spectra']} other spectra give z >= {F['k1_min_z']}",
        "sample": ("Renson 28270 is not listed in the entry's results.json (HD 69013 is), so it may lie outside that 104-star sample"
                   if (not F["r28_listed"] and F["hd69_listed"]) else "IMPOSSIBLE"),
        "beats": f"beats {F['flag_nd_beats']} reference stars in Nd III 5852",
        "eu5": "is the largest of the five stars compared",
        "eutop": f"{F['eu_top_star']} in Track A1 is stronger still ({F['eu_top_excess']} mA)",
        "hotter": f"the reference stars are {F['refs_hotter']} K hotter",
        "flagsp": f"GALAH DR4 flags these parameters (flag_sp = {F['flag_flag_sp']}; {F['n_flagged']} of {F['n_params']} stars compared here carry a nonzero flag)",
        "uncat": f'"Previously uncatalogued" holds for {F["n_no_prior"]}',
        "pix": "within 1 TESS pixel (21 arcsec) of the star",
        "below": f"TYC 5607-741-1 has only {bm_n} matched normal stars (rule minimum 15) and is reported separately: partial, {bm_k}",
        "unusable": f"S{F['tess_unusable'][0]} has no usable flux in the cutout",
        "nb": 'no other Gaia DR3 source with G < 16 within 60"',
        "k2": f"Gaia DR3 RV variability (p < 0.01) flags {', '.join(F['k2_flagged'])}",
        "grid": f"({F['grid_n']} spectra share it)",
        "euonly": f"only {', '.join(F['eu_only'])} fails on Eu II 6645 alone",
        **{f"fail:{n}": f"{n} (Eu II 6645 z = {ER[n]}) {F['fail_text'][n]}" for n in F["notrep_names"]},
    }
    F["title"] = (f"Re-test: BPS CS 22959-0126's REE lines and 11.15-min signal reproduced; one GALAH Ap star has "
                  f"stronger Nd/Pr III; {F['n_prior']} on record")
    assert 8 <= len(F["title"]) <= 140
    F["fm"] = {  # must appear inside the front matter
        "title": F["title"],
        "sum1": f"11.15-min signal on its TESS pixel in {F['tess_det']} usable sectors",
        "sum2": f"Track A1: robust {F['n_robust']} of {F['n_measurable']}, not reproduced {F['n_notrep']}",
        "sum3": f"{F['n_prior']} already on record",
        "ev1": f"Eu II 6645 z = {F['flag_eu_z_range']}, Nd III 5852 z = {F['flag_nd5852_z_range']}",
        "ev2": f"in {F['tess_det']} usable TESS sectors (S/N {F['tess_snr']}), {F['ph']['pix']}",
        "ev3": f"exceeds roAp HD 69013's in {F['flag_above_hd69013']} REE features (Pr III 6707 within errors)",
        "ev4": f"({F['r28270_nd5852_excess']} vs {F['flag_nd5852_excess']} mA) and in all three Pr features under every continuum",
        "ev5": f"the reference stars are {F['refs_hotter']} K hotter in GALAH DR4",
        "ev6": f"robust {F['n_robust']}, partial {F['n_partial']}, not reproduced {F['n_notrep']}",
        "ev7": f"{F['ph']['euonly']}; HD 161707 and HD 182178 also lack an Nd III 5852 excess",
        "ev8": f"their Eu II excesses ({F['notrep_eu_excess']} mA) are below the test's {F['ew90_eu']} mA detection level",
        "ev9": f"{F['n_prior']}: {F['prior_dr3']} with [La, Ce, Nd or Eu/Fe] >= +1.0 (flag 0) in GALAH DR3",
        "ev10": f"(DR3 [Sm/Fe] {F['flag_sm']})",
        **{f"pt{i}": f"[{p[0]}, {p[1]}]" for i, p in enumerate(F["plot_targets"] + F["plot_flag"] + F["plot_refs"])},
    }
    assert all(F["fail_text"][n].count("Nd III 5852") for n in ("HD 161707", "HD 182178"))
    return F


def strings(F):
    """every number the page quotes, as it must appear on the page"""
    out = [F[k] for k in ("n_measurable", "n_robust", "n_partial", "n_notrep", "flag_above_hd69013",
                          "flag_pr6707_vs_hd69013", "flag_pr7782_vs_hd69013", "flag_eu_excess", "refs_eu_excess_max",
                          "flag_nd5852_excess", "r28270_nd5852_excess", "refs_nd5852_range", "null_any", "tess_det",
                          "tess_snr", "tess_amp", "tess_f", "tess_null", "tess_hd", "tess_hd_snr", "n_prior",
                          "prior_dr3", "flag_sm", "flag_nd5852_z_range", "flag_eu_z_range") if F.get(k)]
    for r in F["rows"] + F["refrows"]:
        out.append(" | ".join(r))
    out += [F["k1_n_spectra"], F["k1_min_z"], F["notrep_eu_zmax"], F["n_no_prior"]]
    out += [F[k] for k in ("flag_nd_beats", "flag_teff", "refs_hotter", "r28270_teff", "grid_tmax", "grid_n", "ew90_eu",
                           "notrep_eu_excess", "notrep_ew_vs_entry", "flag_dr3_teff")]
    out += list(F["ph"].values()) + F["table_rows"] + [F["eu_top_excess"], F["flag_flag_sp"]]
    for r in F["tess_rows"]:
        out.append(" | ".join(str(x) for x in r))
    for n in F["notrep_names"] + F["partial_names"]:
        out.append(F["eu_z_ranges"][n])
    return out


if __name__ == "__main__":
    F = compute(sys.argv[1])
    page = Path(sys.argv[2]).read_text(encoding="utf-8")
    parts = page.split("---\n")
    fm, body = parts[1], "---\n".join(parts[2:])
    checks = [(x, body) for x in strings(F)] + [(x, fm) for x in F["fm"].values()]
    bad = [x for x, where in checks if x not in where]
    print(f"{len(checks) - len(bad)} of {len(checks)} numbers and phrases found (front matter and body checked separately)")
    if bad:
        print("MISSING:", *bad, sep="\n  ")
        sys.exit(1)
    print("PASS")
