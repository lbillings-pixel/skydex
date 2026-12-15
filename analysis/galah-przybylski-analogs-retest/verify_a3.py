#!/usr/bin/env python3
"""Recompute every headline number of the GALAH DR4 re-test of the Przybylski-analog claims (Skydex entries
galah-dr4-four-przybylski-star-analogs and galah-dr4-seven-przybylski-star-analogs) from the attached tables.

Standard library only, offline, < 5 s:  python3 verify.py [attachments folder] [entry .md ...]
Inputs: a3_C1_p90.json, a3_C2_p80.json, a3_C3_lin.json (one per continuum), a3_summary.json.
With entry pages, each page's quoted numbers are checked against the recomputed values (PASS/FAIL); exit 1 on FAIL.

Rules (pre-registration amendments A2/A3): under each continuum a REE feature holds if z >= 5 against the 30-star
narrow ensemble, z >= 5 against the 100-star broad ensemble and the excess is centred within 0.15 A of the line(s);
a star is reproduced if Eu II 6645, Nd III 5852 and at least one Pr feature hold. "robust" = reproduced under all
three continua, "partial" = under one or two. Classification per continuum: extreme if the excess (EW - narrow
median) exceeds every one of the 4 fixed REE-strong reference Ap stars in Nd III 5852 and in >= 1 Pr feature;
label "analog_extreme" (all three), "comparable_to_strong_REE_Ap" (none) or "mixed".
"""
import json
import statistics as st
import sys
from pathlib import Path

CONT = ("C1_p90", "C2_p80", "C3_lin")
LINES = {"NdIII_5677": [5677.18], "NdIII_5802": [5802.54], "NdIII_5852": [5851.54], "PrNdIII_5844": [5844.41, 5845.02],
         "PrIII_6707": [6706.70], "PrIII_7782": [7781.98], "CeII_4774": [4773.94], "EuII_6645": [6645.10]}
PR = ("PrNdIII_5844", "PrIII_6707", "PrIII_7782")


def robust(xs):
    m = st.median(xs)
    return m, 1.4826 * st.median([abs(x - m) for x in xs])


def score(f):
    out = {}
    for k, v in f.items():
        mn, sn = robust(v["narrow_ews"])
        mb, sb = robust(v["broad_ews"])
        z = (v["ew"] - mn) / (sn ** 2 + v["err"] ** 2) ** 0.5
        zb = (v["ew"] - mb) / (sb ** 2 + v["err"] ** 2) ** 0.5
        cen_ok = v["centroid"] is not None and k in LINES and min(LINES[k]) - 0.15 <= v["centroid"] <= max(LINES[k]) + 0.15
        out[k] = {"z": z, "z_broad": zb, "excess": v["ew"] - mn, "holds": k in LINES and z >= 5 and zb >= 5 and cen_ok,
                  "cen_off": (v["centroid"] - st.mean(LINES[k])) if (k in LINES and v["centroid"] is not None) else None}
    return out


def reproduced(s):
    h = lambda k: k in s and s[k]["holds"]  # noqa: E731
    return h("EuII_6645") and h("NdIII_5852") and any(h(k) for k in PR)


def compute(folder):
    D = Path(folder)
    T = {c: json.load(open(D / f"a3_{c}.json", encoding="utf-8")) for c in CONT}
    S = json.load(open(D / "a3_summary.json", encoding="utf-8"))
    res = {"summary": S, "targets": {}, "controls": {}, "reference": {}}
    for c in CONT:
        t = T[c]
        ref = {r["name"]: score(r["features"]) for r in t["reference"]}
        refmax = {k: max(s[k]["excess"] for s in ref.values()) for k in ("NdIII_5852",) + PR}
        res["reference"][c] = {"scores": ref, "max": refmax, "reproduced": {n: reproduced(s) for n, s in ref.items()}}
        rows = {}
        for fe in ("NdIII_5852", "EuII_6645"):
            r = [x for x in t["injection"] if x["feature"] == fe]
            ews = sorted({x["ew_in"] for x in r})
            fr = {e: sum((x["z"] or 0) >= 5 and (x["z_broad"] or 0) >= 5 for x in r if x["ew_in"] == e) / sum(x["ew_in"] == e for x in r) for e in ews}
            rows[fe] = {"EW90": min([e for e in ews if fr[e] >= 0.9], default=None), "frac": fr,
                        "ratio": [st.median([x["ew_rec"] / e for x in r if x["ew_in"] == e]) for e in ews]}
        res["controls"][c] = {
            "null_n": len(t["null"]), "null_rep": sum(x["reproduced"] for x in t["null"]),
            "am_n": len(t["ams"]), "am_rep": sum(1 for a in t["ams"] if a["reproduced"]),
            "ap_n": len(t["pcs"]), "ap_rep": [p["name"] for p in t["pcs"] if p["reproduced"]],
            "hd69013": next(p["reproduced"] for p in t["pcs"] if p["sobject_id"] == 171207004601331),
            "extra_pcs": {e["name"]: reproduced(score(e["features"])) for e in t["extra_pcs"]}, "injection": rows}
        twins = {x["target"]: x for x in t["claimed_twins"]}
        for tg in t["targets"]:
            s = score(tg["features"])
            ext = s["NdIII_5852"]["excess"] > refmax["NdIII_5852"] and any(k in s and s[k]["excess"] > refmax[k] for k in PR)
            d = res["targets"].setdefault(tg["name"], {"per": {}})
            d["per"][c] = {"scores": s, "reproduced": reproduced(s), "extreme": ext, "twin": twins[tg["name"]],
                           "n_holds": sum(1 for k in LINES if k in s and s[k]["holds"])}
    for name, d in res["targets"].items():
        n_rep = sum(d["per"][c]["reproduced"] for c in CONT)
        n_ext = sum(d["per"][c]["extreme"] for c in CONT)
        d["n_rep"] = n_rep
        d["status"] = "robust" if n_rep == 3 else "partial" if n_rep else "not_reproduced"
        d["label"] = ("not_reproduced" if not n_rep else "analog_extreme" if n_ext == 3 else
                      "comparable_to_strong_REE_Ap" if n_ext == 0 else "mixed")
        d["n_extreme"] = n_ext
        d["info"] = S["targets"][name]
    return res


def report(res):
    S = res["summary"]
    print("A3 stage-1 gate:", "PASS" if S["gate"]["stage1_pass"] else "FAIL")
    for c in CONT:
        k = res["controls"][c]
        print(f"[{c}] HD 69013 reproduced={k['hd69013']}; null {k['null_rep']} of {k['null_n']}; Am {k['am_rep']} of {k['am_n']}; "
              f"Ap reproduced {len(k['ap_rep'])} of {k['ap_n']}; extra PCs {k['extra_pcs']}; "
              f"EW90 Nd III {k['injection']['NdIII_5852']['EW90']} / Eu II {k['injection']['EuII_6645']['EW90']} mA")
        print(f"      reference max excess (mA): " + ", ".join(f"{f} {v:.0f}" for f, v in res["reference"][c]["max"].items()))
    for name, d in res["targets"].items():
        i = d["info"]
        print(f"\n{name} (#{i['set']}): {d['status']} ({d['n_rep']}/3 continua), label {d['label']}; K2 flags {i['k2_flags'] or 'none'}")
        for c in CONT:
            p = d["per"][c]
            s = p["scores"]
            print(f"   {c}: reproduced={p['reproduced']} extreme={p['extreme']} | " + "  ".join(
                f"{k} z {s[k]['z']:.1f}/{s[k]['z_broad']:.1f} x {s[k]['excess']:.0f}{'*' if s[k]['holds'] else ''}"
                for k in ("EuII_6645", "NdIII_5852", "PrNdIII_5844", "PrIII_6707", "PrIII_7782", "BaII_6497", "BaII_5854", "OI_7774") if k in s)
                + f" | twin rep={p['twin']['reproduced']} holds={p['twin']['n_holds']} dEu={p['twin']['eu6645_target_minus_twin_mA']}")


def rng(vals, f="{:.0f}"):
    vals = [v for v in vals if v is not None]
    a, b = f.format(min(vals)), f.format(max(vals))
    return a if a == b else (f"{a} to {b}" if min(vals) < 0 else f"{a}-{b}")


LAB = {"EuII_6645": "Eu II 6645", "PrNdIII_5844": "Pr/Nd III 5844", "PrIII_6707": "Pr III 6707", "PrIII_7782": "Pr III 7782"}


def facts(res, which):
    """Every number quoted on the follow-up page for one parent ("1712" or "1749"), as the exact text the page uses."""
    F = {}
    T = {n: d for n, d in res["targets"].items() if d["info"]["set"] == which}
    N = len(T)
    C1 = "C1_p90"
    k = res["controls"]
    assert all(k[c]["null_rep"] == 0 and k[c]["am_rep"] == 0 and k[c]["hd69013"] for c in CONT)
    F["controls"] = f"0 of {k[C1]['null_n']} null stars and 0 of {k[C1]['am_n']} Am stars pass under any of the three continua"
    F["hd69013"] = "HD 69013 (roAp) passes under all three"
    tic = sum(k[c]["extra_pcs"]["TIC 167695608"] for c in CONT)
    F["tic"] = f"TIC 167695608 passes under {tic} of 3"
    ew90 = [k[c]["injection"][f]["EW90"] for c in CONT for f in ("NdIII_5852", "EuII_6645")]
    F["ew90"] = f"EW90 = {rng(ew90)} mA"
    ratios = [r for c in CONT for f in ("NdIII_5852", "EuII_6645") for r in k[c]["injection"][f]["ratio"]]
    F["ratio"] = f"recovered at {min(ratios) * 100:.0f}-{max(ratios) * 100:.0f}% of their strength"
    extra = sorted(set(sum((k[c]["ap_rep"] for c in CONT), [])) - set(k[C1]["ap_rep"]))
    F["ref_pass"] = f"{len(k[C1]['ap_rep'])} of {k[C1]['ap_n']} measured catalogued Ap stars"
    if extra:
        F["ref_extra"] = f"{', '.join(extra)} also passes under another continuum but is not in the fixed reference set"
    rob = [n for n, d in T.items() if d["status"] == "robust"]
    par = [n for n, d in T.items() if d["status"] == "partial"]
    non = [n for n, d in T.items() if d["status"] == "not_reproduced"]
    F["robust"] = f"robust in {len(rob)} of {N}"
    F["partial"] = "; ".join(f"{n} partial ({T[n]['n_rep']} of 3)" for n in par) if par else "none partial"
    if non:
        F["notrep"] = ", ".join(non)
    Sm = res["summary"]
    F["measurable"] = (f"Only {Sm['ap_measurable']} of {Sm['ap_in_galah_6000_9000K']} catalogued Ap stars in GALAH at "
                       f"6,000-9,000 K have enough matched normal stars to be measured; we used the {k[C1]['ap_n']} with the highest S/N")
    labels = {d["label"] for d in T.values() if d["status"] != "not_reproduced"}
    assert labels == {"comparable_to_strong_REE_Ap"}
    assert all(not d["per"][c]["extreme"] for d in T.values() for c in CONT)
    F["none_extreme"] = "none exceeds every reference star in Nd III 5852 and a Pr feature under any continuum"
    rs = res["reference"][C1]["scores"]
    F["ref_nd"] = f"{rng([s['NdIII_5852']['excess'] for s in rs.values()])} mA"
    sc = {n: d["per"][C1]["scores"] for n, d in T.items()}
    repC1 = [n for n, d in T.items() if d["per"][C1]["reproduced"]]
    F["tg_nd"] = f"{rng([sc[n]['NdIII_5852']['excess'] for n in T])} mA"
    oi = {n: s["OI_7774"]["z"] for n, s in sc.items() if "OI_7774" in s}
    eoi = [T[n]["info"]["parent_claims"]["oi_snr"] for n in oi if T[n]["info"]["parent_claims"]["oi_snr"] is not None]
    F["oi"] = f"O I 7772-7775 z = {rng(list(oi.values()), '{:.1f}')} (entry: {rng(eoi, '{:.1f}')} sigma)"
    n67 = sum(1 for n in T if "PrIII_6707" in sc[n] and sc[n]["PrIII_6707"]["holds"])
    F["pr6707"] = f"Pr III 6707 holds in {n67} of {N}"
    tw = [sum(d["per"][c]["twin"]["n_holds"] for c in CONT) for d in T.values()]
    assert sum(tw) == 0 and not any(d["per"][c]["twin"]["reproduced"] for d in T.values() for c in CONT)
    F["twins"] = f"0 of {N} claimed twins show any REE line under any continuum"
    ru = [d["info"]["gaia_dr3_ruwe"] for d in T.values()]
    F["ruwe"] = f"Gaia DR3 RUWE {rng(ru, '{:.2f}')}"
    rvf = [n for n, d in T.items() if d["info"]["k2_flags"]]
    rvp = min((d["info"]["gaia_dr3_rv_chisq_pvalue"], n) for n, d in T.items() if d["info"]["gaia_dr3_rv_chisq_pvalue"] is not None)
    F["rvflag"] = ((", ".join(rvf) + f" ({len(rvf)} of {N}) have Gaia DR3 RV chi-square p < 0.01") if rvf else
                   f"no Gaia DR3 RV chi-square p < 0.01 (lowest {rvp[0]:.4f}, {rvp[1]})")
    if which == "1712":
        t = sc["TYC 5417-664-1"]
        b3 = [T["TYC 5417-664-1"]["per"][c]["scores"]["BaII_6497"]["z"] for c in CONT]
        F["ba"] = (f"TYC 5417-664-1 Ba II 6497 z = {rng(b3, '{:.1f}')} and Ba II 5854 z = {t['BaII_5854']['z']:.1f} "
                   f"(entry: median Ba II {T['TYC 5417-664-1']['info']['parent_claims']['ba_snr']:.1f} sigma)")
        e = T["TYC 8894-243-1"]["per"]
        F["weak"] = (f"TYC 8894-243-1 Eu II 6645 z = {e['C1_p90']['scores']['EuII_6645']['z']:.1f}, "
                     f"{e['C2_p80']['scores']['EuII_6645']['z']:.1f} and {e['C3_lin']['scores']['EuII_6645']['z']:.1f}")
    else:
        bz = {n: s["BaII_6497"]["z"] for n, s in sc.items() if "BaII_6497" in s and T[n]["info"]["parent_claims"]["ba_snr"] is not None}
        eb = [T[n]["info"]["parent_claims"]["ba_snr"] for n in bz]
        F["ba"] = f"Ba II 6497 z = {rng(list(bz.values()), '{:.1f}')} (entry: {rng(eb, '{:.1f}')} sigma, {len(bz)} stars)"
        u2 = T["UCAC4 251-052277"]["per"]
        o2 = [u2[c]["scores"][f]["cen_off"] for c in CONT for f in ("EuII_6645", "NdIII_5852", "PrIII_7782") if u2[c]["scores"][f]["holds"]]
        F["u251"] = f"UCAC4 251-052277 passes with excess centroids up to {max(o2):+.3f} A from the lines, as close to the limit"
        u = T["UCAC4 566-009455"]
        us = {c: u["per"][c]["scores"] for c in CONT}
        offs = [us[c]["NdIII_5852"]["cen_off"] for c in CONT]
        nz = {c: us[c]["NdIII_5852"]["z"] for c in CONT}
        # "fails only on Nd III 5852": under every continuum Eu II 6645 and a Pr feature hold, Nd III 5852 does not
        assert all(us[c]["EuII_6645"]["holds"] and any(f in us[c] and us[c][f]["holds"] for f in PR)
                   and not us[c]["NdIII_5852"]["holds"] for c in CONT)
        assert all(abs(o) > 0.15 for o in offs)  # off-centre under every continuum
        lowz = [c for c in CONT if nz[c] < 5]  # narrow-ensemble z, as in the Measured table
        cn = lambda c: c.split("_")[0]  # noqa: E731
        lowtxt = "; ".join(f"z {nz[c]:.1f} under {cn(c)}" for c in lowz)
        F["u566_tiny"] = "UCAC4 566-009455 fails only on Nd III 5852 (off-centre" + (f"; {lowtxt})" if lowz else ")")
        F["u566"] = (f"Nd III 5852 excess is centred {rng(offs, '{:.3f}')} A from the line (tolerance 0.15 A)"
                     + (f", and its z is {' and '.join(f'{nz[c]:.1f} under {cn(c)}' for c in lowz)}" if lowz else ""))
        held = [LAB[f] for f in ("EuII_6645", "PrNdIII_5844", "PrIII_6707", "PrIII_7782")
                if all(f in us[c] and us[c][f]["holds"] for c in CONT)]
        F["u566_held"] = (", ".join(held[:-1]) + " and " + held[-1]) if len(held) > 1 else held[0]
        F["u566_short"] = (f"UCAC4 566-009455 fails narrowly ({', '.join(held)} excess present; Nd III 5852 excess "
                           f"off-centre by {rng([abs(o) for o in offs], '{:.3f}')} A, z = {rng(list(nz.values()), '{:.1f}')})")
        h = T["HD 314622"]["per"]
        x = [h[c]["scores"]["PrIII_7782"]["excess"] - res["reference"][c]["max"]["PrIII_7782"] for c in CONT]
        y = [h[c]["scores"]["PrIII_6707"]["excess"] - res["reference"][c]["max"]["PrIII_6707"] for c in CONT]
        assert min(x) > 0 and min(y) > 0
        nd = [(h[c]["scores"]["NdIII_5852"]["excess"], sorted(s["NdIII_5852"]["excess"] for s in res["reference"][c]["scores"].values())) for c in CONT]
        nbeat = [sum(v > r for r in refs) for v, refs in nd]
        assert all(v < refs[-1] for v, refs in nd)
        F["hd314622"] = (f"HD 314622 exceeds every reference star in Pr III 7782 (by {rng(x)} mA) and Pr III 6707 (by {rng(y)} mA) "
                         f"under all three continua; in Nd III 5852 it exceeds {rng(nbeat)} of the 4, depending on the continuum")
        F["hd314622_short"] = "HD 314622 exceeds them in two Pr III lines but not in Nd III 5852"
    OTHER = {"NdIII_5677": "Nd III 5677", "NdIII_5802": "Nd III 5802", "CeII_4774": "Ce II 4774", "EuII_6645": "Eu II 6645"}
    parts, quiet = [], []
    for f, lab in OTHER.items():
        hits = []
        for n, d in T.items():
            m = [d["per"][c]["scores"][f]["excess"] - max(r[f]["excess"] for r in res["reference"][c]["scores"].values() if f in r)
                 for c in CONT if f in d["per"][c]["scores"]]
            npos = sum(x > 0 for x in m)
            if npos:
                hits.append(f"{n} ({'by ' + rng(m) + ' mA under all three continua' if npos == len(m) == 3 else f'under {npos} of 3 continua'})")
        (parts.append(f"in {lab}: " + ", ".join(hits)) if hits else quiet.append(lab))
    F["other_lines"] = ("In REE lines our extreme test does not use, stars that exceed every reference star: " + "; ".join(parts) +
                        (f"; none in {', '.join(quiet)}" if quiet else "")) if parts else \
        f"In REE lines our extreme test does not use ({', '.join(OTHER.values())}) none of these stars exceeds every reference star under any continuum"
    tw = {}
    for n, d in res["targets"].items():
        tw.setdefault(d["info"]["claimed_twin"], []).append(n)
    shared = [(t, ns) for t, ns in tw.items() if len(ns) > 1 and any(x in T for x in ns)]
    if shared:
        F["shared_twin"] = "; ".join(f"{' and '.join(ns)} have the same claimed twin (GALAH {t})" for t, ns in shared)
    rows = []
    for n, d in T.items():
        s, pc = sc[n], d["info"]["parent_claims"]
        z = lambda f: f"{s[f]['z']:.1f}" if f in s else "-"  # noqa: E731
        en = lambda v: "-" if v is None else f"{v:.1f}".replace("-0.0", "0.0")  # noqa: E731
        ba = "BaII_6497"
        rows.append(f"| {n} | {d['n_rep']} of 3 | {z('EuII_6645')} | {z('NdIII_5852')} | {z('PrNdIII_5844')} | {z('PrIII_6707')} ({en(pc['pr3_6706_snr'])}) | "
                    f"{z('PrIII_7782')} | {s['NdIII_5852']['excess']:.0f} | {d['per'][C1]['twin']['eu6645_target_minus_twin_mA']:.0f} "
                    f"({'-' if pc['eu_6645_dew_ma'] is None else format(pc['eu_6645_dew_ma'], '.0f')}) | {z(ba)} ({en(pc['ba_snr'])}) | {z('OI_7774')} ({en(pc['oi_snr'])}) |")
    for n, s in rs.items():
        z = lambda f: f"{s[f]['z']:.1f}" if f in s else "-"  # noqa: E731
        nrep = sum(res["reference"][c]["reproduced"][n] for c in CONT)
        ba = "BaII_6497"
        rows.append(f"| {n} | {nrep} of 3 | {z('EuII_6645')} | {z('NdIII_5852')} | {z('PrNdIII_5844')} | {z('PrIII_6707')} | "
                    f"{z('PrIII_7782')} | {s['NdIII_5852']['excess']:.0f} | - | {z(ba)} | {z('OI_7774')} |")
    F["table"] = "\n".join(rows)
    return F


if __name__ == "__main__":
    here = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    res = compute(here)
    report(res)
    pages = sys.argv[2:]
    if pages:
        bad = 0
        for p in pages:
            txt = Path(p).read_text(encoding="utf-8")
            which = "1712" if "parent: galah-dr4-four-przybylski-star-analogs" in txt else "1749"
            print(f"\nChecks against {Path(p).name} (#{which}):")
            for key, val in facts(res, which).items():
                ok = val in txt
                bad += not ok
                print(f"  {'PASS' if ok else 'FAIL'}  {key}" + ("" if ok else f": {val!r}"))
        print(f"\nverify.py: {'all PASS' if not bad else str(bad) + ' FAIL'}")
        sys.exit(1 if bad else 0)
    print("verify.py: done")
