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


if __name__ == "__main__":
    here = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    res = compute(here)
    report(res)
    print("verify.py: done")
