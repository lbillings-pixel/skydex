"""Collect every quoted number into results.json (small, no images). usage: collect.py <proc_dir> <blind_key.json> <blind_pass_list> <aperture_corr.json> <completeness.json> <out.json>"""
import json
import sys

DET = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]
CUT = 12.0


def ok(r, cut):
    return r["joint"] >= cut and r["dmag"] < 0.75 and min(r["sn"]) >= 5


def main():
    P, keyf, passed, apf, cf, out = sys.argv[1:7]; ap = json.load(open(apf))["summary"]["median"]; J = lambda f: json.load(open(f"{P}/{f}")); R = dict(cut=CUT, aperture_corr=ap, objects=[], per_detector={}, null3=[])
    for r in J("all_links.json"):
        if not ok(r, CUT):
            continue
        d, i = r["who"][0]; C = [c for c in J(f"{d}_checks.json") if abs(c["joint_filter"] - r["joint"]) < 1e-6]
        assert len(C) == 1 and len({w[0] for w in r["who"]}) == 1; c = C[0]
        R["objects"].append(dict(id=len(R["objects"]) + 1, detector=d, mjd=r["t"], ra=r["ra"], dec=r["dec"], filter_sn=r["sn"], filter_joint=r["joint"], dist=r["dist"], rms=r["rms"], chi2rate=r["chi2rate"],
                                 forced_sn=c["forced_sn"], forced_joint=c["forced_joint"], offpath_max=c["offpath_max"], n_offpath=c["noff"], mag=[v - ap for v in c["mag"]], exposures=[sum(v != 0 for v in c["exposure_sn"][16 * k:16 * k + 16]) for k in range(3)], magerr=c["magerr"], held_out=[h["miss_arcsec"] for h in c["held"]], static_sigma=c["static_peak_sigma"]))
    for d in DET:
        m = J(f"{d}_meta.json"); e = dict(files=len(m["files"]))
        for tag in ("shuffle", "flip"):
            e[tag] = sum(ok(r, 10) for r in J(f"{d}_{tag}_links.json"))
        R["per_detector"][d] = e
    for s in range(1, 63):
        R["null3"].append([round(r["joint"], 2) for r in J(f"all_links_off{s}.json" if s < 3 else f"all_null3_{s}.json") if ok(r, 10)])
    key = json.load(open(keyf)); ps = set(passed.split(",")); R["blind"] = {k: [sum(i in ps for i, v in key.items() if v[0] == k), sum(v[0] == k for v in key.values())] for k in ("real", "injected", "blank")}
    c = json.load(open(cf)); R["completeness"] = dict(bins=c["bins"], m50=c["m50"], cut=c["cut"], unmatched=c["unmatched"])
    json.dump(R, open(out, "w"), indent=1)
    for o in R["objects"]:
        print(o["id"], o["detector"], "d", round(o["dist"], 1), "filter", round(o["filter_joint"], 1), "forced", round(o["forced_joint"], 1), "off max", round(o["offpath_max"], 1), "mag", [round(v, 2) for v in o["mag"]], "held", [round(v, 3) for v in o["held_out"]])
    print(R["per_detector"]); print("null3 trials", len(R["null3"]), "links at 10:", sum(map(len, R["null3"])), "at cut:", sum(v >= CUT for t in R["null3"] for v in t)); print(R["blind"])


if __name__ == "__main__":
    main()
