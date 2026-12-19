"""Collect every quoted number of both tiles into results.json. No images, standard library only.

usage: collect.py <proc_t1> <proc_t3> <blind_key.json> <blind_verdicts.json> <known.json> <known_match.json> <out.json>
known.json: {"T1-1": "JPB16", ...} for links identified with a known object. Links are numbered per tile in order of joint S/N, as in checks.json.
"""
import json
import sys

DET = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]
CUT, LOW = 12.0, 10.0


def ok(r, cut):
    return r["joint"] >= cut and r["dmag"] < 0.75 and min(r["sn"]) >= 5


def main():
    p1, p3, keyf, verf, knownf, kmf, out = sys.argv[1:8]; J = lambda f: json.load(open(f)); known = J(knownf); key, ver = J(keyf), J(verf); R = dict(cut=CUT, tiles={}, links=[], known_match=J(kmf))
    for T, P in (("T1", p1), ("T3", p3)):
        ap = J(f"{P}/aperture_corr.json")["summary"]; C = J(f"{P}/completeness.json"); L = J(f"{P}/links.json"); K = J(f"{P}/checks.json"); lw = {l["link"]: l for l in J(f"{P}/lw.json")["links"]}; n3 = [[round(r["joint"], 2) for r in J(f"{P}/links_off{s}.json") if ok(r, LOW)] for s in range(1, 63)]
        dist, raw = J(f"{P}/dist.json"), J(f"{P}/raw.json"); assert all(abs(a["joint"] - b["joint"]) < 1e-9 and abs(a["joint"] - c["joint"]) < 1e-9 for a, b, c in zip(K, dist, raw)) and len(K) == len(dist) == len(raw)
        near = lambda q: any(abs(q["ra"][1] - k["ra"][1]) * 0.98 < 1 / 3600 and abs(q["dec"][1] - k["dec"][1]) < 1 / 3600 for k in K)  # noqa: E731  a real link seen again in an injected image
        held = [[round(q["joint"], 2), [round(h, 4) for h in q["held"]]] for t in (1, 2) for q in J(f"{P}/checks_inj{t}.json") if q["joint"] < 35 and not near(q)]
        inj = {t: len(J(f"{P}/inject{t}.json")) for t in (1, 2)}
        stop = [r[3] for r in C["rows"] if 28 <= r[0] + ap["median"] < 29 and r[2] >= 8]
        R["tiles"][T] = dict(files=sum(len(J(f"{P}/{d}_meta.json")["files"]) for d in DET), aperture_corr=ap, links_at_cut=sum(ok(r, CUT) for r in L), links_10_to_12=[round(r["joint"], 2) for r in L if ok(r, LOW) and r["joint"] < CUT], passed_checks=sum(r["accepted"] for r in K), rejected=[dict(r, dist=d["dist"], dist_linker=r["dist"], dist_lo=d["lo"], dist_hi=d["hi"], raw_sn=w["sn"], mag=w["mag"]) for r, d, w in zip(K, dist, raw) if not r["accepted"]], heldout_injected=held,
                             null_shuffle=[round(r["joint"], 2) for r in J(f"{P}/links_shuffle.json") if ok(r, LOW)], null_flip=[round(r["joint"], 2) for r in J(f"{P}/links_flip.json") if ok(r, LOW)], null3=n3, injected=sum(inj.values()), stop_rule=[sum(stop), len(stop)],
                             completeness={k: C[k] for k in ("all", "on_detector_middle_epoch", "eight_exposures_per_epoch", "unmatched", "distance_ratio")}, masked=[J(f"{P}/{d}_meta.json")["masked_frac"] for d in DET])
        for i, (r, dd, rw) in enumerate(x for x in zip(K, dist, raw) if x[0]["accepted"]):
            n = f"{T}-{i + 1}"; item = [q for q, v in key.items() if v[0] == "real" and v[1].replace("\\", "/").endswith(f"{P.replace(chr(92), '/').rstrip('/')}#{i}")]; assert len(item) == 1, (n, item)
            R["links"].append(dict(id=n, tile=T, known=known.get(n), detectors=[w[0] for w in r["who"]], mjd=r["t"], ra=r["ra"], dec=r["dec"], dist=dd["dist"], dist_linker=r["dist"], dist_lo=dd["lo"], dist_hi=dd["hi"], raw_sn=rw["sn"], raw_exposures=rw["exposures"], joint=r["joint"], sn=r["sn"], rms=r["rms"], chi2rate=r["chi2rate"], held_out=r["held"], forced_joint=r["forced_joint"], forced_sn=r["forced_sn"],
                                   offpath_max=r["offpath_max"], n_offpath=r["noff"], mag=[m - ap["median"] if m else None for m in r["mag_psf"]], magerr=r["magerr"], exposures=r["exposures"], static_sigma=r["static_sigma"], lw={q: lw[i + 1][q] for q in ("sn", "sn_epoch", "displaced_max", "detected") if q in lw[i + 1]}, blind_item=item[0], blind_pass=ver[item[0]]))
    R["blind"] = {k: [sum(ver[q] for q, v in key.items() if v[0] == k), sum(v[0] == k for v in key.values())] for k in ("real", "injected", "blank")}
    json.dump(R, open(out, "w"), indent=1)
    for T, t in R["tiles"].items():
        h = [v for x in t["null3"] for v in x]; print(T, "at cut", t["links_at_cut"], "passed", t["passed_checks"], "shuffle/flip at 12:", sum(v >= CUT for v in t["null_shuffle"]), sum(v >= CUT for v in t["null_flip"]), "null3 at 10:", len(h), "highest", max(h, default=None), "at 12:", sum(v >= CUT for v in h), "stop", t["stop_rule"], "m50", t["completeness"]["on_detector_middle_epoch"]["m50"], t["completeness"]["eight_exposures_per_epoch"]["m50"])
    for l in R["links"]:
        print(l["id"], l["known"], "d", round(l["dist"], 1), "S/N", round(l["joint"], 1), round(l["forced_joint"], 1), "AB", [m and round(m, 2) for m in l["mag"]], "held", [round(h, 3) for h in l["held_out"]], "LW", round(l["lw"]["sn"], 1), l["lw"]["detected"], "blind", l["blind_pass"])
    print(R["blind"])


if __name__ == "__main__":
    main()
