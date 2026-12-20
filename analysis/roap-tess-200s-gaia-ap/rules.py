"""The frozen claim rules of docs/prereg.md applied to every class A star and frequency, all outcomes printed.
usage: rules.py <classes.json> <pixels.json> <neighbours.json> <out.json>"""
import json, sys
C, P, N = (json.load(open(p)) for p in sys.argv[1:4]); out = []
for t in sorted({o["tic"] for o in C if o["cls"] == "A"}):
    O = [o for o in C if o["tic"] == t and o["cls"] == "A"]; slow = O[0]["slow"]
    for o in O:
        f = o["f"]; ds = f >= 100 or not slow
        c = next(v for v in P[str(t)]["combined"] if abs(v["f"] - f) < .005); n = next(v for v in N[str(t)]["freqs"] if abs(v["f"] - f) < .005)
        good = sum(abs(v["f"] - f) < .005 and v["p"] < 1e-3 for r in P[str(t)]["sectors"] for v in r.get("freqs", []))
        off = sum(v * v for v in n["mean_offset_arcsec"]) ** .5
        rival = [b for b in n["neighbours"] if b["needed_fraction"] < 1 and (b["dG"] < 0 or b["sigma"] <= n["target_sigma"])]
        r = dict(tic=t, f=f, delta_scuti_rule=ds, pixel_repeat=c["p"] < 1e-3 and len([r for r in P[str(t)]["sectors"] if "freqs" in r]) >= 2, pixel_sectors_below_1e3=good,
                 within_21arcsec=off <= 21, offset_arcsec=round(off, 1), err_arcsec=n["err_arcsec"], target_sigma=n["target_sigma"], no_rival=not rival, rivals=[(b["id"], b["sigma"], b["needed_fraction"]) for b in rival[:4]])
        r["passes"] = all(r[k] for k in ("delta_scuti_rule", "pixel_repeat", "within_21arcsec", "no_rival")); out.append(r); print(r)
print("claimable", sorted({r["tic"] for r in out if r["passes"]}), "not claimable", sorted({r["tic"] for r in out} - {r["tic"] for r in out if r["passes"]})); json.dump(out, open(sys.argv[4], "w"), indent=0)
