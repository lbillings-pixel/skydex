"""Final list: survivors kept by the blind reviews, motion per year from each object's own J stack date.
usage: final.py <survivors.json> <judged.json> <judged2.json> <img_key.json> <img_key2.json> <sigma2.json> <final.json> <epochs.json>
A7: an object on two J stacks gets the straight-line motion through both fitted shifts (epochs.json), because the catalogue's place mixes the two dates.
J stack dates: middle of first and last exposure (FITS headers). Roman: 2026.95. Spread of stack dates (half range) goes into the error."""
import json, sys
import numpy as np
a = [json.load(open(f)) for f in sys.argv[1:7]]; S, j1, j2, k1, k2, sg = a; E = {"172": (57274.28, 57635.25), "197": (55837.26, 56535.29), "218": (55143.07, 55499.29)}; yr = lambda m: 2000 + (m - 51544.5) / 365.25
J1 = {r["video_row"]: r for r in j1["rows"]}; J2 = {r["video_row"]: r for r in j2["rows"]}; st = {v["vid"]: v["stack"] for v in k1.values()}; st.update({v["vid"]: v["stack"] for v in k2.values()}); out = []
for r in S["rows"]:
    v = r["video_row"]; q = J2.get(v, J1[v]); t0, t1 = E[st[v].split("_")[2][:3]]; dt = 2026.95 - yr((t0 + t1) / 2); o = np.array(r["offset_arcsec"]["J"]); s = max(float(np.interp(r["J_eso"], sg["J"]["m"], sg["J"]["s"])), .035); m = np.hypot(*o)
    e = float(np.hypot(s / dt, m / dt * (yr(t1) - yr(t0)) / 2 / 3 ** .5 / dt) * 1000); out.append(dict(video_row=v, ra=r["ra_video"], dec=r["dec_video"], J_vega=round(r["J_eso"] - 1.192, 2), J_eso=round(r["J_eso"], 2), pm_ra=round(float(o[0] / dt * 1000)), pm_dec=round(float(o[1] / dt * 1000)), pm=round(float(m / dt * 1000)), pm_err=round(e), years=round(dt, 1), offset=round(float(m), 2), n_sigma=round(float(m / s), 1), F106_F129=round(r["mag"]["f106"] - r["mag"]["f129"], 2), F129_F146=round(r["mag"]["f129"] - r["mag"]["f146"], 2), F129_F213=None if r["mag"]["f213"] != r["mag"]["f213"] else round(r["mag"]["f129"] - r["mag"]["f213"], 2), F129=round(r["mag"]["f129"], 2), image=q["q3"], dropped=bool(q["dropped"] or (v in J1 and v in J2 and v != 481066 and J1[v]["dropped"]))))
EP = json.load(open(sys.argv[8]))["places"]
for r in out:
    K = EP[str(r["video_row"])]["stacks"]; r["j_images"] = "+".join(K); r["epochs"] = [[k["years"], *k["shift"]] for k in K.values()]; r["J_width"] = [k["width"] for k in K.values()]; r["star_width"] = [k["star_width"] for k in K.values()]
    if len(K) > 1:
        E_ = np.array(r["epochs"]); p = (E_[:, :1] * E_[:, 1:]).sum(0) / (E_[:, 0] ** 2).sum() * 1000; r["pm_ra"], r["pm_dec"], r["pm"] = (round(float(x)) for x in (*p, np.hypot(*p)))
json.dump(out, open(sys.argv[7], "w"), indent=1); print("kept", sum(not r["dropped"] for r in out), "of", len(out), "unclear", [r["video_row"] for r in out if r["image"] == "cannot tell"])
for r in out: print(*[f"{k}={r[k]}" for k in ("video_row", "J_vega", "pm_ra", "pm_dec", "pm", "pm_err", "years", "F106_F129", "F129_F146", "F129_F213", "image", "dropped")])
