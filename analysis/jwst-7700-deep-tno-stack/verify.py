"""Recompute the headline numbers of the entry from the attached tables. Standard library only.

usage: python verify.py <attachments dir> <entry.md>
Checks that each number, inside its full sentence, matches the tables. It does not redo the image search.
"""
import json
import math
import sys


def main():
    d, page = sys.argv[1:3]; J = lambda f: json.load(open(f"{d}/{f}", encoding="utf-8")); tx = open(page, encoding="utf-8").read(); _, fm, body = tx.split("---\n", 2)
    R, C, E, D, RM = J("results.json"), J("completeness.json"), J("edge_movers.json"), J("dist_acc.json"), J("raw_movers.json"); bad = 0

    def need(name, where, *texts):
        nonlocal bad
        for t in texts:
            ok = t in where; bad += not ok; print("PASS" if ok else "FAIL", name, "" if ok else "| missing: " + t[:150])

    def true(name, cond):
        nonlocal bad
        bad += not cond; print("PASS" if cond else "FAIL", name)

    O = R["objects"]; f1 = lambda v: f"{v:.1f}"; rng = lambda a, k: f"{min(a):.{k}f}-{max(a):.{k}f}"
    mags = [sum(o["mag"]) / 3 for o in O]; joint = [math.sqrt(sum(s * s for s in o["filter_sn"])) for o in O]; ds = [o["dist"] for o in O]; fs = [o["forced_joint"] for o in O]
    # the acceptance rules, applied again
    true("joint S/N recomputed from the epochs", all(abs(a - o["filter_joint"]) < 1e-6 for a, o in zip(joint, O)))
    true("every candidate passes every cut", len(O) == 5 and all(j >= R["cut"] and min(o["filter_sn"]) >= 5 and o["rms"] < 0.1 and max(o["chi2rate"]) < 11.83 and max(o["held_out"]) < 0.3 for j, o in zip(joint, O)))
    need("claim", fm, "claim: '5 candidate trans-Neptunian objects, not matched to any catalogued object we checked, in one tile of public JWST GO 7700 images. 4-day arcs: distances are approximate and the orbits are not secure. "
         f"F150W2 magnitudes {rng(mags, 1)} (AB), fitted distances {rng(ds, 0)} au, matched-filter S/N {rng(joint, 0)} over three epochs. Not checked against the Minor Planet Center. No known object was recovered as a control. "
         "The observations belong to the GO 7700 team (PI D. Trilling), whose planned survey this tile is part of.'", "claim_type: candidate-detection\nstatus: candidate\n", "name: 'Five candidate faint TNOs in one tile of public JWST GO 7700 images'",
         "short_description: 'Five unconfirmed slow movers near AB 29.5-30 in three epochs of public JWST NIRCam images; 4-day arcs'")
    need("summary: candidates", fm, f"value: '5: AB {rng(mags, 1)}, {rng(ds, 0)} au'\n  dim: 'S/N {rng(joint, 1)} (matched filter), {rng(fs, 1)} (forced photometry)'")
    nexp = sum(v["files"] for v in R["per_detector"].values()); arc = O[0]["mjd"][2] - O[0]["mjd"][0]
    need("summary: data", fm, f"value: '{nexp} public F150W2 calibrated exposures, three epochs over {f1(arc)} days (July 2026), {f1(D['area_arcmin2'])} arcmin2 of detector area'\n  dim: 'one of four tiles; the other three were not searched'")
    nt = len(R["null3"]); al = [v for t in R["null3"] for v in t]; nc = sum(v >= R["cut"] for v in al); ul = 1 - 0.05 ** (1 / nt)
    true("no null link at the cut", nc == 0 and all(v["shuffle"] == 0 and v["flip"] == 0 for v in R["per_detector"].values()) and len(R["per_detector"]) == 8)
    need("summary: false alarms", fm, f"value: '{nc} false links in {nt} displaced-epoch trials at the final cut (below {ul:.2f} per tile at 95%)'\n  dim: 'cut raised from S/N 10 to {R['cut']:.0f} after the results were seen; at 10 the trials gave {len(al)}, highest {f1(max(al))}'")
    B = R["blind"]
    need("summary: blind check", fm, f"value: 'candidates {B['real'][0]}/{B['real'][1]} pass, injected {B['injected'][0]}/{B['injected'][1]}, blank {B['blank'][0]}/{B['blank'][1]}'")
    # completeness from the single injected objects
    fr = {}
    for lo in [26 + i / 2 for i in range(10)]:
        s = [r[3] for r in C["rows"] if lo <= r[1] < lo + 0.5]; fr[lo] = sum(s) / len(s)
    k = sorted(fr); m50 = [a + 0.25 + (fr[a] - 0.5) / (fr[a] - fr[b]) * 0.5 for a, b in zip(k, k[1:]) if fr[a] >= 0.5 > fr[b]][-1]
    need("summary: depth", fm, f"value: '50% of injected objects recovered at AB {f1(m50)}'\n  dim: '{len(C['rows'])} injected; includes the final cut'")
    need("summary: known objects", fm, "value: 'No match in JPL or SkyBoT, or to the published JPB orbits'\n  dim: 'Minor Planet Center not checked; known object JPB16 not recovered'")
    for o in O:
        for e in range(3):
            head = f"| {o['id']} | {o['detector']} | " if e == 0 else "|  |  | "
            tail = f" | {f1(o['dist'])} | {f1(o['filter_joint'])} / {f1(o['forced_joint'])} | {', '.join(f'{h:.3f}' for h in o['held_out'])} |\n" if e == 0 else " |  |  |  |\n"
            need(f"table: candidate {o['id']} epoch {e + 1}", body, f"\n{head}{o['mjd'][e]:.5f} | {o['ra'][e]:.6f}, {o['dec'][e]:.6f} | {o['mag'][e]:.2f} +- {o['magerr'][e]:.2f}{tail}")
    need("coordinates", fm, f"ra_deg: {O[0]['ra'][1]:.6f}\n  dec_deg: {O[0]['dec'][1]:.6f}\n  epoch_mjd: {O[0]['mjd'][1]:.5f}\n")
    need("evidence", body, f"gives S/N {rng(fs, 1)}; the highest of {O[0]['n_offpath']} displaced paths around any candidate reaches {f1(max(o['offpath_max'] for o in O))}.",
         f"no accepted link on any detector with the exposures shuffled in time or the images sign-flipped. With epoch 2 displaced by 5-20 arcsec ({nt} trials over the tile), {len(al)} links pass S/N 10 (highest {f1(max(al))}) and {nc} pass the final cut of {R['cut']:.0f}; the weakest candidate has {f1(min(joint))}.",
         f"all {B['real'][1]} candidates, {B['injected'][0]} of {B['injected'][1]} injected look-alikes and {B['blank'][0]} of {B['blank'][1]} blank positions passed.",
         f"Injection ({len(C['rows'])} moving PSFs in 16 batches): {fr[27.0]:.0%} recovered at AB 27.0-27.5, {fr[28.5]:.0%} at 28.5-29.0, {fr[29.5]:.0%} at 29.5-30.0, {fr[30.0]:.0%} at 30.0-30.5. For {D['n']} injected objects with S/N 12-35, 95% of fitted distances are within {max(1 - D['p025'], D['p975'] - 1) * 100:.1f}% of the true value.")
    for m in E:
        for e in m["epochs"]:
            if e["epoch"] != m["missing_epoch"]:
                need(f"table: {m['name']} epoch {e['epoch']}", body, f"| {m['name']} | {m['detector']} | {e['mjd']:.5f} | {e['ra']:.6f}, {e['dec']:.6f} | {e['mag']:.2f} | {f1(e['sn'])} ({e['exposures']}) |")
    a, b = E
    true("mover 1 third epoch secure, mover 2 not", a["free"]["sn"] > 2 * a["displaced_max"] and b["free"]["sn"] < b["displaced_max"])
    need("movers", body, f"Mover 1, about {a['free']['dist']:.0f} au: found in epoch {a['missing_epoch']} at S/N {f1(a['free']['sn'])} in {a['free']['exposures']} exposures, with the distance free within 15% (displaced searches reach {f1(a['displaced_max'])}). No match to a known object.",
         f"Mover 2, about {b['free']['dist']:.0f} au: epoch {b['missing_epoch']} is not secure (S/N {f1(b['free']['sn'])}; displaced searches reach {f1(b['displaced_max'])}). It may be JPB33 or JPB40,", "are not counted above")
    w = max(O, key=lambda o: max(o["held_out"])); s = max(O, key=lambda o: max(o["static_sigma"])); rec = [sum(r["rec"][i] for r in RM) for i in (0, 1)]
    need("caveats", body, f"The arc is {f1(arc)} days. Distance comes mainly from parallax; inclination, eccentricity and period are not given because they are not constrained.", "No independent second observation exists. The F322W2 images taken at the same time were not examined.",
         f"The S/N cut was raised from 10 to {R['cut']:.0f} knowing both the null links and the five candidates (amendment A5).",
         f"candidate {w['id']} has a held-out miss of {max(w['held_out']):.3f} arcsec, just inside the limit, and lies near the edge of the dither pattern. Candidate {s['id']} passes a faint stationary source in epoch {s['static_sigma'].index(max(s['static_sigma'])) + 1} ({f1(max(s['static_sigma']))} sigma).",
         f"No known object was recovered. JPB16 (AB 27.28) was expected near this tile,", f"which recovers {rec[0]} of {rec[1]} fakes of that brightness, finds only the two brighter objects. Injection is therefore the only recovery test.",
         "**Not checked:** the Minor Planet Center and its Isolated Tracklet File (not reachable from this workflow), SIMBAD, VizieR, GitHub code search, DPS 2026 abstracts; the other three tiles.",
         "Each is a candidate until it has an independent second observation.", "The GO 7700 team is the natural owner of any full analysis of this field.")
    print("FAILED" if bad else "ALL PASS", bad); sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
