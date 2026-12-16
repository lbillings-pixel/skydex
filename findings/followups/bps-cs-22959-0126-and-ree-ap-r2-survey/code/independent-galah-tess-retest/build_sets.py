"""Build the control, target and ensemble sets defined in RULES.json (no spectra are read here).

Usage: python -I build_sets.py <allspec.fits> <renson_III260.tsv> <RULES.json> <out sets.json>
"""
import json
import re
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits

allspec_p, renson_p, rules_p, out_p = sys.argv[1:5]
rules = json.load(open(rules_p, encoding="utf-8"))
NAMED = {"HD 101065": 101065, "HD 965": 965, "HD 217522": 217522}

# --- GALAH allspec ---
with fits.open(allspec_p, memmap=True) as h:
    d = h[1].data
    cols = ["sobject_id", "gaiadr3_source_id", "ra", "dec", "flag_sp", "snr_px_ccd2", "rv_comp_nr", "rv_comp_1",
            "teff", "logg", "fe_h", "vsini", "mjd"]
    G = {c: np.asarray(d[c]) for c in cols}
G["sobject_id"] = G["sobject_id"].astype(np.int64)
G["gaiadr3_source_id"] = G["gaiadr3_source_id"].astype(np.int64)
n = len(G["sobject_id"])
gcoord = SkyCoord(G["ra"] * u.deg, G["dec"] * u.deg)

# --- Renson III/260 ---
rows = []
with open(renson_p, encoding="utf-8", errors="replace") as f:
    lines = [ln.rstrip("\n") for ln in f if not ln.startswith("#") and ln.strip()]
hdr = lines[0].split("\t")
for ln in lines[3:]:
    p = ln.split("\t")
    if len(p) != len(hdr):
        continue
    rec = dict(zip(hdr, p))
    try:
        c = SkyCoord(rec["RAJ2000"].strip(), rec["DEJ2000"].strip(), unit=(u.hourangle, u.deg))
    except Exception:
        continue
    hd = rec["HD"].strip()
    rows.append({"seq": rec["Seq"].strip(), "sptype": rec["SpType"].strip(), "hd": int(hd) if hd else None,
                 "ra": c.ra.deg, "dec": c.dec.deg})
rc = SkyCoord([r["ra"] for r in rows] * u.deg, [r["dec"] for r in rows] * u.deg)
idx, sep, _ = rc.match_to_catalog_sky(gcoord)
print("Renson rows parsed:", len(rows))


def is_ap(sp):
    return any(t in ("Sr", "Cr", "Eu") for t in sp.split())


AM_RE = re.compile(r"^[AF][0-9.]*-[AF][0-9]")


def is_am(sp):
    return bool(AM_RE.match(sp)) and not any(t[:1].isupper() and t.isalpha() and len(t) <= 2 for t in sp.split()[1:])


# all GALAH rows of any Renson star (by Gaia id of the matched row) are excluded from the pool
renson_gaia = set()
for r, i, s in zip(rows, idx, sep.arcsec):
    if s <= 5:
        renson_gaia.add(int(G["gaiadr3_source_id"][i]))


def best_row_for(gaia_id):
    m = np.where(G["gaiadr3_source_id"] == gaia_id)[0]
    return int(m[np.argmax(G["snr_px_ccd2"][m])])


def info(i):
    return {k: (int(G[k][i]) if k in ("sobject_id", "gaiadr3_source_id", "flag_sp", "rv_comp_nr") else float(G[k][i]))
            for k in cols}


pcs, ams, named_found = [], [], {}
for r, i, s in zip(rows, idx, sep.arcsec):
    nm = next((k for k, v in NAMED.items() if r["hd"] == v), None)
    if nm and s <= 5:
        named_found[nm] = {"sep_arcsec": float(s), **info(best_row_for(int(G["gaiadr3_source_id"][i])))}
        continue
    if s > 3:
        continue
    j = best_row_for(int(G["gaiadr3_source_id"][i]))
    t = G["teff"][j]
    if not (np.isfinite(t) and 6000 <= t <= 9000):
        continue
    entry = {"renson_seq": r["seq"], "sptype": r["sptype"], "hd": r["hd"], "sep_arcsec": float(s), **info(j)}
    if is_ap(r["sptype"]):
        pcs.append(entry)
    elif is_am(r["sptype"]):
        ams.append(entry)
for nm in NAMED:
    if nm not in named_found:
        print(f"{nm}: not in GALAH DR4 allspec within 5 arcsec")
    else:
        print(f"{nm}: FOUND", named_found[nm])


def dedupe(lst):
    seen, out = set(), []
    for e in sorted(lst, key=lambda e: -e["snr_px_ccd2"]):
        if e["gaiadr3_source_id"] in seen:
            continue
        seen.add(e["gaiadr3_source_id"])
        out.append(e)
    return out


pcs = dedupe(pcs)
ams = dedupe(ams)
print(f"Ap SrCrEu candidates in GALAH (teff 6000-9000): {len(pcs)}; Am: {len(ams)}")
pcs_all = [dict(v, name=k, named=True) for k, v in named_found.items()] + \
          [dict(e, name=f"Renson {e['renson_seq']} ({e['sptype']})", named=False) for e in pcs]
ams_all = [dict(e, name=f"Renson {e['renson_seq']} ({e['sptype']})") for e in ams]

targets = []
for name, sid in rules["targets"].items():
    j = int(np.where(G["sobject_id"] == sid)[0][0])
    targets.append(dict(info(j), name=name))
extra_pcs = []  # A3: extra positive controls (reported only)
for name, sid in rules.get("extra_positive_controls", {}).items():
    j = int(np.where(G["sobject_id"] == sid)[0][0])
    extra_pcs.append(dict(info(j), name=name))
target_gaia = {t["gaiadr3_source_id"] for t in targets} | {e["gaiadr3_source_id"] for e in extra_pcs}
claimed_twins = {int(k): int(v) for k, v in rules["claimed_twins"].items()}

# --- pool ---
ok = (np.isfinite(G["teff"]) & np.isfinite(G["logg"]) & np.isfinite(G["fe_h"]) & np.isfinite(G["vsini"])
      & (G["snr_px_ccd2"] >= 30) & (G["rv_comp_nr"] == 1) & (G["flag_sp"] == 0))
excl = renson_gaia | target_gaia | {e["gaiadr3_source_id"] for e in pcs_all}
ok &= ~np.isin(G["gaiadr3_source_id"], list(excl))
pi = np.where(ok)[0]
order = np.lexsort((-G["snr_px_ccd2"][pi], G["gaiadr3_source_id"][pi]))
pi = pi[order]
_, first = np.unique(G["gaiadr3_source_id"][pi], return_index=True)
pool = pi[first]
print("pool size:", len(pool))
P = {k: G[k][pool] for k in ("teff", "logg", "fe_h", "vsini")}


def ensemble(star, box, nmax):
    dT, dg, dF, dv = (P["teff"] - star["teff"], P["logg"] - star["logg"], P["fe_h"] - star["fe_h"],
                      P["vsini"] - star["vsini"])
    sT, sg, sF, sv = box
    inb = (abs(dT) <= sT) & (abs(dg) <= sg) & (abs(dF) <= sF) & (abs(dv) <= sv)
    dist = np.sqrt((dT / sT) ** 2 + (dg / sg) ** 2 + (dF / sF) ** 2 + (dv / sv) ** 2)
    k = np.where(inb)[0]
    k = k[np.argsort(dist[k])][:nmax]
    return [int(G["sobject_id"][pool[j]]) for j in k]


def ensembles(star):
    broad = ensemble(star, (500, 0.5, 0.4, 8), 100)
    nb = (200, 0.25, 0.20, 5)
    narrow = ensemble(star, nb, 30)
    widened = False
    if len(narrow) < 15:
        narrow = ensemble(star, tuple(x * 1.5 for x in nb), 30)
        widened = True
    bset = set(broad)
    narrow_in_broad = [s for s in narrow if s in bset]
    return {"narrow": narrow, "broad": broad, "narrow_widened": widened,
            "narrow_not_in_broad": len(narrow) - len(narrow_in_broad)}


# Amendment A1: a control is measurable only if its narrow ensemble has >= 15 stars after the one widening;
# the 25 highest-snr MEASURABLE controls are selected (named PCs always kept if measurable).
for grp in (pcs_all, ams_all):
    for e in grp:
        e.update(ensembles(e))
unmeasurable = {"pcs": [(e["name"], round(e["teff"]), round(e["vsini"], 1)) for e in pcs_all if len(e["narrow"]) < 15],
                "ams": [(e["name"], round(e["teff"]), round(e["vsini"], 1)) for e in ams_all if len(e["narrow"]) < 15]}
pcs_sel = [e for e in pcs_all if len(e["narrow"]) >= 15][:25]
ams_sel = [e for e in ams_all if len(e["narrow"]) >= 15][:25]
print(f"measurable Ap PCs: {len(pcs_sel)} of {len(pcs_all)}; measurable Am: {len(ams_sel)} of {len(ams_all)}")
for t in targets:
    t.update(ensembles(t))
for e in extra_pcs:
    e.update(ensembles(e))
for t in targets:
    t["claimed_twin"] = claimed_twins.get(t["sobject_id"])  # run B: targets without a claimed twin -> None

# repeat spectra of the targets (K1)
for t in targets:
    m = np.where((G["gaiadr3_source_id"] == t["gaiadr3_source_id"]) & (G["sobject_id"] != t["sobject_id"]))[0]
    t["repeats"] = [info(int(j)) for j in m]

allsids = set()
for grp in (pcs_sel, ams_sel, targets, extra_pcs):
    for s in grp:
        allsids.add(s["sobject_id"])
        allsids.update(s["narrow"])
        allsids.update(s["broad"])
for t in targets:
    if t["claimed_twin"] is not None:
        allsids.add(t["claimed_twin"])
    allsids.update(r["sobject_id"] for r in t["repeats"] if r["snr_px_ccd2"] >= 30)

out = {"rules_sha256_note": "see commit message of the pre-registration", "named_controls": named_found,
       "pcs": pcs_sel, "ams": ams_sel, "unmeasurable_A1": unmeasurable, "targets": targets, "extra_pcs": extra_pcs, "n_ap_available": len(pcs), "n_am_available": len(ams),
       "download": sorted(allsids)}
json.dump(out, open(out_p, "w", encoding="utf-8"), indent=1)
print("PCs selected:", len(pcs_sel), "Am selected:", len(ams_sel))
for s in pcs_sel + ams_sel + targets:
    print(f"  {s['name'][:40]:40s} teff {s['teff']:.0f} vsini {s['vsini']:.1f} snr2 {s['snr_px_ccd2']:.0f} "
          f"narrow {len(s['narrow'])}{'(widened)' if s['narrow_widened'] else ''} broad {len(s['broad'])}")
print("spectra to download:", len(allsids))
