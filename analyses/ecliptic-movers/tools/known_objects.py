"""Known small bodies in and near the Dataset K footprint, predicted from Roman's own position.

1. Footprint: the 18 detector polygons (MAST s_region) of exposure 0001 of CAR-916.1 (the pointing does not
   change between visits: < 0.1" between the first and last exposure).
2. JPL SB Identification (two-pass, no magnitude cut) with Roman's heliocentric state at 5 epochs spanning the
   13.8 h; each object's track is interpolated to every exposure mid-time and tested against the polygons.
3. Every object that falls on a detector at least once is classified with the JPL SBDB API (orbit class,
   a, e, i, H, observations used, data arc, condition code).
4. Wide search for slow (distant) known objects: SB Ident over a 6 x 6 deg box at mid-time; objects moving
   < 2.5"/h are classified with SBDB.
5. Known Neptune Trojans (SBDB, 29.0 < a < 31.2 au, then filtered on mean longitude 60 deg from Neptune's):
   position and separation from the field, seen from Roman.

Usage: python -I known_objects.py <outputs/phaseB> <cache_dir>
"""
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from matplotlib.path import Path as MPath

from romankit import horizons

FIELD = SkyCoord(303.122787 * u.deg, -19.925675 * u.deg)
RA0, DEC0 = FIELD.ra.deg, FIELD.dec.deg


def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (np.asarray(ra, float), np.asarray(dec, float), RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600)


def sex(s, hours=False):
    p = [float(v) for v in re.findall(r"[\d.]+", s)]
    v = (p[0] + p[1] / 60 + p[2] / 3600) * (15 if hours else 1)
    return -v if s.strip().startswith("-") else v


def to_hms(deg):
    h = deg / 15
    return f"{int(h):02d}-{int(h * 60 % 60):02d}-{h * 3600 % 60:05.2f}"


def to_dms(deg):
    s = "M" if deg < 0 else ""
    d = abs(deg)
    return f"{s}{int(d):02d}-{int(d * 60 % 60):02d}-{d * 3600 % 60:04.1f}"


def get_json(url, params, tries=4, timeout=600):
    for k in range(tries):
        try:
            return json.loads(urllib.request.urlopen(url + "?" + urllib.parse.urlencode(params), timeout=timeout).read())
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(15 * (k + 1))
    raise RuntimeError(f"{url}: {err}")


def footprint():
    from astroquery.mast import MastMissions
    r = MastMissions(mission="roman").query_criteria(fileSetName="r0108301001001001001_0001_wfi*", select_cols=["fileSetName", "s_region"])
    polys = {}
    for name, sreg in zip(r["fileSetName"], r["s_region"]):
        v = np.array([float(x) for x in str(sreg).split()[2:]]).reshape(-1, 2)
        x, y = gnom(v[:, 0], v[:, 1])
        polys[int(str(name).split("_wfi")[1][:2])] = np.c_[x, y]
    return polys


def sbident(cache, tag, R, utc, hw_ra, hw_dec):
    p = cache / f"sbident_{tag}.json"
    if p.exists():
        return json.load(open(p))
    r = horizons.sb_ident(R, utc, to_hms(RA0), to_dms(DEC0), hw_ra, hw_dec)
    r["_utc"] = utc
    json.dump(r, open(p, "w"))
    return r


def vmag(s):
    """SB Ident V; a trailing letter (e.g. 'T' = comet total magnitude) is kept separately as V_flag."""
    m = re.match(r"\s*(-?[\d.]+)", s)
    return float(m.group(1)) if m else np.nan


def rows_of(r):
    f = r["fields_second"]
    out = []
    for d in r.get("data_second_pass", []):
        x = dict(zip(f, d))
        out.append({"name": x["Object name"], "ra": sex(x["Astrometric RA (hh:mm:ss)"], True),
                    "dec": sex(x["Astrometric Dec (dd mm'ss\")"]), "V": vmag(x["Visual magnitude (V)"]), "V_flag": re.sub(r"[\d.\s-]", "", x["Visual magnitude (V)"]),
                    "rate_ra": float(x['RA rate ("/h)']), "rate_dec": float(x['Dec rate ("/h)'])})
    return pd.DataFrame(out)


def sbdb(name, cache):
    key = re.sub(r"[^\w]+", "_", name).strip("_")
    p = cache / "sbdb" / f"{key}.json"
    if p.exists():
        return json.load(open(p))
    m = re.match(r"^(\d+)\s", name)
    s = m.group(1) if m else re.search(r"\(([^)]+)\)", name).group(1) if "(" in name else name
    j = get_json("https://ssd-api.jpl.nasa.gov/sbdb.api", {"sstr": s, "phys-par": "1"})
    p.parent.mkdir(exist_ok=True)
    json.dump(j, open(p, "w"))
    time.sleep(1.0)
    return j


def sbdb_row(j):
    o = j.get("object", {})
    el = {e["name"]: e["value"] for e in j.get("orbit", {}).get("elements", [])}
    orb = j.get("orbit", {})
    H = next((p["value"] for p in j.get("phys_par", []) if p["name"] == "H"), None)
    return {"class": o.get("orbit_class", {}).get("code"), "a": el.get("a"), "e": el.get("e"), "i": el.get("i"), "H": H,
            "n_obs": orb.get("n_obs_used"), "arc_days": orb.get("data_arc"), "cond_code": orb.get("condition_code"),
            "first_obs": orb.get("first_obs"), "last_obs": orb.get("last_obs")}


def main():
    out, cache = Path(sys.argv[1]), Path(sys.argv[2])
    cache.mkdir(parents=True, exist_ok=True)
    ex = pd.read_csv(out / "exposures_K.csv")
    polys = footprint()
    json.dump({k: v.tolist() for k, v in polys.items()}, open(out / "footprint_gnomonic_arcsec.json", "w"))
    allpts = np.vstack(list(polys.values()))
    area = sum(0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1))) for p in polys.values()) / 3600 ** 2
    paths = {k: MPath(v) for k, v in polys.items()}

    # 2. SB Ident at 5 epochs
    idx = [0, 23, 59, 96, 119]
    frames = []
    for i in idx:
        row = ex.iloc[i]
        R = [row[f"roman_{c}_au"] for c in "xyz"] + [row[f"roman_v{c}_au_d"] for c in "xyz"]
        utc = pd.Timestamp(row["mid_utc"]).strftime("%Y-%m-%d_%H:%M:%S")
        r = sbident(cache, f"k{i:03d}", R, utc, 0.6, 0.45)
        d = rows_of(r)
        d["iexp"] = i
        d["t_h"] = row["t_h"]
        frames.append(d)
        print("SB Ident epoch", i, utc, "objects", len(d), flush=True)
    S = pd.concat(frames)
    tracks = []
    for name, g in S.groupby("name"):
        g = g.sort_values("t_h")
        x, y = gnom(g["ra"], g["dec"])
        if len(g) >= 2:
            xi = np.interp(ex["t_h"], g["t_h"], x, left=np.nan, right=np.nan)
            yi = np.interp(ex["t_h"], g["t_h"], y, left=np.nan, right=np.nan)
            # extrapolate linearly from the nearest two epochs where needed
            for arr, src in ((xi, x), (yi, y)):
                tt = g["t_h"].to_numpy()
                lo = ex["t_h"] < tt[0]
                hi = ex["t_h"] > tt[-1]
                arr[lo] = src[0] + (src[1] - src[0]) / (tt[1] - tt[0]) * (ex["t_h"][lo] - tt[0])
                arr[hi] = src[-1] + (src[-1] - src[-2]) / (tt[-1] - tt[-2]) * (ex["t_h"][hi] - tt[-1])
        else:
            rr = g.iloc[0]
            dt = ex["t_h"] - rr["t_h"]
            xi = x[0] + rr["rate_ra"] * dt
            yi = y[0] + rr["rate_dec"] * dt
        det = np.zeros(len(ex), int)
        for k, pth in paths.items():
            inside = pth.contains_points(np.c_[xi, yi])
            det[inside] = k
        on = det > 0
        tracks.append({"name": name, "V": g["V"].median(), "rate": float(np.hypot(g["rate_ra"], g["rate_dec"]).median()),
                       "pa": float(np.degrees(np.arctan2(g["rate_ra"].median(), g["rate_dec"].median())) % 360),
                       "n_exp_on_chip": int(on.sum()), "n_exp_F146": int((on & (ex["filt"] == "F146")).sum()),
                       "n_exp_F106": int((on & (ex["filt"] == "F106")).sum()), "n_exp_F158": int((on & (ex["filt"] == "F158")).sum()),
                       "detectors": ",".join(str(v) for v in sorted(set(det[on]))), "x0": float(xi[0]), "y0": float(yi[0])})
    T = pd.DataFrame(tracks)
    on = T[T.n_exp_on_chip > 0].copy()
    print("objects predicted on a detector at least once:", len(on), flush=True)
    cl = [sbdb_row(sbdb(n, cache)) for n in on["name"]]
    on = pd.concat([on.reset_index(drop=True), pd.DataFrame(cl)], axis=1)
    on.sort_values("V").to_csv(out / "known_on_chip.csv", index=False)

    # 4. wide box: slow (distant) known objects
    row = ex.iloc[59]
    R = [row[f"roman_{c}_au"] for c in "xyz"] + [row[f"roman_v{c}_au_d"] for c in "xyz"]
    wide = rows_of(sbident(cache, "wide6deg_k059", R, pd.Timestamp(row["mid_utc"]).strftime("%Y-%m-%d_%H:%M:%S"), 3.0, 3.0))
    wide["rate"] = np.hypot(wide.rate_ra, wide.rate_dec)
    slow = wide[wide.rate < 2.5].copy()
    c = SkyCoord(slow.ra.to_numpy() * u.deg, slow.dec.to_numpy() * u.deg)
    slow["sep_deg"] = c.separation(FIELD).deg
    cl = [sbdb_row(sbdb(n, cache)) for n in slow["name"]]
    slow = pd.concat([slow.reset_index(drop=True), pd.DataFrame(cl)], axis=1)
    slow.sort_values("sep_deg").to_csv(out / "known_slow_within3deg.csv", index=False)
    print("wide box objects:", len(wide), "slow (<2.5\"/h):", len(slow), flush=True)

    # 5. known Neptune Trojans (a near 30.07 au); from Roman, at mid-time
    q = {"fields": "full_name,pdes,a,e,i,om,w,ma,epoch,H,class,n_obs_used,data_arc,condition_code",
         "sb-cdata": json.dumps({"AND": ["a|RG|29.0|31.2"]})}
    nt = get_json("https://ssd-api.jpl.nasa.gov/sbdb_query.api", q)
    N = pd.DataFrame(nt["data"], columns=nt["fields"])
    for col in ("a", "e", "i", "om", "w", "ma", "H"):
        N[col] = pd.to_numeric(N[col], errors="coerce")
    geo = json.load(open(out / "geometry.json"))
    lamN = geo["planets"]["Neptune"]["helio_ecl_lon"]
    # mean longitude at the reference epoch is not needed exactly: use the heliocentric ecliptic longitude from Horizons below
    jd = float(ex["mid_jd"].iloc[59])
    rows = []
    for _, r in N.iterrows():
        try:
            v = horizons.vectors(f"DES={r['pdes']};", [jd], center="@10", units="AU-D", ttype="UT", ref_plane="ECLIPTIC")[0]
            o = horizons.observer(f"DES={r['pdes']};", [jd], quantities="1,9")[0]
        except Exception as e:  # noqa: BLE001
            rows.append({"name": r["full_name"].strip(), "error": str(e)[:80]})
            continue
        lon = np.degrees(np.arctan2(v[1], v[0])) % 360
        lat = np.degrees(np.arcsin(v[2] / np.linalg.norm(v[:3])))
        cc = SkyCoord(float(o[3]) * u.deg, float(o[4]) * u.deg)
        rows.append({"name": r["full_name"].strip(), "a": r["a"], "e": r["e"], "i": r["i"], "H": r["H"], "n_obs": r["n_obs_used"],
                     "arc_days": r["data_arc"], "helio_lon": lon, "helio_lat": lat, "lon_minus_neptune": ((lon - lamN + 180) % 360) - 180,
                     "ra": float(o[3]), "dec": float(o[4]), "sep_from_field_deg": float(cc.separation(FIELD).deg)})
        time.sleep(1.0)
    NT = pd.DataFrame(rows)
    NT.sort_values("sep_from_field_deg").to_csv(out / "known_a29-31_from_roman.csv", index=False)

    summ = {"footprint_area_deg2": area, "n_detectors": len(polys),
            "footprint_extent_arcsec": [float(np.ptp(allpts[:, 0])), float(np.ptp(allpts[:, 1]))],
            "sbident_epochs_iexp": idx, "n_known_on_chip": int(len(on)),
            "on_chip_by_class": on["class"].value_counts().to_dict(),
            "n_slow_within_3deg": int(len(slow)), "slow_by_class": slow["class"].value_counts().to_dict(),
            "n_a29_31": int(len(NT))}
    json.dump(summ, open(out / "known_summary.json", "w"), indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))
    print(on.sort_values("rate")[["name", "class", "V", "rate", "pa", "n_exp_on_chip", "a", "e", "i", "H", "arc_days"]].head(12).to_string())
    print(slow.sort_values("sep_deg")[["name", "class", "V", "rate", "sep_deg", "a", "H", "arc_days"]].head(25).to_string())
    print(NT.sort_values("sep_from_field_deg").head(15).to_string())


if __name__ == "__main__":
    main()
