"""JPL Horizons and SB Identification with Roman (Horizons id -211) as the observer.

Roman orbits Sun-Earth L2 (~1.5e6 km from Earth), so a geocentric position is off by up to
1.5e6 km / distance = ~2000"/(distance in au): ~1000" for a main-belt asteroid at 2 au, ~50" at 40 au.
Always compute positions from Roman itself (CENTER '500@-211', or Roman's heliocentric state for SB Ident).
Factored from _work/roman-survey/tools/{hz,k_known}.py.
"""
from __future__ import annotations

import json
import urllib.parse
import urllib.request

HZ = "https://ssd.jpl.nasa.gov/api/horizons.api"
SBI = "https://ssd-api.jpl.nasa.gov/sb_ident.api"


def _get(url, params, timeout=300):
    err = None
    for _ in range(4):
        try:
            return urllib.request.urlopen(url + "?" + urllib.parse.urlencode(params), timeout=timeout).read().decode()
        except Exception as e:  # noqa: BLE001
            err = e
    raise RuntimeError(f"request failed: {err}")


def _soe(txt):
    if "$$SOE" not in txt:
        raise RuntimeError(txt[-1500:])
    return txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()


def vectors(command: str, jd_list, center: str = "@10", units: str = "AU-D", ttype: str = "UT",
            ref_plane: str = "FRAME", chunk: int = 40):
    """State vectors [x,y,z,vx,vy,vz] (ICRF unless ref_plane='ECLIPTIC') of `command` relative to `center`.
    For Roman itself use command='-211'. Times are sorted by Horizons, so pass them sorted.
    Long time lists are sent in chunks (a long TLIST makes the API return HTTP 502)."""
    jd_list = list(jd_list)
    if len(jd_list) > chunk:
        out = []
        for i in range(0, len(jd_list), chunk):
            out += vectors(command, jd_list[i:i + chunk], center, units, ttype, ref_plane, chunk)
        return out
    q = {"format": "text", "COMMAND": f"'{command}'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "VECTORS",
         "CENTER": f"'{center}'", "REF_PLANE": ref_plane, "REF_SYSTEM": "ICRF", "VEC_TABLE": "2", "OUT_UNITS": f"'{units}'",
         "CSV_FORMAT": "YES", "VEC_LABELS": "NO", "TIME_TYPE": ttype,
         "TLIST": "'" + " ".join(f"{j:.8f}" for j in jd_list) + "'"}
    return [[float(v) for v in ln.split(",")[2:8]] for ln in _soe(_get(HZ, q))]


def observer(command: str, jd_list, quantities: str = "1,3,19,20,23,31", center: str = "500@-211"):
    """Observer table rows (CSV text split on commas) for `command` seen from Roman by default.
    Quantity 1 = astrometric RA/Dec (ICRF), 3 = rates (dRA*cosD, dDec in arcsec/h), 19 = r, rdot,
    20 = delta, deldot, 23 = S-O-T elongation, 31 = observer-centred ecliptic lon/lat (of date)."""
    q = {"format": "text", "COMMAND": f"'{command}'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "OBSERVER",
         "CENTER": f"'{center}'", "TLIST": "'" + " ".join(f"{j:.8f}" for j in jd_list) + "'", "TLIST_TYPE": "JD",
         "QUANTITIES": f"'{quantities}'", "ANG_FORMAT": "DEG", "CSV_FORMAT": "YES", "EXTRA_PREC": "YES"}
    return [[s.strip() for s in ln.split(",")] for ln in _soe(_get(HZ, q))]


def sb_ident(roman_helio_state_au_d, utc: str, ra_center: str, dec_center: str, ra_hw: float, dec_hw: float,
             two_pass: bool = True, timeout: int = 900) -> dict:
    """JPL SB Identification for an observer given by its heliocentric ICRF state (AU, AU/day).
    utc: 'YYYY-MM-DD_hh:mm:ss'; centres as 'HH-MM-SS.ss' and '[M]DD-MM-SS.s'; half-widths in degrees."""
    q = {"xobs-hel": ",".join(f"{v:.12f}" for v in roman_helio_state_au_d), "obs-time": utc,
         "fov-ra-center": ra_center, "fov-dec-center": dec_center, "fov-ra-hwidth": str(ra_hw),
         "fov-dec-hwidth": str(dec_hw), "two-pass": "true" if two_pass else "false", "mag-required": "false"}
    return json.loads(_get(SBI, q, timeout=timeout))
