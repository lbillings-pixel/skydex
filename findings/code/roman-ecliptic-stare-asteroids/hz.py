import json, sys, urllib.parse, urllib.request, re
def vectors(center, jd_list, units="KM-S", ttype="TDB"):
    q = {"format": "text", "COMMAND": "'-211'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "VECTORS", "CENTER": f"'{center}'",
         "REF_PLANE": "FRAME", "REF_SYSTEM": "ICRF", "VEC_TABLE": "2", "OUT_UNITS": f"'{units}'", "CSV_FORMAT": "YES", "VEC_LABELS": "NO",
         "TLIST": "'" + " ".join(f"{j:.8f}" for j in jd_list) + "'", "TIME_TYPE": ttype}
    txt = urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q), timeout=120).read().decode()
    body = txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines() if "$$SOE" in txt else None
    if body is None: print(txt[-1500:]); raise SystemExit
    return [[float(v) for v in ln.split(",")[2:8]] for ln in body]
if __name__ == "__main__":
    mjd = 61313.68194444444; jd = mjd + 2400000.5
    hdr = (149785854.98375195, 16112233.514041796, 6786006.561843093, -4.013860983646355, 27.080957826620086, 11.765610993373077)
    for tt in ("TDB", "UT"):
        v = vectors("@0", [jd], ttype=tt)[0]
        print(tt, "Horizons SSB km:", [round(x, 2) for x in v[:3]], "diff vs header km:", [round(a - b, 1) for a, b in zip(v[:3], hdr[:3])], "dv km/s", [round(a - b, 5) for a, b in zip(v[3:], hdr[3:])])
