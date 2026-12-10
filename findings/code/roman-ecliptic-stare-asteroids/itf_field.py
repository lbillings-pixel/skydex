"""Extract ITF observations (MPC 80-column format) near the program-1083 field, 2026-09-15 to 10-15.
Usage: python -I itf_field.py <itf.txt.gz> <out.csv>"""
import gzip, sys, csv
RA0, DE0, BOX = 303.12, -19.93, 4.0
n = n289 = 0; codes = {}; rows = []
with gzip.open(sys.argv[1], "rt", encoding="latin-1") as f:
    for L in f:
        if len(L) < 80: continue
        code = L[77:80]; n += 1
        if code == "289": n289 += 1
        d = L[15:32]
        if not (d.startswith("2026 09") or d.startswith("2026 10")): continue
        if L[14] in "sSvVrR": continue                      # second lines of space/roving observations
        try:
            day = float(d[8:]); mo = int(d[5:7])
            if not ((mo == 9 and day >= 15) or (mo == 10 and day < 16)): continue
            h, m, s = float(L[32:34]), float(L[35:37]), float(L[38:44]); ra = 15 * (h + m / 60 + s / 3600)
            sg = -1 if L[44] == "-" else 1; dd, dm, ds = float(L[45:47]), float(L[48:50]), float(L[51:56]); de = sg * (dd + dm / 60 + ds / 3600)
        except ValueError: continue
        codes[code] = codes.get(code, 0) + 1
        if abs(de - DE0) < BOX and abs((ra - RA0 + 180) % 360 - 180) < BOX / 0.94:
            rows.append(dict(trk=L[5:12].strip(), mo=mo, day=day, ra=ra, dec=de, mag=L[65:70].strip(), band=L[70], code=code))
print(f"ITF lines {n}; with code 289 (Roman): {n289}")
print("2026-09-15..10-15 observations, top codes:", sorted(codes.items(), key=lambda x: -x[1])[:10])
print(f"within +-{BOX} deg of the field: {len(rows)} observations, {len(set(r['trk'] for r in rows))} tracklets;",
      "codes", sorted({r['code'] for r in rows}))
with open(sys.argv[2], "w", newline="") as g:
    w = csv.DictWriter(g, fieldnames=["trk", "mo", "day", "ra", "dec", "mag", "band", "code"]); w.writeheader(); w.writerows(rows)
