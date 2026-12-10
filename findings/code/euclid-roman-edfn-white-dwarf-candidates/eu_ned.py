"""NED (IPAC TAP) cone search, 3" radius, around each position in a CSV with ra,dec columns; prints matches and a count of
NED objects / redshifts within 0.4 deg of the first tile centre as a service sanity check. Coordinates only are sent.
Usage: python -I eu_ned.py <positions.csv> <ra0> <dec0>"""
import sys, csv, urllib.parse, urllib.request
U = "https://ned.ipac.caltech.edu/tap/sync"
def q(adql):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
    return urllib.request.urlopen(U, d, timeout=120).read().decode()
P = list(csv.DictReader(open(sys.argv[1])))
ra0, de0 = float(sys.argv[2]), float(sys.argv[3])
print(q(f"SELECT COUNT(*) AS n FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',{ra0},{de0},0.4))=1").strip().replace("\n", " "))
print(q(f"SELECT COUNT(*) AS n_with_z FROM NEDTAP.objdir WHERE z IS NOT NULL AND CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',{ra0},{de0},0.4))=1").strip().replace("\n", " "))
n = 0
for p in P:
    r = q(f"SELECT prefname, ra, dec, z FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',{p['ra']},{p['dec']},{3/3600}))=1").strip().splitlines()
    hits = r[1:]; n += len(hits)
    print(f"{float(p['ra']):.6f} {float(p['dec']):+.6f}: {len(hits)} NED objects within 3\"" + ("" if not hits else " -> " + " | ".join(hits)))
print(f"total matches: {n} for {len(P)} positions")
