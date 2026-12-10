"""Velocity-led match: known objects whose predicted position is off (short-arc orbits) still move at the right rate."""
import glob, json, re, numpy as np, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
RA0, DEC0 = 303.1875, -19.9726
def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (ra, dec, RA0, DEC0)); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600, np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600
def sex(s):
    p = [float(v) for v in re.findall(r"[\d.]+", s)]; return (-1 if s.strip().startswith("-") else 1) * (p[0] + p[1] / 60 + p[2] / 3600)
C = pd.read_parquet("k/final2_full.parquet"); Mem = pd.read_parquet("k/real_object_members.parquet")
known = []
for path in sorted(glob.glob("k/sbident_*.json")):
    r = json.load(open(path))
    if path.endswith("06.90.json"): print(r["fields_second"])
    for row in r["data_second_pass"]:
        d = dict(zip(r["fields_second"], row)); x, y = gnom(sex(d["Astrometric RA (hh:mm:ss)"]) * 15, sex(d["Astrometric Dec (dd mm'ss\")"]))
        v = d["Visual magnitude (V)"]
        known.append(dict(name=d["Object name"].strip(), t_h=r["_t_h"], x=float(x), y=float(y), V=float(v) if re.match(r"^[\d.]+", str(v)) else np.nan, vra=float(d['RA rate ("/h)']), vdec=float(d['Dec rate ("/h)'])))
K = pd.DataFrame(known); K["numbered"] = ~K.name.str.startswith("(")
S = pd.read_csv("k/skybot_roman.csv"); err = S.groupby("name").err.max()
K["err"] = K.name.str.replace(r"[()]", "", regex=True).str.split().str[-2:].str.join(" ").map(err)
taken = set(C[C.status == "known"].jpl_name.str.strip())
def run(dx=0.0, dy=0.0, verbose=False):
    out = []
    for o in C[C.status != "known"].itertuples():
        m = Mem[Mem.oid == o.oid]; t = m.t_h.values
        cx, cy = np.polyfit(t - t.mean(), m.x.values, int(o.deg)), np.polyfit(t - t.mean(), m.y.values, int(o.deg))
        th = min(K.t_h.unique(), key=lambda e: max(0.0, o.t_first - e, e - o.t_last))
        g = K[(K.t_h == th) & ~K.name.isin(taken)]
        px, py = np.polyval(cx, th - t.mean()) + dx, np.polyval(cy, th - t.mean()) + dy
        vx, vy = np.polyval(np.polyder(cx), th - t.mean()), np.polyval(np.polyder(cy), th - t.mean())
        ox, oy = g.x - px, g.y - py; sep = np.hypot(ox, oy); dv = np.hypot(g.vra - vx, g.vdec - vy)
        sel = g[(dv < 0.3) & (sep < 1200)]
        for i in sel.index:
            ang = np.degrees(np.arccos(abs(ox[i] * vx + oy[i] * vy) / (sep[i] * np.hypot(vx, vy) + 1e-9)))
            out.append(dict(oid=o.oid, n=o.n, blocks=o.blocks, rate=round(o.rate, 2), mag=o.mag_mean, name=g.name[i], V=g.V[i], err=g.err[i], sep=round(sep[i], 1), dv=round(dv[i], 3), ang_to_motion=round(ang, 1), extrap=round(max(0.0, o.t_first - th, th - o.t_last), 2), status=o.status))
    return pd.DataFrame(out)
R = run(); print("velocity matches (dv < 0.3 arcsec/h, sep < 1200 arcsec), known-matched names excluded:"); print(R.sort_values("sep").to_string())
for lim in (60, 300, 1200):
    n0 = (R.sep < lim).sum() if len(R) else 0
    ctrl = [int((run(dx, dy).sep < lim).sum()) if len(run(dx, dy)) else 0 for dx, dy in ((2500, 0), (-2500, 0), (0, 2000), (0, -2000), (1800, 1500), (-1800, -1500))]
    print(f"sep < {lim}: real {n0}; position-scrambled controls {ctrl}")
