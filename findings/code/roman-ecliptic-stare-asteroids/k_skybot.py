"""Second known-object source: IMCCE SkyBoT (geocentric; SkyBoT has no Roman observer), shifted to Roman's
position with Horizons' geocentric Roman vector. Matches to tracked objects like k_match.py."""
import os, sys, urllib.parse, urllib.request
import numpy as np, pandas as pd
sys.path.insert(0, "tools")
from hz import vectors
RA0, DEC0 = 303.1875, -19.9726; AU = 149597870.7
T0 = pd.Timestamp("2026-09-30T16:20:28.491")
def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600, np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600
def sex(s):
    p = s.split(); sg = -1 if p[0].startswith("-") else 1
    return sg * (abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600)
rows = []
for th in (0.04, 6.9, 13.8):
    t = T0 + pd.Timedelta(hours=th); path = f"k/skybot_{th:05.2f}.txt"
    if not os.path.exists(path):
        q = {"-ep": t.strftime("%Y-%m-%dT%H:%M:%S"), "-ra": RA0, "-dec": DEC0, "-rd": 1.0, "-mime": "text", "-output": "obs", "-observer": "500", "-from": "survey-check"}
        open(path, "wb").write(urllib.request.urlopen("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?" + urllib.parse.urlencode(q), timeout=300).read())
    rg = np.array(vectors("@399", [t.to_julian_date()], units="AU-D", ttype="UT")[0][:3])  # Roman, geocentric, au
    for ln in open(path, encoding="utf-8"):
        if ln.startswith("#") or "|" not in ln: continue
        f = [x.strip() for x in ln.split("|")]
        ra, dec, dg = np.radians(sex(f[2]) * 15), np.radians(sex(f[3])), float(f[10])
        v = dg * np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]) - rg
        d = np.linalg.norm(v); ra2 = np.degrees(np.arctan2(v[1], v[0])) % 360; dec2 = np.degrees(np.arcsin(v[2] / d))
        x, y = gnom(ra2, dec2)
        rows.append(dict(num=f[0], name=f[1], cls=f[4], V=float(f[5]), err=float(f[6]), t_h=th, ra=ra2, dec=dec2, x=float(x), y=float(y), vra=float(f[8]), vdec=float(f[9]), dg=dg, dh=float(f[11]), shift=float(np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(np.radians(dec2)) + np.cos(dec) * np.cos(np.radians(dec2)) * np.cos(ra - np.radians(ra2)), -1, 1))) * 3600)))
K = pd.DataFrame(rows); K.to_csv("k/skybot_roman.csv", index=False)
print("SkyBoT objects per epoch", K.groupby("t_h").size().to_dict(), "| parallax shift arcsec quantiles", K["shift"].quantile([.1, .5, .9]).round(0).to_dict(), "| classes", K[K.t_h == 6.9].cls.str.split(">").str[0].value_counts().to_dict())
Ob = pd.read_parquet("k/real_objects.parquet"); Mem = pd.read_parquet("k/real_object_members.parquet")
out = []
for o in Ob.itertuples():
    m = Mem[Mem.oid == o.oid]; t = m.t_h.values
    th = min(K.t_h.unique(), key=lambda e: max(0.0, o.t_first - e, e - o.t_last))
    cx, cy = np.polyfit(t - t.mean(), m.x.values, int(o.deg)), np.polyfit(t - t.mean(), m.y.values, int(o.deg))
    px, py = np.polyval(cx, th - t.mean()), np.polyval(cy, th - t.mean()); vx, vy = np.polyval(np.polyder(cx), th - t.mean()), np.polyval(np.polyder(cy), th - t.mean())
    g = K[K.t_h == th]; sep = np.hypot(g.x - px, g.y - py); dv = np.hypot(g.vra - vx, g.vdec - vy)
    tight = sep.idxmin()
    # widest sensible search for a poorly known orbit: same velocity, anywhere within 10 arcmin or 5x its quoted uncertainty
    loose = g[(dv < 0.5) & (sep < np.maximum(60, 3 * g.err))]
    j = (sep[loose.index]).idxmin() if len(loose) else None
    out.append(dict(oid=o.oid, t_h=th, sb_name=g.name[tight], sb_num=g.num[tight], sb_sep=float(sep[tight]), sb_dv=float(dv[tight]), sb_V=g.V[tight], sb_err=g.err[tight], sb_cls=g.cls[tight], dh=g.dh[tight], dg=g.dg[tight],
                    loose_name=g.name[j] if j is not None else "", loose_sep=float(sep[j]) if j is not None else np.nan, loose_dv=float(dv[j]) if j is not None else np.nan, loose_err=g.err[j] if j is not None else np.nan))
R = pd.DataFrame(out)
R["sb_status"] = np.where((R.sb_sep < 5) & (R.sb_dv < 1), "known", np.where(R.loose_name != "", "possibly known", "no match"))
R.to_csv("k/skybot_match.csv", index=False)
J = pd.read_csv("k/known_match.csv")[["oid", "name", "sep", "dv", "status"]].merge(R, on="oid")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
print("SkyBoT status", R.sb_status.value_counts().to_dict())
print("JPL vs SkyBoT:"); print(pd.crosstab(J.status, J.sb_status))
print("SkyBoT sep quantiles for its 'known':", R[R.sb_status == "known"].sb_sep.quantile([.5, .9, 1]).round(2).to_dict())
print("possibly known (velocity match, offset position):"); print(R[R.sb_status == "possibly known"][["oid", "loose_name", "loose_sep", "loose_dv", "loose_err"]].round(2).to_string())
print("disagreements:"); print(J[(J.status == "known") != (J.sb_status == "known")][["oid", "name", "sep", "dv", "status", "sb_name", "sb_sep", "sb_dv", "sb_err", "sb_status", "loose_name", "loose_sep"]].round(2).to_string())
print("matched classes:", R[R.sb_status == "known"].sb_cls.value_counts().to_dict(), "| helio dist of matched: ", R[R.sb_status == "known"].dh.quantile([0, .5, 1]).round(2).to_dict())
