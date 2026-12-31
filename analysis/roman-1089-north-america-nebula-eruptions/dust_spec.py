"""Could thinning dust alone explain the brightening? One convention for all bands (amendment A14): brightness now = the SPHEREx spectrum at the wavelength of the band, against UKIDSS J, H, K (2006), K (2011) and WISE W1, W2 (2010).
The same reading of the steady neighbour, against 2MASS and AllWISE, gives the error of the method. Written before the spectrum was looked at.
usage: dust_spec.py <spectrum.csv> <light_curve.csv of lead_star.py> <AllWISE row of the neighbour> [out csv]"""
import sys, csv, numpy as np, pandas as pd
# band: wavelength (micron), half width of the window, flux of magnitude 0 (Jy). UKIDSS: Hewett+ 2006; 2MASS: Cohen+ 2003; WISE: Jarrett+ 2011
UK = dict(J=(1.248, .07, 1530.), H=(1.631, .09, 1019.), K=(2.201, .12, 631.), W1=(3.35, .25, 309.54), W2=(4.60, .20, 171.79)); TM = dict(UK, J=(1.235, .07, 1594.), H=(1.662, .09, 1024.), K=(2.159, .12, 666.7))
LAW = {"Indebetouw+ 2005": dict(J=2.50, H=1.55, K=1., W1=.56, W2=.43), "Nishiyama+ 2009": dict(J=3.02, H=1.73, K=1., W1=.50, W2=.39)}  # A(band)/A(K); 3.6 and 4.5 micron stand for W1 and W2
rng = np.random.default_rng(14); A = pd.read_csv(sys.argv[1]); A = A[A.flux_mjy.notna() & (A.flux_mjy > 0) & (A.flux_mjy > 3 * A.err)]


def at(t, wl, half, zero):
    """magnitude at one wavelength: straight line in ln(flux) against ln(wavelength) inside the window, values more than 4 robust sigma off left out once"""
    t = t[(t.wl - wl).abs() <= half]; x, y = np.log(t.wl.to_numpy() / wl), np.log(t.flux_mjy.to_numpy())
    def fit(x, y):
        p = np.polyfit(x, y, 1); r = y - np.polyval(p, x); s = 1.4826 * np.median(abs(r - np.median(r))); k = abs(r) <= 4 * max(s, .01); return np.polyfit(x[k], y[k], 1)[1], r[k].std()
    if len(x) < 5: return np.nan, np.nan, len(x), np.nan
    v, s = fit(x, y); b = [fit(x[i], y[i])[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(300)) if np.ptp(x[i]) > 0]; m = lambda q: -2.5 * np.log10(np.exp(q) / 1e3 / zero); return m(v), 1.0857 * np.std(b), len(x), 1.0857 * s


L = pd.read_csv(sys.argv[2]); q = lambda b, s, i=0: float(L[(L.band == b) & (L.source == s)].mag.iloc[i]); w = lambda b: float(L[(L.band == b) & (L.year < 2011.5)].mag.median()); late = lambda b: float(L[(L.band == b) & (L.year > 2018)].mag.median())
then = dict(J=q("J", "UKIDSS"), H=q("H", "UKIDSS"), K=q("K", "UKIDSS"), W1=w("W1"), W2=w("W2")); K11 = q("K", "UKIDSS", 1); star, chk = A[A.kind == "star"], A[A.kind == "check"]
n = [r for r in csv.DictReader(open(sys.argv[3])) if abs(float(r["k_m_2mass"]) - chk.k2mass.iloc[0]) < .01][0]; ref = dict(J=float(n["j_m_2mass"]), H=float(n["h_m_2mass"]), K=float(n["k_m_2mass"]), W1=float(n["w1mpro"]), W2=float(n["w2mpro"])); now, out = {}, []
for b in UK:
    m, e, k, s = at(star, *UK[b]); c, ce, ck, cs = at(chk, *TM[b]); now[b] = m; out.append(dict(band=b, wavelength_micron=UK[b][0], then=round(then[b], 3), now=round(m, 3), err=round(e, 3), scatter=round(s, 3), values=k, rise=round(then[b] - m, 3), neighbour_catalogue=ref[b], neighbour_now=round(c, 3), neighbour_values=ck, method_error=round(c - ref[b], 3)))
T = pd.DataFrame(out); print(T.to_string(index=False)); rK, r11 = then["K"] - now["K"], K11 - now["K"]; print(f"K 2011 {K11:.2f}: rise since then {r11:.2f} | WISE itself 2018-2024: W1 {late('W1'):.2f}, W2 {late('W2'):.2f} (rise {then['W1'] - late('W1'):.2f}, {then['W2'] - late('W2'):.2f})")
for law, a in LAW.items():
    print(law, "dust alone:", "; ".join(f"{b} {a[b] * (rK if b in 'JH' else r11):.2f} (measured {then[b] - now[b]:.2f}, since {'2006' if b in 'JH' else '2010, for the K rise since 2011'})" for b in ("J", "H", "W1", "W2")))
if len(sys.argv) > 4: T.to_csv(sys.argv[4], index=False)
