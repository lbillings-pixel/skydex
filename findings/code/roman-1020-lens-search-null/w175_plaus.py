"""w175 test 4b: SIS velocity dispersion needed for the Einstein radii the arc implies, at the host photo-z
(LS DR8 south, Duncan 2022: 0.651 +- 0.166), and a neighbour photo-z count (group check) from VII/292/south.
Cosmology: flat LambdaCDM H0 = 70, Om = 0.3. sigma_SIS = c * sqrt(theta_E * D_s / (4 pi D_ls)). Coordinates only.
Usage: python -I w175_plaus.py <ra> <dec>"""
import sys, urllib.parse, urllib.request, numpy as np
from astropy.cosmology import FlatLambdaCDM
ra, dec = float(sys.argv[1]), float(sys.argv[2]); cos = FlatLambdaCDM(H0=70, Om0=0.3); C = 299792.458
print("theta_E values: 1.03\" / 1.18\" (test-2 SIS estimates, clipped / wide mask) and 1.54\" / 1.80\" (arc radius, clipped / wide)")
for zl in (0.485, 0.651, 0.817):
    for zs in (1.5, 2.5):
        Ds, Dls = cos.angular_diameter_distance(zs).value, cos.angular_diameter_distance_z1z2(zl, zs).value
        s = [C * np.sqrt(te / 206264.8 * Ds / (4 * np.pi * Dls)) for te in (1.03, 1.18, 1.54, 1.80)]
        print(f"   z_l {zl:.3f}, z_s {zs}: sigma_SIS = " + ", ".join(f"{v:.0f}" for v in s) + " km/s")
print(f"host: m(F213) 19.54 (catalogue kron); distance modulus at z 0.651 = {cos.distmod(0.651).value:.2f}; "
      f"M (rest ~1.29 micron, AB, flat-f_nu k-correction 2.5 log(1+z)) ~ {19.54 - cos.distmod(0.651).value + 2.5 * np.log10(1.651):.1f}")
p = {"-c": f"{ra} {dec}", "-c.rs": "120", "-out.max": "2000", "-out.add": "_r", "-source": "VII/292/south", "-out.all": "1"}
t = urllib.request.urlopen(urllib.request.Request("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(p), headers={"User-Agent": "python-urllib"}), timeout=300).read().decode()
L = [l for l in t.splitlines() if l.strip() and not l.startswith("#")]; i = next(k for k, l in enumerate(L) if set(l.replace("\t", "")) <= {"-", " "} and "-" in l)
h = [x.strip() for x in L[0].split("\t")]; rows = [dict(zip(h, [x.strip() for x in l.split("\t")])) for l in L[i + 1:]]
r = np.array([float(x["_r"]) * (60 if float(x["_r"]) < 3 else 1) for x in rows]) if False else np.array([float(x["_r"]) for x in rows])
unit = "arcmin" if r.max() <= 2.01 else "arcsec"; r = r * 60 if unit == "arcmin" else r
z = np.array([float(x["zphot"]) if x["zphot"] else np.nan for x in rows]); ok = np.isfinite(z) & (r > 0.5)
near = ok & (np.abs(z - 0.651) < 0.1)
inn, out = near & (r < 30), near & (r >= 30) & (r < 120); a_in, a_out = np.pi * (30 ** 2 - 0.5 ** 2), np.pi * (120 ** 2 - 30 ** 2)
print(f"LS DR8 south objects within 120\": {ok.sum()} with zphot (excluding the host); with |zphot - 0.651| < 0.1: "
      f"{inn.sum()} within 30\", {out.sum()} at 30-120\" -> expected within 30\" from the outer density {out.sum() * a_in / a_out:.1f}")
