"""Orbit model shared by all steps: JWST position from the image headers, five-parameter orbit (Bernstein & Khushalani form, zero radial
velocity), held-out prediction, and the acceptance cuts fixed in docs/prereg.md."""
import json

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

AS, GM, AU = 206264.806, 2.9591220828559e-4, 149597870.7
CUT, SN_EPOCH, DMAG, RMS_MAX, CHI_RATE, HELD, FORCED = 12.0, 5.0, 0.75, 0.10, 11.83, 0.30, 10.0
RATE_FLOOR = 0.01                                        # arcsec/h, added to the fitted rate errors
DET = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])


def model(m):
    t = Time(m, format="mjd", scale="utc").tdb; s = get_body_barycentric("sun", t).xyz.to_value("au")
    return s + 1.01 * (get_body_barycentric("earth", t).xyz.to_value("au") - s)


def observer(path):
    """Function of MJD (UTC): the 1.01 x Earth-Sun model plus a quadratic fit in time of (header position - model)."""
    E = json.load(open(path)); t, X = np.array(E["mjd"]), np.array(E["xyz_au"]); t0 = t.mean(); R = X - np.array([model(m) for m in t]); C = np.polyfit(t - t0, R, 2)
    return lambda m: model(m) + np.array([np.polyval(C[:, i], m - t0) for i in range(3)])


def frame(ra0, de0):
    n = unit(ra0, de0); e = np.array([-np.sin(np.radians(ra0)), np.cos(np.radians(ra0)), 0.0]); return n, e, np.cross(n, e)


class Orbit:
    """theta * dz = a + b*t + p(g): design terms at times t for g = 1/distance (arcsec, days from tm)."""

    def __init__(self, obs, t, tm, ra0, de0):
        self.n, self.e, self.q = frame(ra0, de0); self.Om = obs(tm); self.t = np.asarray(t) - tm
        O = np.array([obs(x) for x in np.atleast_1d(t)]) - self.Om; self.ox, self.oy, self.oz = O @ self.e, O @ self.q, O @ self.n

    def design(self, g):
        r = self.Om + self.n / g; R3 = np.linalg.norm(r) ** 3; ax, ay = -GM * (r @ self.e) / R3, -GM * (r @ self.q) / R3
        return 1 - g * self.oz, (0.5 * ax * self.t ** 2 - self.ox) * g * AS, (0.5 * ay * self.t ** 2 - self.oy) * g * AS

    def radec(self, a, b, g):
        dz, px, py = self.design(g); X, Y = (a[0] + a[1] * self.t + px) / dz / AS, (b[0] + b[1] * self.t + py) / dz / AS
        u = self.n[:, None] + self.e[:, None] * X + self.q[:, None] * Y; u /= np.linalg.norm(u, axis=0)
        return np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2]))


def vesc(g):
    return np.sqrt(2 * GM * g) * g * AS                   # arcsec/day


def held_out(PX, RV, Cinv, oe, oe2, G=np.linspace(1 / 1000, 1 / 24, 400)):
    """Miss (arcsec) of each epoch, predicted from position and rate of the other two. PX arcsec, RV arcsec/day, Cinv per (arcsec/day)^2."""
    out = []; t = oe.t; des = [(oe.design(g), oe2.design(g)) for g in G]
    for h in range(3):
        i, j = [k for k in range(3) if k != h]; best = None
        for g, ((dz, px, py), (dz2, px2, py2)) in zip(G, des):
            p, p2 = np.stack([px, py], 1), np.stack([px2, py2], 1); Z = PX * dz[:, None] - p; b = (Z[j] - Z[i]) / (t[j] - t[i]); a = Z[i] - b * t[i]
            if np.hypot(*b) > vesc(g):
                continue
            c2 = 0
            for k in (i, j):
                d = RV[k] - (b + (p2[k] - p[k]) / 0.02 - PX[k] * (dz2[k] - dz[k]) / 0.02) / dz[k]; c2 += d @ Cinv[k] @ d
            if best is None or c2 < best[0]:
                best = (c2, float(np.hypot(*((a + b * t[h] + p[h]) / dz[h] - PX[h]))))
        out.append(best[1] if best else 99.0)
    return out


def passes(r):
    return r["joint"] >= CUT and r["dmag"] < DMAG and min(r["sn"]) >= SN_EPOCH
