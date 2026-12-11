"""Parameters of the variable-trail injections (docs/04_prereg_rotation.md section 5.2).

Per host object: n injections on randomly chosen stored null offsets (trail_id 1-40). Magnitudes uniform in AB
19-26, periods log-uniform 0.4-10 h (or --pmin/--pmax), peak-to-peak amplitudes log-uniform 0.05-1.0 mag, two-harmonic shapes
(second harmonic dominant, as for elongated bodies: a2, b2 ~ N(0, 1); a1, b1 ~ N(0, 0.3); third and fourth
harmonics for realistic shapes, a3, b3 ~ N(0, 0.15) and a4, b4 ~ N(0, 0.3)), random phase.
Rates and directions are those of the hosts, i.e. of the published tracks.

Usage: python -I rot_inject_params.py <out.csv> <n per host> <seed> <host,host,...> [--pmin h] [--pmax h] [--id0 n]
(defaults: periods 0.4-10 h, the search range at the short end; ids from 0)
"""
import sys

import numpy as np
import pandas as pd


def main():
    out, n, seed, hosts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4].split(",")
    rng = np.random.default_rng(seed)
    opt = {k: float(sys.argv[sys.argv.index(k) + 1]) for k in ("--pmin", "--pmax", "--id0") if k in sys.argv}
    pmin, pmax = opt.get("--pmin", 0.4), opt.get("--pmax", 10.0)
    rows = []
    i = int(opt.get("--id0", 0))
    for h in hosts:
        for _ in range(n):
            rows.append({"inj_id": i, "host": h, "trail_id": int(rng.integers(1, 41)),
                         "mag_ab": float(rng.uniform(19, 26)), "P_h": float(np.exp(rng.uniform(np.log(pmin), np.log(pmax)))),
                         "amp_mag": float(np.exp(rng.uniform(np.log(0.05), np.log(1.0)))),
                         "a1": float(rng.normal(0, 0.3)), "b1": float(rng.normal(0, 0.3)),
                         "a2": float(rng.normal(0, 1)), "b2": float(rng.normal(0, 1)), "phase": float(rng.uniform()),
                         "a3": float(rng.normal(0, 0.15)), "b3": float(rng.normal(0, 0.15)),
                         "a4": float(rng.normal(0, 0.3)), "b4": float(rng.normal(0, 0.3))})
            i += 1
    pd.DataFrame(rows).to_csv(out, index=False)
    print(len(rows), "injections")


if __name__ == "__main__":
    main()
