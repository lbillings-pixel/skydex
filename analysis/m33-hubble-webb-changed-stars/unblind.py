"""Classes of the real Hubble-selected stars (run once, after the gates and amendments A1-A3 are committed).

usage: unblind.py <data dir> <phatter_bright.csv> <proc dir> <vars dir> <out.json>
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos
import moved as mv


def miras(vdir):
    L = [l for l in open(f"{vdir}/tab_J_AJ_153_170_table2.tsv", encoding="utf-8") if l.strip() and not l.startswith("#")]; h = [q.strip() for q in L[0].split("\t")]; M = [[q.strip() for q in l.split("\t")] for l in L[3:]]
    return np.array([[float(r[h.index(k)]) for k in ("RAJ2000", "DEJ2000", "Per", "Amp")] for r in M])


def main(data, csv, proc, vdir, out):
    D, H, G = mos.stars(csv); T = mos.tiles(proc, D, H); n = len(D); old = (D["f814w_vega"] < 19.0) | (D["f160w_vega"] < 16.5); C = {}; test = {}
    for t in mos.TILES:
        a = [T[t, b] for b in mos.SW]; C[t] = np.where(H, mos.classify(*a, G, T[t, "f150w", "sat"], T[t, "f090w", "sat"]), ""); test[t] = H & np.isfinite(a[0])
        s = G & np.isfinite(a[2]) & ~T[t, "f090w", "sat"] & (np.isfinite(a[0]) & ~T[t, "f150w", "sat"] | np.isfinite(a[1]))
        print(t, "sample H with data", int((H & np.isfinite(T[t, "f150w", "raw"])).sum()), "| testable for V, F, B:", int(test[t].sum()), "| testable for S:", int(s.sum()), "| in the earlier run's magnitude range:", int((test[t] & old).sum())); test[t, "S"] = s
    both = test["o009"] & test["o007"]; new = (test["o009"] | test["o007"]) & ~(old & test["o007"]); print("testable stars in all", int((test["o009"] | test["o007"]).sum()), "in both tiles", int(both.sum()), "| tested for the first time (tile o009, or fainter than the earlier run's limits)", int(new.sum()), "| testable for S", int((test["o009", "S"] | test["o007", "S"]).sum()))
    hp = np.where(np.isfinite(T["o009", "f150w", "p"]), T["o009", "f150w", "p"], T["o007", "f150w", "p"]); M = miras(vdir); col = D["f110w_vega"] - D["f160w_vega"]; R = []; mosaics = {}
    for t in mos.TILES:
        for b in ("f150w", "f212n"):
            m = mos.Mosaic(data, t, b); m.grid = json.load(open(f"{proc}/grid_{b}_{t}.json")); mosaics[t, b] = m
    for i in np.nonzero((C["o009"] != "") | (C["o007"] != ""))[0]:
        t = "o009" if C["o009"][i] else "o007"; o = "o007" if t == "o009" else "o009"; c = str(C[t][i]); d = [float(T[t, b][i]) for b in mos.SW]; w = []
        if c in "VF":
            w = mv.moved(mosaics[t, "f150w"], mosaics[t, "f212n"], D["ra"][i], D["dec"][i], T[t, "f150w", "p"][i], T[t, "f212n", "p"][i], D["ra"], D["dec"], hp)
        q = np.hypot((M[:, 0] - D["ra"][i]) * 0.861, M[:, 1] - D["dec"][i]) * 3600; k = int(np.argmin(q)); h = float(D["f160w_vega"][i])
        agb = c in "FB" and h > 15.7 and h + d[0] > 15.7 and col[i] > 0.7
        R.append(dict(row=int(i), ra=float(D["ra"][i]), dec=float(D["dec"][i]), tile=t, cls=c, other=str(C[o][i]) if test[o][i] else "not testable", d150=d[0], d212=d[1], d090=d[2], sat150=bool(T[t, "f150w", "sat"][i]), f160w=h, f110w=float(D["f110w_vega"][i]), f814w=float(D["f814w_vega"][i]), f475w=float(D["f475w_vega"][i]), G=bool(G[i]), moved=w, agb=bool(agb), mira=[round(float(q[k]), 2), M[k, 2], M[k, 3]] if q[k] < 0.7 else None, earlier=bool(old[i] and T["o007", "f150w", "ok"][i])))
    json.dump(R, open(out, "w"), indent=1); f = lambda s: len(s)
    V = [r for r in R if r["cls"] == "V"]; print("class V before the moved test", f(V), "| moved", f([r for r in V if r["moved"]]), "| left", f([r for r in V if not r["moved"]]))
    for c in "FBS":
        s = [r for r in R if r["cls"] == c]; print("class", c, f(s), "| probable AGB variables", f([r for r in s if r["agb"]]), "| moved", f([r for r in s if r["moved"]]), "| known Miras", f([r for r in s if r["mira"]]))
    print("\nrow      ra        dec      tile cls other         F160W F110W F814W F475W   D150  D212  D090  notes")
    for r in sorted(R, key=lambda r: ("VSFB".index(r["cls"]), r["f160w"])):
        if not r["agb"]:
            print(f"{r['row']:6d} {r['ra']:.5f} {r['dec']:.5f} {r['tile']} {r['cls']}  {r['other'] or 'no class':12s} {r['f160w']:6.2f}{r['f110w']:6.2f}{r['f814w']:6.2f}{r['f475w']:6.2f} {r['d150']:6.2f}{r['d212']:6.2f}{r['d090']:6.2f}  {'sat150 ' if r['sat150'] else ''}{'Mira ' + str(r['mira']) + ' ' if r['mira'] else ''}{'MOVED ' + str(r['moved'][0]) if r['moved'] else ''}")


if __name__ == "__main__":
    main(*sys.argv[1:6])
