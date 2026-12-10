"""Recall of the high-motion branch: injected movers (eu_inject.py) vs eu_hpm.py output on the injection dir, with the
fixed selection rule (eu_select.py). A recovery = selected track for the injected Roman object with |v_fit - v_in| < 0.05"/yr
per axis. With [caldir]: also recall inside the high-motion effective area (20" cells with Euclid detections in >= 5 windows spanning
>= 1 yr and >= 3 Roman objects seen on >= 2 nights, as eu_area.py), cell taken at the injected Roman position.
Usage: python -I eu_recall.py <injdir> <hpm_inj.parquet> [caldir]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_select import select
idir, hf = sys.argv[1], sys.argv[2]
I = pd.read_parquet(os.path.join(idir, "injected.parquet")); H = pd.read_parquet(hf)
S = select(H).set_index("rid")
I["sel"] = I.rid.isin(S.index)
I["ok"] = I.sel & I.rid.map(lambda r: r in S.index and abs(S.vx[r] - I.set_index("rid").vx_in[r]) < 0.05 and abs(S.vy[r] - I.set_index("rid").vy_in[r]) < 0.05)
I["vbin"] = pd.cut(I.v_in, [0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.0])
I["mbin"] = pd.cut(I.mvis, [17, 21, 23, 24, 25, 26])
print(f"injected {len(I)}; selected {I.sel.sum()}; recovered with correct velocity {I.ok.sum()}")
print("recall by |v| (\"/yr):"); print(I.groupby("vbin", observed=True).ok.agg(["mean", "size"]).round(3).to_string())
print("recall by VIS mag for |v| >= 0.3\"/yr:"); print(I[I.v_in >= 0.3].groupby("mbin", observed=True).ok.agg(["mean", "size"]).round(3).to_string())

if len(sys.argv) > 3:
    cd = sys.argv[3]; cell = 20.0
    E = pd.read_parquet(os.path.join(cd, "euc_det.parquet"), columns=["xa", "ya", "t", "stack"]); E = E[np.isfinite(E.xa)]
    E["i"] = np.floor(E.xa / cell).astype(int); E["j"] = np.floor(E.ya / cell).astype(int); E["w"] = np.floor((E.t - E.t.min()) / 30).astype(int)
    g = E.drop_duplicates(["i", "j", "stack"]).groupby(["i", "j"])
    C = pd.DataFrame({"nwin": g.w.nunique(), "span": (g.t.max() - g.t.min()) / 365.25})
    RO = pd.read_parquet(os.path.join(cd, "rom_objects.parquet")); R = RO[RO.rnights >= 2]
    rc = pd.Series(1, index=pd.MultiIndex.from_arrays([np.floor(R.rx / cell).astype(int), np.floor(R.ry / cell).astype(int)])).groupby(level=[0, 1]).size()
    C["rom"] = rc.reindex(C.index).fillna(0) >= 3
    good = set(C[(C.nwin >= 5) & (C.span >= 1) & C.rom].index)
    I["incov"] = [(int(np.floor(x / cell)), int(np.floor(y / cell))) in good for x, y in zip(I.rx, I.ry)]
    J = I[I.incov]
    print(f"inside the effective area: {len(J)} of {len(I)} injections")
    print(J.groupby("vbin", observed=True).ok.agg(["mean", "size"]).round(3).to_string())
    print("inside, |v| >= 0.3\"/yr, by VIS mag:"); print(J[J.v_in >= 0.3].groupby("mbin", observed=True).ok.agg(["mean", "size"]).round(3).to_string())
