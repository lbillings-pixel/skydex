"""Build the Skydex entry for the Euclid DR1 + Roman proper-motion pilot (EDF-N). Every number on the page is computed here
from the tile outputs or parsed from the saved check outputs in eu/entry_out/ (made by tools/eu_entry_outputs.sh).
Writes <repo>/findings/<ID>.md and <repo>/findings/code/<ID>/ (catalogue, scripts, outputs).
Usage (from the roman-survey working folder): python -I tools/eu_entry.py <repo_root>"""
import sys, os, re, shutil, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ID = "euclid-roman-edfn-white-dwarf-candidates"
repo = sys.argv[1]; O = "eu/entry_out"
TILES = [("eu/cal", "102158272", 268.05, 64.62, "post-inspection"), ("eu/cal273", "102158273", 269.163, 64.612, "blind")]
txt = lambda f: open(os.path.join(O, f), encoding="utf-8").read()
def grab(pat, s, cast=float, n=1):
    m = re.search(pat, s, re.S)
    if not m: raise SystemExit(f"pattern not found: {pat}")
    return cast(m.group(n)) if n else m
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v)))

# ---------- catalogue of selected movers (both tiles) ----------
cat = []
for cd, tid, ra0, de0, mode in TILES:
    S = pd.read_csv(os.path.join(cd, "std_char.csv"))
    S["tile"] = tid; S["tile_mode"] = mode
    S = S.merge(pd.read_csv(os.path.join(cd, "nbr_selected.csv")), on=["rid", "cid"], how="left")
    D4 = pd.read_csv("eu/gaia4/movers_dr4.csv"); D4 = D4[D4.tile == cd].reset_index(drop=True)
    assert len(D4) == len(S) and np.allclose(D4.ra, S.ra) and np.allclose(D4.dec, S.dec)
    S = pd.concat([S.reset_index(drop=True), D4.drop(columns=["tile", "ra", "dec"])], axis=1)
    LS = pd.read_csv("eu/ls/ls_movers.csv"); S = S.merge(LS[LS.tile == cd].drop(columns="tile"), on=["rid", "cid"], how="left")
    GE = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))[["rid", "cid", "pmra_error", "pmdec_error"]].drop_duplicates(["rid", "cid"])
    S = S.merge(GE, on=["rid", "cid"], how="left"); S["caldir"] = cd
    cat.append(S)
C = pd.concat(cat, ignore_index=True)
C["mu_low"] = (C.p5 - 3 * C.seff).clip(lower=0.1)
C["M_min"] = C.mvis - 5 * np.log10(600 / (4.74 * C.mu_low / 1000) / 10)
C["blue_wd_candidate"] = (C.vis_j < 0.5) & (C.mvis >= 21) & (C.mvis < 25.5)
C["wd_tier"] = np.where(C.blue_wd_candidate & (C.M_min > 10), "strict", np.where(C.blue_wd_candidate & (C.M_min > 8), "probable", np.where(C.blue_wd_candidate, "blue", "")))
C["Hvis_err"] = 2.1715 * C.seff / C.p5
C["d4_own"] = C.d4_source_id.notna() & ((C.d4_phot_g_mean_mag - C.mvis).abs() < 1.5)  # DR4 match is the mover itself (not a brighter neighbour)
C["nb_flag"] = C.nb_sep < 1.5
C["ls_ok"] = C.along.notna() & (C.sig_perp.abs() < 3) & (C.sig_along > -3)  # LS source is the mover (else another source)
C["ls_conf"] = C.ls_ok & (C.sig_along >= 3)
out = pd.DataFrame({
    "tile": C.tile, "tile_mode": C.tile_mode, "ra_deg": C.ra.round(6), "dec_deg": C.dec.round(6),
    "pmra_cosdec_masyr": C.pm5x.round(2), "pmdec_masyr": C.pm5y.round(2), "pm_masyr": C.p5.round(2), "sigma_eff_masyr": C.seff.round(2),
    "pmra_euclid_only": C.pme5x.round(2), "pmdec_euclid_only": C.pme5y.round(2), "sigma_eff_euclid_only": C.seffe.round(2),
    "n_euclid_epochs": C["ne"].astype(int), "roman_detections": C.rn.astype(int), "roman_nights": C.rnights.astype(int), "rchi2_5par": C.rchi5.round(2),
    "VIS_AB": C.mvis.round(3), "J_E_AB": C.mj.round(3), "H_E_AB": C.mh.round(3), "F062_AB": C.m_f062.round(3), "F146_AB": C.m_f146.round(3), "F184_AB": C.m_f184.round(3),
    "VIS_minus_J": C.vis_j.round(3), "H_VIS": C.Hvis.round(2), "H_VIS_err": C.Hvis_err.round(2), "M_VIS_min_bound": C.M_min.round(2),
    "gaia_dr3_source_id": C.g_source_id.map(lambda v: "" if pd.isna(v) else str(int(v))), "gaia_pmra": C.g_pmra.round(3), "gaia_pmdec": C.g_pmdec.round(3),
    "gaia_dr4_source_id": np.where(C.d4_own, C.d4_source_id.map(lambda v: "" if pd.isna(v) else str(int(v))), ""), "gaia_dr4_pmra": np.where(C.d4_own, C.d4_pmra.round(3), np.nan), "gaia_dr4_pmdec": np.where(C.d4_own, C.d4_pmdec.round(3), np.nan),
    "ls_dr9_offset_along_pm_mas": np.where(C.ls_ok, (C.along * 1000).round(0), np.nan), "ls_dr9_offset_perp_mas": np.where(C.ls_ok, (C.perp * 1000).round(0), np.nan),
    "ls_dr9_sig_along": np.where(C.ls_ok, C.sig_along.round(1), np.nan), "ls_dr9_implied_baseline_yr": np.where(C.ls_ok, C.dt.round(1), np.nan),
    "brighter_roman_neighbour_sep_arcsec": C.nb_sep.round(2), "brighter_roman_neighbour_dmag": C.nb_dm.round(2),
    "catwise2020": C.cw_source_name.fillna(""), "blue_wd_candidate": C.blue_wd_candidate, "wd_tier": C.wd_tier})
codedir = os.path.join(repo, "findings", "code", ID); os.makedirs(codedir, exist_ok=True)
# Correction 2026-12-14: the tile tables hold Gaia source_id as 64-bit floats, which cannot represent it; the exact IDs are
# restored from the Gaia cone files (eu_ids.py). Not rerun since: the tile tables were deleted (see eu_entry_correct.py).
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_ids import exact_ids
out, _, _ = exact_ids(out)
out.sort_values(["blue_wd_candidate", "pm_masyr"], ascending=[False, False]).to_csv(os.path.join(codedir, "catalog.csv"), index=False, lineterminator="\n")

n_tot = len(C); n_g = int(C.g_pmra.notna().sum()); n_ng = n_tot - n_g
per_tile = {t: (int((C.tile == t).sum()), int(((C.tile == t) & C.g_pmra.notna()).sum())) for _, t, *_ in TILES}
g = C[C.g_pmra.notna()]; dgx, dgy = g.pm5x - g.g_pmra, g.pm5y - g.g_pmdec
zg = np.maximum(np.abs(dgx) / np.hypot(g.seff, g.pmra_error), np.abs(dgy) / np.hypot(g.seff, g.pmdec_error)); n_g3 = int((zg < 3).sum())
ng = C[C.g_pmra.isna()]
g4 = txt("gaia4.txt"); d4_n, d4_out = grab(r"all movers with DR4 PM: (\d+)", g4, int), grab(r"worst axis > 3 sigma \(ours\+DR4 errors\): (\d+)", g4, int)
d4_new = C[C.g_pmra.isna() & C.d4_own & C.d4_pmra.notna()]; d4_bad = C[C.d4_source_id.notna() & ~C.d4_own]
n_nogaia = int((C.g_pmra.isna() & ~(C.d4_own & C.d4_pmra.notna())).sum())
d4_dev = np.hypot(d4_new.pm5x - d4_new.d4_pmra, d4_new.pm5y - d4_new.d4_pmdec)
nb = txt("nbr.txt"); nb_rows = re.findall(r"(brighter Roman neighbour within 1.0-1.5\"|none within 2\")\s+VIS 21-25.5: targets\s+(\d+)\s+selected\s+(\d+)", nb)
nbB = C[C.blue_wd_candidate & C.nb_flag]
ls = txt("ls.txt")
sp = txt("spec.txt"); sp_d = grab(r"DESI DR1 spectra (\d+) \(([^)]*)\)", sp, n=0).groups(); sp_s = grab(r"SDSS DR18 spectra (\d+)", sp, int); sp_hit = grab(r"total spectra within 2\" of the 12 candidates: (\d+)", sp, int)
lsv = grab(r"red movers without Gaia \(validation\): n (\d+); median implied dt ([0-9.]+) yr \(robust scatter ([0-9.]+)\); along > 3 null-sigma: (\d+); median perp/null-sigma ([0-9.]+); \|perp\| > 3 null-sigma: (\d+)", ls, n=0).groups()
lsr = re.findall(r"LS mid-epochs ([0-9.]+)-([0-9.]+) \(median span ([0-9.]+) yr\); baseline to Euclid ([0-9.]+)-([0-9.]+) yr; measured / predicted offset: median ([0-9.]+) \(robust scatter ([0-9.]+), n (\d+)\)", ls)
assert len(lsr) == 2; lsr_red, lsr_blue = lsr
ps2 = txt("plxsub.txt"); conf_plx = grab(r"motion confirmed by the Legacy Surveys: n (\d+)\s+stacked parallax ([+-][0-9.]+) \+- ([0-9.]+)", ps2, n=0).groups()
lsn = grab(r"null set .*?: n (\d+); median offset LS - ours ([+-]\d+), ([+-]\d+) mas", ls, n=0).groups()
lsnull = {int(lo): (int(a), int(b)) for lo, a, b in re.findall(r"null VIS (\d+)-[0-9.]+: n\s+\d+\s+robust scatter per axis (\d+), (\d+) mas", ls)}
lsun = {(round(float(a), 4), round(float(b), 4)): (c, t, rr, sp) for _, a, b, _, c, t, rr, sp in re.findall(r"(\S+) ([0-9.]+) ([+-][0-9.]+) VIS ([0-9.]+): (nearest LS (\w+) r ([0-9.]+) at ([0-9.]+)\"|no LS source within 3\")", ls)}
env = txt("envelope.txt"); envrel = [(float(a), float(b)) for a, b in re.findall(r"([0-9.]+):([+-][0-9.]+)", env.splitlines()[0])]
bprp05 = float(np.interp(0.5, [b for a, b in envrel], [a for a, b in envrel]))
env_blue = grab(r"reference stars with VIS-J < 0.5: (\d+); .*?with VIS < 18.5: (\d+)", env, n=0).groups()
cwid = [float(x) for cd, *_ in TILES for pr in re.findall(r"core width ([0-9.]+) ([0-9.]+)", txt(f"wd_{os.path.basename(cd)}.txt")) for x in pr]
ngr = ng[~ng.blue_wd_candidate & (ng.vis_j >= 0.5)]; ngb = ng[(ng.vis_j < 0.5) & ~ng.blue_wd_candidate]
B = C[C.blue_wd_candidate].sort_values("mvis").reset_index(drop=True)
assert len(B) == 12 and B.g_source_id.isna().all(), "blue list changed"
n_conf = int(B.ls_conf.sum()); Bc = B[B.ls_conf]; Bw = B[B.ls_ok & ~B.ls_conf]
def lsnote(r):
    if r.ls_ok: return f"{r.along * 1000:+.0f} mas ({r.sig_along:.1f} sigma), {r.ratio:.2f} x predicted"
    if pd.notna(r.along): return f"LS match is another source {np.hypot(r.along, r.perp):.2f}\" away"
    u = lsun.get((round(r.ra, 4), round(r.dec, 4)))
    if u and u[1]: return f"blended in LS ({u[1]} source, r {u[2]}, {u[3]}\" away)"
    return "not detected in LS"
B["lsnote"] = [lsnote(r) for r in B.itertuples()]
untest = B[~B.ls_ok]
i6 = next(i for i, r in B.iterrows() if r.lsnote.startswith('blended')); u6 = lsun[(round(B.ra[i6], 4), round(B.dec[i6], 4))]
tiers = B.wd_tier.value_counts().to_dict()

# ---------- parsed check outputs ----------
std = {t: txt(f"std2_{os.path.basename(cd)}.txt") for cd, t, *_ in TILES}
kval = {t: grab(r"error inflation k = ([0-9.]+)", s) for t, s in std.items()}
def ctl(s):
    rows = re.findall(r"VIS ([0-9.]+)-([0-9.]+):\s+(\d+)\s+(\d+) \(([0-9.]+)\)\s+(\d+)\s+(\d+) \(([0-9.]+)\)\s+(\d+)\s+(\d+)", s)
    return [tuple(float(x) for x in r) for r in rows]
CT = {t: ctl(s) for t, s in std.items()}
gal_n = int(sum(r[5] for t in CT for r in CT[t])); gal_sel = int(sum(r[6] for t in CT for r in CT[t]))
gal_n23 = int(sum(r[5] for t in CT for r in CT[t] if r[1] <= 23)); gal_sel23 = int(sum(r[6] for t in CT for r in CT[t] if r[1] <= 23))
agn_n = int(sum(r[8] for t in CT for r in CT[t])); agn_sel = int(sum(r[9] for t in CT for r in CT[t]))
tgt_n = sum(r[2] for t in CT for r in CT[t])
chk = txt("checks.txt"); plt_ = txt("plxtests.txt")
eo5 = sum(int(x) for x in re.findall(r"eu/cal\S*\s+\d+\s+(\d+)\s+\d+", chk))
flat = grab(r"b_flat_blue\s+movers ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0); flat_m, flat_e = float(flat.group(1)), float(flat.group(2))
assert abs(float(grab(r"all 12: n 12\s+stacked parallax ([+-][0-9.]+)", txt("plxsub.txt"))) - flat_m) < 0.006, "plxsub does not reproduce plxtests"
pw = grab(r"c_piecewise\s+movers ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0); pw_m = float(pw.group(1))
lin = grab(r"a_linear\s+movers ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0); lin_m = float(lin.group(1))
nul = grab(r"b_flat_blue\s+movers [+-][0-9.]+; matched control subsets: mean ([+-][0-9.]+), sd ([0-9.]+); fraction >= movers ([0-9.]+)", plt_, n=0)
nul_m, nul_sd, nul_f = float(nul.group(1)), float(nul.group(2)), float(nul.group(3))
t272 = grab(r"eu/cal\s+movers n (\d+): ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0); t273 = grab(r"eu/cal273\s+movers n (\d+): ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0)
eom = grab(r"Euclid-only parallax, movers: ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0); eoc = grab(r"Euclid-only parallax, control: ([+-][0-9.]+) \+- ([0-9.]+)", plt_, n=0)
inj = re.findall(r"(selected|not selected)\s+n\s+(\d+)\s+raw stacked parallax ([+-][0-9.]+) \+- ([0-9.]+)", plt_)
zpb = re.findall(r"VIS-J ([+-][0-9.]+) to ([+-][0-9.]+): n\s+(\d+)\s+median ([+-][0-9.]+)", chk)
env = re.findall(r"VIS-J ([+-][0-9.]+) to ([+-][0-9.]+): Gaia normal stars n\s+(\d+)\s+H_VIS max\s+([0-9.]+)", chk)
area = {t: (grab(r"standard area .*?: ([0-9.]+) deg2", txt(f"area_{os.path.basename(cd)}.txt")), grab(r"high-motion area .*?: ([0-9.]+) deg2", txt(f"area_{os.path.basename(cd)}.txt"))) for cd, t, *_ in TILES}
hsel = {t: [int(x) for x in re.findall(r"-> selected (\d+)", txt(f"hpm_select_{os.path.basename(cd)}.txt"))] for cd, t, *_ in TILES}
def inrec(s):
    blk = s.split("inside the effective area")[1]
    rows = re.findall(r"\(([0-9.]+), ([0-9.]+)\]\s+([0-9.]+)\s+(\d+)", blk.split("inside, |v|")[0])
    hi = [(float(a), float(b), float(c), int(d)) for a, b, c, d in rows if float(a) >= 0.3]
    return sum(r[2] * r[3] for r in hi) / sum(r[3] for r in hi)
rec = {t: inrec(txt(f"hpm_recall_{os.path.basename(cd)}.txt")) for cd, t, *_ in TILES}
rec_drop = inrec(txt("hpm_recall_dropout_cal.txt"))
r273 = re.findall(r"\(([0-9]+), ([0-9]+)\]\s+([0-9.]+)\s+([0-9.]+)\s+(\d+)", txt("chain_cal273.log").split("== std recall")[1].split("by VIS mag")[0])
srec = {f"{a}-{b}": float(d) for a, b, c, d, e in r273}
fd = txt("floordiag.txt"); fd_other = grab(r"floor of the other tile: .*?-> selected (\d+)", fd, int)
cal_rms = {"102158272": grab(r"rms mas median ([0-9.]+)", txt("calib_cal.log")), "102158273": grab(r"rms mas median ([0-9.]+)", txt("chain_cal273.log"))}
gaia_lines = {t: re.findall(r"G (\d+)-(\d+): n\s+(\d+)\s+median d\(pmra\*,pmdec\) ([+-][0-9.]+) ([+-][0-9.]+) mas/yr\s+robust scatter ([0-9.]+) ([0-9.]+)", txt(f"chain_{os.path.basename(cd)}.log")) for cd, t, *_ in TILES}
g1821 = [(int(n), float(sx), float(sy)) for t in gaia_lines for lo, hi, n, mx, my, sx, sy in gaia_lines[t] if int(lo) >= 18]
ned = txt("ned.txt"); ned_tot = grab(r"total matches: (\d+)", ned, int); ned_n = grab(r"^n (\d+)", ned, int)
gn = txt("gaianull.txt"); gn_n = grab(r"total: (\d+) of (\d+)", gn, int, 2); gn_p = grab(r"total: (\d+) of", gn, int); gn_ul = grab(r"upper limit on the rate ([0-9.]+)", gn)
gn_raw = sum(int(x) for x in re.findall(r"residual \|PM\|/sigma_eff >= 5: (\d+)", gn))
ps = txt("plxscale.txt"); ps_s, ps_se, ps_c, ps_ce = (float(x) for x in grab(r"ours_corrected = ([0-9.]+) \(\+- ([0-9.]+)\) x Gaia ([+-][0-9.]+) \(\+- ([0-9.]+)\)", ps, n=0).groups())
ps_n = grab(r"stars n (\d+)", ps, int); ps_rng = grab(r"Gaia parallax ([0-9.]+-[0-9.]+) mas, VIS-J ([+-][0-9.]+\.\.[+-][0-9.]+)", ps, n=0).groups()
wdc = txt("wdctl.txt"); wd_line = grab(r"Gaia (\d+): G ([0-9.]+) BP-RP ([+-][0-9.]+) M_G ([0-9.]+) plx ([0-9.]+)\+-[0-9.]+ PM ([0-9.]+) \| ours: VIS ([0-9.]+) .*?PM ([0-9.]+) .*?selected (\w+)", wdc, n=0).groups()
bo = txt("brightout.txt"); bo_rows = re.findall(r"\((\d+), (\d+)\]\s+(\d+)\s+([0-9.]+)\s+([0-9.]+)", bo)
bo4 = [float(r[4]) for r in bo_rows if 17 <= int(r[0]) and int(r[1]) <= 21]
wd_rchi = grab(r"1092\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+([0-9.]+)", bo)
b33 = grab(r"\[plx\] Gaia stars with VIS-J < 0: n (\d+)", plt_, int)
r272 = re.findall(r"\(([0-9]+), ([0-9]+)\]\s+([0-9.]+)\s+([0-9.]+)\s+(\d+)", txt("std_recall_cal.txt").split("by VIS mag")[0])
srec2 = {f"{a}-{b}": float(d) for a, b, c, d, e in r272}
cw12 = int((B.cw_source_name.notna() & (B.cw_source_name != "")).sum())
g_off = [float(x) for t in gaia_lines for lo, hi, n, mx, my, sx, sy in gaia_lines[t] if int(lo) >= 18 for x in (mx, my)]
dedupe = grab(r"within 2\" of a eu/cal paired object: (\d+)", txt("dedupe.txt"), int)

lead = B.sort_values("p5", ascending=False).iloc[0]; lead_no = int(lead.name) + 1
A_std = sum(v[0] for v in area.values()); A_hpm = sum(v[1] for v in area.values())
d_pc = 1000 / flat_m; d_lo, d_hi = 1000 / (flat_m + flat_e), 1000 / max(flat_m - flat_e, 0.1)
Mvis_mid = 22.75 + 5 * np.log10(flat_m / 100)
vt = 4.74 * B.p5 / 1000 * d_pc

# ---------- plot series (reduced proper-motion diagram) ----------
GA = []
for cd, *_ in TILES:
    M = pd.read_csv(os.path.join(cd, "gaia_compare.csv")); GA.append(M)
G = pd.concat(GA)
ref = pd.read_csv("eu/cal/envelope_ref.csv")  # eu_envelope.py: unsaturated, VIS-J consistent with BP-RP
pts = lambda d, x, y, e=None: [[round(float(a), 3), round(float(b), 2)] + ([round(float(c), 2)] if e is not None else []) for a, b, c in zip(d[x], d[y], d[e] if e is not None else d[x])]
s_ref = pts(ref, "vj", "H")
mv = C[C.mvis >= 18]
s_gaia = pts(mv[mv.g_pmra.notna()], "vis_j", "Hvis", "Hvis_err")
s_red = pts(mv[mv.g_pmra.isna() & ~mv.blue_wd_candidate], "vis_j", "Hvis", "Hvis_err")
s_blue = pts(B, "vis_j", "Hvis", "Hvis_err")

def yl(v): return "null" if v is None else v
def series_yaml(label, color, style, P):
    s = f"      - label: \"{label}\"\n        color: '{color}'\n        style: {style}\n        points:\n"
    return s + "".join(f"          - {p}\n" for p in P)

# ---------- page text ----------
cand_rows = "\n".join(
    f"| {i + 1} | {r.ra:.6f} | {r.dec:+.6f} | {r.tile}{' (blind)' if r.tile_mode == 'blind' else ''} | {r.mvis:.2f} | {r.mj:.2f} | {r.mh:.2f} | {r.vis_j:+.2f} | "
    f"{r.pm5x:+.1f} | {r.pm5y:+.1f} | {r.seff:.1f} | {r.pe5:.1f} | {r.Hvis:.1f} | {r.M_min:.1f} | {r.wd_tier} | {r.lsnote} | {'brighter Roman neighbour %.2f\" (%.1f mag brighter)' % (r.nb_sep, r.nb_dm) if r.nb_sep < 1.5 else ''} |"
    for i, r in enumerate(B.itertuples()))
zp_txt = "; ".join(f"{float(a):+.1f} to {float(b):+.1f}: {float(m):+.2f} mas (n {n})" for a, b, n, m in zpb)
env_txt = "; ".join(f"{float(a):+.1f} to {float(b):+.1f}: {float(h):.1f}" for a, b, n, h in env[:3])
gaia_n = sum(n for n, _, _ in g1821); gs_lo = min(min(sx, sy) for _, sx, sy in g1821); gs_hi = max(max(sx, sy) for _, sx, sy in g1821)

md = f"""---
id: {ID}
name: "12 faint white-dwarf candidates from Euclid DR1 deep-field and Roman astrometry (EDF-N)"
batch_count: 12
short_description: "Twelve faint blue stars with measured motions near the north ecliptic pole: white-dwarf candidates ~500 pc away"
claim: "In two Euclid Deep Field North tiles ({A_std:.2f} deg2), Euclid DR1's 26 epochs plus Roman commissioning images give proper motions for {n_tot} point sources ({n_nogaia} without a Gaia DR3 or DR4 proper motion); 12 blue movers at VIS 21.6-25.0 are white-dwarf candidates: no Gaia counterpart, motion confirmed for {n_conf} of them by Legacy Surveys positions from about {float(lsr_blue[0]):.0f} ({float(lsr_blue[3]):.1f} years before Euclid), and a stacked parallax of {flat_m:+.1f} +- {flat_e:.1f} mas."
claim_type: new discovery
kind: white-dwarf-candidates-proper-motion
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-10'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 30
  survey: auto
  blink_surveys: []
  scale_label: '30" across; centred on candidate {lead_no}, the fastest (RA {lead.ra:.5f}, Dec {lead.dec:+.5f}), position at the Euclid epoch ~2024.6'
coords:
  ra_deg: {lead.ra:.6f}
  dec_deg: {lead.dec:.6f}
  epoch_mjd: 60544.1
identifiers:
  - "Euclid DR1 MER tiles 102158272 and 102158273 (Euclid Deep Field North)"
  - "Roman WFI commissioning program 1042"
summary_rows:
  - label: movers
    value: "{n_tot} ({n_g} with Gaia DR3 PM, {n_nogaia} with no Gaia PM)"
    dim: "point sources, |PM|/sigma >= 5, motion also seen in Euclid alone"
  - label: WD candidates
    value: "12 (VIS 21.6-25.0)"
    dim: "VIS-J < 0.5; tiers: {tiers.get('strict', 0)} strict, {tiers.get('probable', 0)} probable, {tiers.get('blue', 0)} blue only"
  - label: earlier epoch
    value: "{n_conf}/12 confirmed"
    dim: "Legacy Surveys DR9 (~{float(lsr_blue[0]):.0f}) offset along -PM > 3 sigma; offset / predicted {float(lsr_blue[5]):.2f} (red validation {float(lsr_red[5]):.2f})"
  - label: stacked parallax
    value: "{flat_m:+.2f} +- {flat_e:.2f} mas"
    dim: "12 candidates; matched controls {nul_m:+.2f} (sd {nul_sd:.2f}); Euclid alone {float(eom.group(1)):+.2f}"
  - label: Gaia check
    value: "{n_g3}/{n_g} agree within 3 sigma (DR3)"
    dim: "DR4: {len(d4_new)} more agree; ours - DR3: median {np.median(dgx):+.1f}, {np.median(dgy):+.1f} mas/yr; max |diff| {np.hypot(dgx, dgy).max():.1f}"
  - label: false positives
    value: "{gal_sel}/{gal_n} galaxies, {agn_sel}/{agn_n} AGN"
    dim: "zero-motion controls, same rule ({gal_sel23}/{gal_n23} galaxies at VIS < 23); Gaia stars made stationary: {gn_p}/{gn_n}"
  - label: fast movers
    value: "none found > 0.2\\"/yr"
    dim: "{A_hpm:.3f} deg2; in-area recall at >= 0.3\\"/yr {rec['102158272']:.2f} / {rec['102158273']:.2f} (two tiles)"
viewer_data:
  export_pill: "Euclid DR1 + Roman · EDF-N · 12 faint white-dwarf candidates · stacked parallax {flat_m:+.1f} +- {flat_e:.1f} mas"
  plot:
    mode: scatter
    x_label: "Euclid VIS - J_E colour (AB mag)"
    y_label: "Reduced proper motion H_VIS = VIS + 5 log10(PM / 1\\"/yr) + 5"
    invert_y: true
    legend_pos: bottom-left
    annotations:
      - x: {lead.vis_j:.3f}
        y: {lead.Hvis:.2f}
        text: "candidate {lead_no} (cutout)"
        align: left
        color: '#b91c1c'
    series:
{series_yaml("Normal Gaia stars (parallax/error > 5, M_G < 10; unsaturated, VIS-J consistent with BP-RP)", "#9ca3af", "points", s_ref)}{series_yaml("Our movers matching Gaia DR3 (our PM)", "#2563eb", "points", s_gaia)}{series_yaml("Our movers without Gaia DR3 PM (not among the 12)", "#0f766e", "points", s_red)}{series_yaml("12 white-dwarf candidates (VIS 21.6-25.0, no Gaia source)", "#b91c1c", "points", s_blue)}reproduce:
  command: "sh tools/run_pilot.sh <ecat_dir> <caldir> <ra0> <dec0>; python -I tools/eu_std2.py <caldir>; sh tools/eu_entry_outputs.sh; python -I tools/eu_entry.py <repo_root>   # from a folder holding tools/ (these scripts) and eu/ (inputs); see data_inputs"
  files:
    - path: findings/code/{ID}/catalog.csv
      label: "All {n_tot} selected movers: positions, proper motions (full and Euclid-only), photometry, Gaia/CatWISE matches, WD flags"
    - path: findings/code/{ID}/PLAN.md
      label: "Pre-registered plan and dated amendments (which rules came after inspection is stated)"
__FILES__
  repo: null
  data_inputs: "Euclid DR1 MER per-stack FINAL-CAT catalogues and product XMLs (epochs) for tiles 102158272 and 102158273 from the IRSA open-data bucket (https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/catalogs/MER_FINAL_CATALOG/); Roman WFI program 1042 L4 per-exposure catalogues from the STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1042/L4/), 29 columns read by HTTP range; Gaia DR3 (ESA archive TAP, 0.75 deg cone); CatWISE2020 (IRSA TAP). About 1.5 GB of catalogue columns, not kept in the repo."
credit:
  observed_by: "ESA Euclid (VIS and NISP, DR1 deep-field stacks, 2023-09 to 2025-05); NASA Nancy Grace Roman Space Telescope WFI, commissioning program 1042 (2026-10-24 to 2026-12-06)"
  measured_by: "Euclid MER and Roman SOC pipelines (catalogues); cross-epoch astrometric calibration, proper motions, parallaxes, controls, injections and selection by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Euclid DR1 (Euclid Deep Field North) + Roman WFI commissioning program 1042"
  release: "Euclid DR1 as served by IRSA on 2026-12-10; Roman public files as served on 2026-12-10"
  usage_rules: "Both public with no proprietary period. Roman commissioning catalogues are not tuned for flight data (STScI)."
known_check:
  date: "2026-12-10"
  sources:
    - "Gaia DR3 (all sources, any astrometric solution): no source within 1\\" of any of the 12 candidates; {n_g} of the {n_tot} movers have Gaia proper motions and all agree with ours"
    - "Gaia DR4 (ESA archive, gaia_source, cones of 0.45 deg; our positions moved to the DR4 epoch with our proper motions): none of the 12 candidates within 1\\"; {d4_n} movers have a DR4 proper motion and {d4_n - d4_out} agree; the exception is a VIS 22.5 mover whose DR4 match is a G {d4_bad.d4_phot_g_mean_mag.min():.1f} neighbour {d4_bad.d4_sep.min():.2f}\\" away (flagged); {len(d4_new)} movers without a DR3 proper motion have their own in DR4, all agreeing (largest difference {d4_dev.max():.1f} mas/yr; DR4 marks their astrometry unreliable)"
    - "Spectroscopy, DESI DR1 (NOIRLab Data Lab) and SDSS DR18 (SkyServer): {sp_d[0]} DESI spectra in the field ({sp_d[1]}) and {sp_s} SDSS spectra; {sp_hit} within 2\\" of the 12 candidates"
    - "NED TAP (IPAC; service checked: {ned_n} objects in the 0.4 deg field): {ned_tot} objects within 3\\" of the 12 candidates"
    - "CatWISE2020 (IRSA): {cw12} of the 12 candidates {'has' if cw12 == 1 else 'have'} a CatWISE source within 2\\""
    - "Euclid DR1 photo-z / spectroscopy (PHZ, SPE products): none exist for these tiles"
    - "Legacy Surveys DR9 north (NOIRLab Data Lab TAP): used as an independent earlier epoch (Evidence), not as a list of known objects"
    - "Literature (web search, 2026-12-10; ADS not queried): no paper found on proper motions or parallaxes from Euclid deep-field multi-epoch catalogues or from Euclid + Roman. Nearest: Euclid Q1 ultracool dwarfs in the deep fields (Euclid + AllWISE proper motions; arXiv:2503.22559), the Euclid DR1 search for companions to Gaia-selected white dwarfs (arXiv:2611.36036), a proposal for a second Euclid epoch (arXiv:2510.23694)"
    - "SIMBAD (CfA mirror, TAP; checked 2026-12-10, after publication, because the CDS hosts were down): no object within 5\\" of any of the 12 candidates"
    - "VizieR, all-catalogue cone of 2\\" (CfA mirror): photometric catalogues (Euclid DR1 MER and EDF-N source lists, Legacy Surveys DR8, BASS DR3, SDSS, Pan-STARRS DR2) and three listings that bear on the claim (cds_check.txt, cds_tables.txt): (a) 8 of the 12 (#1, #3, #4, #5, #6, #7, #8, #10) are in the galaxy sample of the Cosmic DAWN stellar-mass-function paper (A&A 708, A104; J/A+A/708/A104), which keeps a source only if galaxy templates fit it better than its stellar templates (Pickles main-sequence stars, the four hot DA standards of Bohlin et al. 1995, brown dwarfs); the other 4 are in its table but not its sample (the table gives no reason per object); (b) 6 of the 12 have galaxy+AGN template fits in a Euclid SED table (J/A+A/712/A182; not limited to X-ray sources); (c) candidate 1 is a Legacy Surveys blue-horizontal-branch candidate in Amarante et al. 2024 (J/A+A/690/A166, 0.20\\", P_BHB 0.23), which would put it at ~150 kpc, impossible with its 30 mas/yr motion. No spectral class or spectroscopic redshift for any of the 12"
    - "VizieR, targeted 5\\" cones (the all-catalogue cone has missed tables before), rerun on 2026-12-11 with a positive control for each object table (the same cone at the table's own first row must return that row) and with every reply required to echo its query position (cds_targeted_v2.txt; the first run, cds_targeted.txt, had no controls and saved no raw replies): Gentile Fusillo et al. 2019 and 2021 Gaia white dwarfs, Kepler et al. 2016 SDSS white dwarfs, Kleinman et al. 2013 SDSS DR7 white dwarfs, Best et al. 2018 PS1 ultracool dwarfs, Skrzypek et al. 2016 UKIDSS brown dwarfs, Carnero Rosell et al. 2019 DES ultracool dwarfs: no row; the BHB list above returns its row. The 12 move at most 53 mas/yr (Measured), less than 1.5\\" since SDSS began imaging in 1998. Kepler et al. 2021 SDSS white dwarfs: VizieR derives this table's positions from Galactic l, b rounded to 0.1 deg, so a 5\\" cone cannot test it; matched whole instead (2410 rows, positions parsed from their SDSS names): no row within 24.6 deg of any candidate (kepler21_full.txt)"
  result: "No catalogue identifies any of the 12 as a known star or white dwarf, and none has a spectrum. One SED-based classification pulls against the claim: the Cosmic DAWN fit prefers galaxy templates for 8 of the 12 (see Confidence). Candidate 1's BHB-candidate listing is ruled out by its proper motion"
reported_to: "not yet"
---

## Evidence

**Data and method.** Euclid DR1 gives 26 independent catalogue stacks of tile 102158272 and 26 of tile 102158273 (16 single-visit and 10 deep stacks each; no observation is shared between stacks), spread over 2023-09 to 2025-05. Roman program 1042 imaged the same sky in F062/F146/F184 between 2026-10-24 and 2026-12-06. Every Euclid stack and every Roman exposure x detector is re-registered onto one frame defined by compact galaxies (polynomial fits; median galaxy residual 11-12 mas per Euclid stack, {min(cal_rms.values()):.1f}-{max(cal_rms.values()):.1f} mas per Roman frame (median)), so proper motions are relative to galaxies, i.e. absolute. Each object gets a five-parameter fit (position, proper motion, parallax; the field is 2 deg from the ecliptic pole, so parallax traces a near-circle) to all Euclid epochs plus the mean Roman position, and a separate fit to Euclid alone.

**Selection rule** (written before the second tile was processed; see PLAN.md): Euclid point-like (point_like_prob > 0.5), detected in VIS in >= 80% of epochs, compact in Roman, no Roman neighbour within 1"; |PM| >= 5 sigma_eff with sigma_eff = sqrt((k sigma)^2 + (3 mas/yr)^2) and k = {kval['102158272']:.2f}/{kval['102158273']:.2f} from Gaia stars; |PM| >= 3x the galaxy PM scatter at that magnitude; >= 2 Roman nights; the Euclid-only fit must show the motion at >= 3 sigma and agree within 3 sigma; reduced chi2 < 3.

**Known-object test.** Gaia DR3 stars at G 18-21 ({gaia_n} matches over the two tiles): our proper motions agree with Gaia's to {gs_lo:.1f}-{gs_hi:.1f} mas/yr per axis, with median offsets of {min(g_off):+.1f} to {max(g_off):+.1f} mas/yr per axis and magnitude bin (on tile 102158272 the same offset appears for WISE-selected AGN, so it is a point-source systematic in our frame, not Gaia's). {n_g3} of the {n_g} selected movers that have Gaia DR3 proper motions agree within 3 sigma per axis (sigma_eff and Gaia's errors; largest {zg.max():.1f} sigma): median ours - Gaia {np.median(dgx):+.1f}, {np.median(dgy):+.1f} mas/yr, scatter {mad(dgx):.1f}, {mad(dgy):.1f}, largest difference {np.hypot(dgx, dgy).max():.1f} mas/yr. Gaia DR4 adds {len(d4_new)} movers that had no DR3 proper motion (G ~21); all agree with ours (largest difference {d4_dev.max():.1f} mas/yr; gaia4.txt). There is no faint white dwarf with a Gaia proper motion to test on: the only Gaia white dwarf in the area (Gaia DR3 {wd_line[0]}, G {wd_line[1]}, BP-RP {wd_line[2]}) is in Euclid VIS's saturation regime (VIS {wd_line[6]}); its fit is poor (reduced chi2 {wd_rchi:.0f}; our PM {wd_line[7]} against Gaia's {wd_line[5]} mas/yr) and the rule rejects it (wdctl.txt). More generally, up to {max(bo4):.1%} of Gaia stars per magnitude bin at VIS 17-21 lie more than 4 sigma_eff from Gaia (brightout.txt); the next test asks whether such outliers can pass the rule.

**Independent earlier epoch (Legacy Surveys DR9 north).** BASS/MzLS images give positions at a mean epoch of about {float(lsr_blue[0]):.1f} (catalogue mjd_min-mjd_max midpoints; median span {float(lsr_red[2]):.1f} yr), {float(lsr_blue[3]):.1f} years before our Euclid reference epoch; for these faint, non-Gaia sources they are fitted independently of Gaia. After removing the median offset of {lsn[0]} slow, non-selected, non-Gaia point sources ({lsn[1]}, {lsn[2]} mas), their scatter per axis is {lsnull[21][0]}-{lsnull[22][1]} mas at VIS 21-23 and {lsnull[23][0]}-{lsnull[23][1]} at VIS 23-24 (ls.txt). Each mover's offset is projected onto its own motion: a real mover sits behind by |PM| x (years between the epochs). Validation on the {lsv[0]} matched red movers without Gaia: {lsv[3]} are displaced along -PM by more than 3 sigma, none sideways by more than 3 sigma, and the measured offset is {float(lsr_red[5]):.2f} (robust scatter {float(lsr_red[6]):.2f}) of the predicted one, so the amplitude of our proper motions is right. The 12 candidates: {n_conf} at more than 3 sigma (offsets {Bc.along.min() * 1000:.0f}-{Bc.along.max() * 1000:.0f} mas; {Bc.ratio.min():.2f}-{Bc.ratio.max():.2f} of the predicted offset){'' if not len(Bw) else ', ' + str(len(Bw)) + ' more in the right direction at ' + ', '.join(f'{v:.1f}' for v in Bw.sig_along) + ' sigma'}; {len(untest)} cannot be tested ({'; '.join(f'#{i + 1}: ' + r.lsnote for i, r in B.iterrows() if not r.ls_ok)}). Over the {lsr_blue[7]} measurable candidates the measured offset is {float(lsr_blue[5]):.2f} (robust scatter {float(lsr_blue[6]):.2f}) of the predicted one, about 2 sigma below the red movers' value; we do not know why (band-dependent LS epochs, or our blue-star proper motions about 10% high, which would raise M_min by about 0.2 mag). This test was added after the rule was frozen; it has no tuned parameters (1.5\" match radius, compact LS types).

**Stellar false-positive test.** Subtracting each Gaia star's proper motion from ours turns {gn_n} Gaia-matched targets (VIS 16-24, mostly 17-21) into stationary point sources carrying our real point-source errors. {gn_raw} of them exceed 5 sigma_eff on the raw residual; {gn_p} pass the full rule (95% upper limit {gn_ul:.2%}; gaianull.txt). The chi2 and Euclid-only cuts remove the tail.

**Close neighbours.** The rule excludes targets with a Roman neighbour within 1\". Among faint targets (VIS 21-25.5), those with a brighter Roman neighbour 1.0-1.5\" away are selected at {nb_rows[0][2]}/{nb_rows[0][1]} against {nb_rows[1][2]}/{nb_rows[1][1]} without one within 2\" (nbr.txt): too few to call, so the {int(C.nb_flag.sum())} selected movers with such a neighbour are flagged in catalog.csv, not removed. One of them is candidate {int(np.where(B.nb_sep.values < 1.5)[0][0]) + 1} below.

**Zero-motion controls through the identical rule.** Galaxies: {gal_sel} of {gal_n} selected ({gal_sel23} of {gal_n23} at VIS < 23). WISE-colour AGN matched to point-like objects: {agn_sel} of {agn_n} (too few for a rate). Non-selected blue point sources (mostly quasars): their PM/sigma_eff core width (MAD) is {min(cwid):.2f}-{max(cwid):.2f} per axis and VIS bin (wd_*.txt), so sigma_eff is conservative for faint blue sources.

**Recall (injections through the whole pipeline).** Real stationary point sources were given synthetic motions and re-clustered, re-paired and re-fitted. Standard branch, tiles 102158272 / 102158273: {srec2['30-50']:.2f} / {srec['30-50']:.2f} at 30-50 mas/yr, {srec2['50-80']:.2f} / {srec['50-80']:.2f} at 50-80, {srec2['120-200']:.2f} / {srec['120-200']:.2f} at 120-200; lower at the edges: {srec2['20-30']:.2f} / {srec['20-30']:.2f} at 20-30 and {srec2['200-300']:.2f} / {srec['200-300']:.2f} at 200-300 (Roman-Euclid pairing radius), 0 above 300 (the high-motion branch covers those).

**Blind test.** Tile 102158272 was analysed first and its rule was tuned after inspection; the rule was then frozen with predicted counts and run once on tile 102158273 (no objects in common: {dedupe} within 2"). Outcome: high-motion survivors 0 (predicted 0); selected {per_tile['102158273'][0]} against ~42 predicted (PLAN.md; a miss, outside 2 sigma; the galaxy PM floor at VIS < 21 rests on fewer than 30 bright galaxies per tile, and with tile 102158272's floor the count is {fd_other}; all {per_tile['102158273'][1]} of its selections with Gaia PMs agree with Gaia, so the excess is real movers); blue movers 5 against ~4.4; strict white-dwarf tier 0 against ~0.8; parallax excess positive, as required.

**Why the 12 blue movers are white-dwarf candidates.**
1. Colour and motion: VIS-J < 0.5 corresponds to Gaia BP-RP below about {bprp05:.1f} (unsaturated Gaia stars measured in our photometry; envelope.txt). At the 3-sigma lower limit of each proper motion, a star brighter than M_VIS 8 would need more than 600 km/s across the sky for {int((B.M_min > 8).sum())} of the 12 (column M_min; reduced proper motions H_VIS {B.Hvis.min():.1f}-{B.Hvis.max():.1f}). Main-sequence stars and subdwarfs this blue are brighter than that (judgment: roughly M_VIS 4-7); the other {int((B.M_min <= 8).sum())} rest on test 2. We could not build an empirical normal-star envelope in our own photometry at these colours: {env_blue[1]} of the {env_blue[0]} blue Gaia reference stars are saturated in VIS, and their colours are unreliable.
2. Parallax: individual parallaxes are too noisy (+-{B.splx_e.min():.1f} to {B.splx_e.max():.1f} mas), but the stack is not. Our parallax zero-point depends on colour (Gaia stars, ours - Gaia: {zp_txt}), probably a chromatic centroid shift in the broad VIS band that turns with the spacecraft roll over the year. With the zero-point from blue Gaia stars, the 12 stack to {flat_m:+.2f} +- {flat_e:.2f} mas ({pw_m:+.2f} with a piecewise zero-point; {lin_m:+.2f} with a linear one that over-corrects the bluest controls, so not used). 20,000 random 12-object subsets of the non-selected blue point sources, matched in VIS, give {nul_m:+.2f} +- {nul_sd:.2f} and none reaches the candidates' value. Euclid alone gives {float(eom.group(1)):+.2f} +- {float(eom.group(2)):.2f} for the candidates and {float(eoc.group(1)):+.2f} +- {float(eoc.group(2)):.2f} for the controls. Per tile: {float(t272.group(2)):+.2f} +- {float(t272.group(3)):.2f} (102158272, n {t272.group(1)}) and {float(t273.group(2)):+.2f} +- {float(t273.group(3)):.2f} (102158273, blind, n {t273.group(1)}). The {conf_plx[0]} candidates whose motion the Legacy Surveys confirm stack to {float(conf_plx[1]):+.2f} +- {float(conf_plx[2]):.2f} mas on their own (plxsub.txt). Injected movers show no parallax gain from being selected ({inj[0][2]} +- {inj[0][3]} selected vs {inj[1][2]} +- {inj[1][3]} not selected). The parallax scale is right where it can be checked: for {ps_n} unsaturated Gaia stars at {ps_rng[0]} mas, ours (colour-corrected) = {ps_s:.2f} +- {ps_se:.2f} x Gaia {ps_c:+.2f} +- {ps_ce:.2f} mas (plxscale.txt); those stars are all red (VIS-J {ps_rng[1]}), so the scale for blue stars is assumed, not tested.
3. Real motion, independently: {n_conf} of the 12 sit in the Legacy Surveys where their measured motion predicts (next paragraph); quasars and galaxies would not move.
4. Not quasars or galaxies: all are point-like in Euclid and compact in Roman; no NED object within 3" (NED lists {ned_n} objects in the field); no Gaia DR3 or DR4 source.

## Measured

The 12 candidates (positions at the Euclid epoch ~2024.6; proper motions are tangent-plane components in mas/yr, close to (pmra*, pmdec) within 0.5 deg of the tile centre; sigma_eff per axis; Euclid-only = |PM| from Euclid epochs alone):

| # | RA | Dec | tile | VIS | J_E | H_E | VIS-J | PM_x | PM_y | sigma_eff | Euclid-only | H_VIS | M_min | tier | Legacy Surveys offset along -PM | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
{cand_rows}

All {n_tot} movers are in catalog.csv. Of the {n_ng} without a Gaia DR3 proper motion (VIS {ng.mvis.min():.1f}-{ng.mvis.max():.1f}, PM {ng.p5.min():.0f}-{ng.p5.max():.0f} mas/yr; {len(d4_new)} of them have one in DR4) {len(ngr)} are redder than VIS-J 0.5 (VIS-J {ngr.vis_j.min():.1f}-{ngr.vis_j.max():.1f}; colours of K and M dwarfs){' and ' + str(len(ngb)) + ' are blue but brighter than VIS 21' if len(ngb) else ''}; the rest are the 12 candidates. The red ones are listed, not classified. {eo5} of the {n_tot} reach 5 sigma on Euclid alone, so this is mainly a Euclid multi-epoch measurement, with Roman supplying the last epoch.

No object moving faster than 0.2"/yr was found in the high-motion search area ({A_hpm:.3f} deg2; velocity-space vote linking each Roman point source to Euclid detections; 0 survivors in the data, {sum(hsel['102158272'][1:]) + sum(hsel['102158273'][1:])} in 8 chance-alignment controls with Roman positions shifted by 30"). In-area recall at >= 0.3"/yr: {rec['102158272']:.2f} (tile 102158272) and {rec['102158273']:.2f} (102158273, fewer Roman detections per object); for VIS-undetected sources, {rec_drop:.2f} (102158272).

## Inferred

At the stacked parallax ({flat_m:.1f} mas, i.e. about {d_pc:.0f} pc, {d_lo:.0f}-{d_hi:.0f} pc at 1 sigma), a candidate at VIS 22.75 has M_VIS ~ {Mvis_mid:.1f} (range {B.mvis.min() + 5 * np.log10(flat_m / 100):.1f}-{B.mvis.max() + 5 * np.log10(flat_m / 100):.1f} over the 12): white-dwarf luminosities, far below main-sequence stars or subdwarfs of this colour. At that distance their tangential speeds would be {vt.min():.0f}-{vt.max():.0f} km/s, typical of the disk to thick disk. Assumption: one common distance; individual distances are not measured. There is no white dwarf of known distance in our own photometry to compare with: the one Gaia white dwarf in the area is saturated in VIS.

## Confidence

Computed: the selection, the controls, recall, the Gaia comparison, the Legacy Surveys check and the parallax stack with its matched-subset null. Judgment: that the 12 are white dwarfs (the alternatives considered - quasars, compact galaxies, halo main-sequence stars - fail the motion, parallax or boundedness tests, but no spectrum exists). Weakest single candidate: #{i6 + 1} ({B.wd_tier[i6]} tier, M_min {B.M_min[i6]:.1f}): the Legacy Surveys see an extended source {B.mvis[i6] - float(u6[2]):.1f} mag brighter (r vs VIS) {u6[3]}\" away, so it may be a blend; it stays in the list because the rule is frozen. Weakest points overall: the parallax zero-point at the blue end rests on {zpb[0][2]} Gaia stars bluer than VIS-J 0.5, only {b33} of them bluer than 0, where half the candidates sit; no faint white dwarf with known motion was available as a positive control (the Legacy Surveys confirm the motions of {n_conf} candidates, but not the two strict-tier ones, which are too faint for the Legacy Surveys); the strict tier ({tiers.get('strict', 0)} objects) comes from the post-inspection tile and the faintest magnitudes, where controls are thinnest; the blind tile alone gives the parallax at {float(t273.group(2)) / float(t273.group(3)):.1f} sigma; candidate {int(np.where(B.nb_sep.values < 1.5)[0][0]) + 1} ({B[B.nb_sep < 1.5].wd_tier.iloc[0]} tier) has a brighter Roman neighbour at {B.nb_sep.min():.2f}\".

**A published SED classification disagrees (added after publication).** 8 of the 12 (#1, #3, #4, #5, #6, #7, #8, #10) are in the galaxy sample of the Cosmic DAWN stellar-mass-function paper (Euclid Collaboration 2026, A&A 708, A104), which keeps a source only if its best galaxy template fits HSC + IRAC photometry better than its best stellar template. Five of those eight (#1, #3, #4, #5, #7) are displaced in the Legacy Surveys along their measured motion at 5.5-9.1 sigma, which no galaxy can be. A likely reason, not tested: that stellar set (COSMOS2020's: Pickles 1998, brown-dwarf models, and the four hot DA standards of Bohlin et al. 1995) has no cool white dwarf, and these candidates are much redder than hot DA stars (VIS-J -0.60 to +0.32); 2\" IRAC photometry may also take in neighbours. For #6, #8 and #10 the motion check is blended or below 3.3 sigma, so for them the DAWN classification stands as an unresolved alternative. Fitting the DAWN photometry with cool white-dwarf models would settle it.

## Left out

- **VIS-undetected sources** (candidate cold brown dwarfs): their NIR-only positions scatter by 14-19 mas/yr per axis (PLAN.md, amendment 3), and Roman-extended sources (galaxies) "move" as often as compact ones, so no VIS dropout is listed from the standard branch. They are covered only by the high-motion search.
- **Individual parallaxes**: not published; the colour term ({max(float(x[3]) for x in zpb) - min(float(x[3]) for x in zpb):.1f} mas from blue to red) is larger than the errors.
- **Bright stars** (VIS < 18-19): saturated in Euclid VIS or flagged; Gaia covers them.
- **Tile 102158584 and Roman program 1096** (one more night, 2026-11-28/29) also cover this field and were not used; EDF-S tiles span only 0.5 yr in DR1 and would need a different rule.
- **Earlier versions**: the first pass kept only Roman detections with image_flags == 0, which discarded 30-60% of them for benign pixel flags; all numbers here use the corrected filter (DO_NOT_USE only).

## Open questions

- Spectra (Balmer lines or a featureless DC continuum) would confirm or refute each candidate; none exists in DESI DR1 or SDSS.
- Euclid Q1/DR1 white-dwarf and ultracool-dwarf lists not yet in VizieR (the VizieR and SIMBAD checks are in Known check).
- A faint white dwarf of known motion in a Euclid deep field would give the positive control this search lacks.
- Deeper earlier imaging (e.g. HSC or the Legacy Surveys' successors) could test the motions of the faintest candidates, including both strict-tier ones.
- Euclid DR2 epochs and later Roman visits would give individual parallaxes at the 1-mas level.
- The same method on the remaining Euclid deep-field tiles with Roman coverage.

## Reproduce

Scripts are under `findings/code/{ID}/`. From a working folder with `tools/` (these scripts) and `eu/` (inputs): `eu_tiles.py` and `eu_ecat.py` (Euclid stacks and epochs), `eu_rcat.py` (Roman columns), then `run_pilot.sh <ecat_dir> <caldir> <ra0> <dec0>` per tile (calibration, fits, Gaia test, high-motion search and controls, AGN control, area, injections), `eu_std2.py` (selection), `eu_char.py`, `eu_wd.py`, `eu_checks.py`, `eu_plxtests.py`, `eu_plxscale.py`, `eu_gaianull.py`, `eu_nbr.py`, `eu_split.py`, `eu_gaia4.py`, `eu_ls.py`, `eu_envelope.py`, `eu_plxsub.py`, `eu_spec.py`, and finally `eu_entry_outputs.sh` and `eu_entry.py` (this page). Printed outputs of every check are attached as .txt files. Known-object checks added after publication: `eu_cds.py`, `eu_cds2.py` and `eu_cds_tables.py` (usage in each), then `pf_ucd.py` and `eu_kepler21_full.py` (commands at the end of `eu_entry_outputs.sh`).

## Corrections

- 2026-12-10, after publication: SIMBAD and VizieR, which were unreachable when the entry was first published, were checked through the CfA mirrors (eu_cds.py, eu_cds2.py, eu_cds_tables.py; cds_check.txt, cds_targeted.txt, cds_tables.txt). No known-object identification. New: 8 of the 12 are in the Cosmic DAWN galaxy sample, an SED-based classification that pulls against the white-dwarf reading; added to Known check and Confidence. Candidate 1 is listed as a Legacy Surveys BHB candidate (P 0.23), which its proper motion rules out; the galaxy next to candidate 6 (already noted) is DESI J175012.18+644318.3 at z 0.26 in REGALADE (J/A+A/706/A284).
- 2026-12-11: The targeted VizieR cones (eu_cds2.py, cds_targeted.txt, run at 00:37 UTC) had no positive controls and kept no raw replies, so that run cannot show that each empty reply came from a query the mirror actually ran; during a VizieR outage later that night, the CfA mirror sent empty replies to queries it never ran. Rerun with a positive control for each object table and every reply required to echo its query position (pf_ucd.py; cds_targeted_v2.txt): same result; its 134 raw replies and downloads are kept locally, not attached. Kepler et al. 2021 had been listed as checked by a 5" cone, but VizieR derives that table's positions from Galactic l, b rounded to 0.1 deg, so the cone could not test it; it is now matched whole (eu_kepler21_full.py; kepler21_full.txt): no row within 24.6 deg of any candidate. Known check updated; conclusions unchanged.
"""
# ---------- attachments ----------
scripts = ["eu_tiles.py", "eu_ecat.py", "eu_rcat.py", "eu_cal.py", "eu_pm.py", "eu_plx.py", "eu_gaia.py", "eu_hpm.py", "eu_select.py",
           "eu_inject.py", "eu_recall.py", "eu_recall_std.py", "eu_std2.py", "eu_char.py", "eu_wd.py", "eu_agn.py", "eu_area.py",
           "eu_flagtest.py", "eu_checks.py", "eu_plxtests.py", "eu_plxscale.py", "eu_gaianull.py", "eu_wdctl.py", "eu_brightout.py", "eu_gaia4.py", "eu_nbr.py", "eu_split.py", "eu_ls.py", "eu_envelope.py", "eu_plxsub.py", "eu_spec.py", "eu_hdr.py", "eu_overlap.py", "eu_floordiag.py", "eu_ned.py", "eu_dedupe.py", "eu_blue.py", "eu_cds.py", "eu_cds2.py", "eu_cds_tables.py", "pf_ucd.py", "eu_kepler21_full.py",
           "run_pilot.sh", "eu_entry_outputs.sh", "eu_entry.py"]
labels = {"eu_tiles.py": "Euclid tiles near a position and their per-stack catalogues with epochs", "eu_ecat.py": "Download Euclid per-stack catalogues, keep 38 columns",
          "eu_rcat.py": "Roman L4 catalogue columns by HTTP range", "eu_cal.py": "Galaxy-defined frame: Euclid stack and Roman frame registration",
          "eu_pm.py": "Clustering, error model, pairing, linear fits", "eu_plx.py": "Five-parameter fits (position, PM, parallax), full and Euclid-only",
          "eu_gaia.py": "Gaia DR3 comparison", "eu_hpm.py": "High-motion branch: velocity-space vote", "eu_select.py": "High-motion selection rule",
          "eu_inject.py": "Synthetic movers from real point sources", "eu_recall.py": "High-motion recall (overall and in-area)", "eu_recall_std.py": "Standard-branch recall",
          "eu_std2.py": "Standard-branch rule, controls", "eu_char.py": "Gaia/CatWISE matches, colours, RPM", "eu_wd.py": "White-dwarf tests: blue control, bound test",
          "eu_agn.py": "WISE-AGN zero-motion control", "eu_area.py": "Effective areas", "eu_flagtest.py": "Roman pixel-flag astrometry test",
          "eu_checks.py": "Parallax zero-point vs colour, RPM envelope, Euclid-only counts", "eu_plxtests.py": "Parallax stack robustness and matched null",
          "eu_floordiag.py": "Blind-test miss diagnostic", "eu_plxscale.py": "Parallax scale against nearby Gaia stars", "eu_gaianull.py": "Stellar false-positive test (Gaia PM subtracted)", "eu_wdctl.py": "Gaia white dwarfs in the area (positive-control attempt)", "eu_brightout.py": "PM outlier rate vs Gaia by magnitude", "eu_gaia4.py": "Gaia DR4 check of all movers", "eu_nbr.py": "Close-neighbour check", "eu_split.py": "Split-cluster test for a Roman neighbour", "eu_ls.py": "Independent earlier epoch: Legacy Surveys DR9 positions", "eu_envelope.py": "Normal-star RPM envelope with colour-consistency cut", "eu_plxsub.py": "Parallax stack of LS-confirmed candidates", "eu_spec.py": "DESI DR1 and SDSS spectra at the 12 candidates", "eu_hdr.py": "Euclid stack headers (dates, inputs)", "eu_overlap.py": "Roman fields inside Euclid tiles", "eu_ned.py": "NED cone searches (coordinates only)", "eu_dedupe.py": "Tile overlap check",
          "eu_blue.py": "The 12 candidates' list", "eu_cds.py": "SIMBAD and VizieR all-catalogue cones (CfA mirrors, coordinates only)",
          "eu_cds2.py": "Targeted VizieR cones: white-dwarf and ultracool-dwarf catalogues",
          "eu_cds_tables.py": "Per-candidate rows of the catalogues that bear on the claim (Cosmic DAWN, Euclid SED fits, PS1, LS DR8)", "pf_ucd.py": "Targeted VizieR cones with a positive control per object table (the 2026-12-11 rerun; same script as in the PFAC T-dwarf entry)", "eu_kepler21_full.py": "Kepler et al. 2021 matched whole (its VizieR positions come from rounded l, b)", "run_pilot.sh": "Per-tile driver", "eu_entry_outputs.sh": "Re-runs every quoted check", "eu_entry.py": "Builds this page"}
files = ""
for s in scripts:
    shutil.copy(os.path.join("tools", s), os.path.join(codedir, s))
    files += f"    - path: findings/code/{ID}/{s}\n      label: \"{labels[s]}\"\n"
shutil.copy("eu/PLAN.md", os.path.join(codedir, "PLAN.md"))
for old in glob.glob(os.path.join(codedir, "*.txt")): os.remove(old)
NOTE = "# NOTE: plx_c / splx_e / plx_sig columns below use one global parallax zero-point; superseded by eu_plxtests.py (colour-dependent zero-point). Not used on the page.\n"
for f in sorted(glob.glob(os.path.join(O, "*.txt"))) + sorted(glob.glob(os.path.join(O, "*.log"))):
    b = os.path.basename(f); dst = b if b.endswith(".txt") else b.replace(".log", "_log.txt")
    if b.startswith("char_"): continue
    L, keep, skip = open(f, encoding="utf-8", errors="replace").read().splitlines(), [], False
    for l in L:
        if skip and l.startswith("  "): skip = False; continue
        skip = False
        if re.search(r"[A-Za-z]:\\|/Users/|/home/|Warning:", l): skip = True; continue
        keep.append(l)
    open(os.path.join(codedir, dst), "w", encoding="utf-8").write((NOTE if b.startswith("wd_") else "") + "\n".join(keep) + "\n")
    files += f"    - path: findings/code/{ID}/{dst}\n      label: \"Output: {b}\"\n"
md = md.replace("__FILES__\n", files)
open(os.path.join(repo, "findings", f"{ID}.md"), "w", encoding="utf-8").write(md)
print(f"wrote findings/{ID}.md; movers {n_tot} (Gaia {n_g}); candidates 12; tiers {tiers}; stack {flat_m:+.2f} +- {flat_e:.2f}")
