"""Build the Skydex entry for the PFAC T-dwarf candidates (Roman program 1084). Every number on the page is computed here
from the pipeline tables in pf/ (and the exposure list inv/exposures.tsv from tools/exposures.py) or parsed from the saved
outputs of the check scripts; a missing pattern stops the build.
Writes <repo>/findings/<ID>.md, <repo>/findings/code/<ID>/ (catalogue, scripts, outputs, plan, steelman) and
<repo>/findings/assets/<ID>/ (cutout frames from tools/pf_cutout.py).
Usage (from the roman-survey working folder): python -I tools/pf_entry.py <repo_root>"""
import glob, json, math, os, re, shutil, sys
import numpy as np, pandas as pd
andjoin = lambda xs: (", ".join(xs[:-1]) + " and " + xs[-1]) if len(xs) > 1 else "".join(xs)

ID = "roman-pfac-t-dwarf-candidates"
repo = sys.argv[1]
P = "pf"
txt = lambda f: open(os.path.join(P, f), encoding="utf-8").read()
src = lambda f: open(os.path.join("tools", f), encoding="utf-8").read()


def grab(pat, s, cast=float, n=1):
    m = re.search(pat, s, re.S | re.M)
    if not m:
        raise SystemExit(f"pattern not found: {pat}")
    return cast(m.group(n)) if n else m


fl = lambda x, nd=0: math.floor(x * 10 ** nd) / 10 ** nd  # for ">=" statements: never round up past the data

BANDS = ["f087", "f106", "f129", "f158", "f184"]
R = json.load(open("pf/rule.json")); OFF = R["a4_offsets"]
CAL, CAL10 = json.load(open("pf/calib.json")), json.load(open("pf/calib10.json"))
C = pd.read_csv("pf/candidates_final.csv")
B = pd.read_csv("pf/forced4_bands.csv")
LO = pd.read_csv("pf/candidates_final_leftout.csv")
S2 = pd.read_csv("pf/stage2.csv")
FIT = pd.read_csv("pf/contam_sed_fit.csv").set_index("name")
PRI = pd.read_csv("pf/contam_sed_prior.csv").set_index("name")
FOOT = pd.read_csv("pf/footers.csv"); FOOT = FOOT[FOOT.romancal.astype(str).str.startswith("1.2")].copy(); FOOT["date"] = FOOT.time_mean.str[:10]
assert len(C) == 26 and (C.tier == "A").sum() == 9 and (C.tier == "B").sum() == 15 and (C.tier == "C").sum() == 2, "candidate list changed"
nA, nB, nCt = (int((C.tier == t).sum()) for t in "ABC")

# ---------- per-candidate errors and derived columns ----------
E = (B.set_index(["name", "filter"]).err / B.set_index(["name", "filter"]).flux * 1.0857)
M = B.set_index(["name", "filter"]).mag
se = lambda n, a, b: float(np.hypot(E.get((n, a), np.nan), E.get((n, b), np.nan)))
C["e129_158"] = [se(n, "f129", "f158") for n in C.name]
C["e158_184"] = [se(n, "f158", "f184") for n in C.name]
C["e106_129"] = [se(n, "f106", "f129") for n in C.name]
C["e087_129"] = [se(n, "f087", "f129") if k == "measured" else np.nan for n, k in zip(C.name, C.c087_129_kind)]
C["m_f158_forced"] = [float(M.get((n, "f158"), np.nan)) for n in C.name]
C["chi2_galaxy_any"] = [FIT.loc[n, "chi2_gal"] for n in C.name]
C["chi2_galaxy_plausible"] = [PRI.loc[n, "chi2_gal_phys"] for n in C.name]
C["chi2_quasar"] = [FIT.loc[n, "chi2_qso"] for n in C.name]
C["dchi2_gal_any"] = C.chi2_galaxy_any - C.chi2
C["dchi2_gal_plaus"] = C.chi2_galaxy_plausible - C.chi2
C["dchi2_qso"] = C.chi2_quasar - C.chi2
g88 = {m.group(2): (int(m.group(3)), int(m.group(4)), int(m.group(5)), int(m.group(6)))
       for m in re.finditer(r"^\s+([ABC])\s+(261p72x\S+)\s+[0-9.]+\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", txt("g1088_coverage.txt"), re.M)}
assert set(g88) == set(C.name), "g1088 table does not cover the 26"
C["grism_exposures"] = [g88[n][0] for n in C.name]; C["grism_s"] = [g88[n][2] for n in C.name]; C["prism_exposures"] = [g88[n][3] for n in C.name]
sptn = lambda s: float(re.match(r"T(\d+(?:\.\d+)?)", s).group(1))
C["widened"] = C.n_ok <= 3
# audit 2026-12-14: absolute magnitudes moved to the AB system (ab_fix.py). d = 10**((m - M)/5 + 1), so every distance scales by one factor
AB_VEGA_J = 0.938
_ta = pd.read_csv("pf/audit12/templates_ab.csv"); _dm = (_ta.M_F129 - _ta.M_F129_vega_zero_point).dropna()
assert len(_dm) == 24 and (abs(_dm - AB_VEGA_J) < 1e-9).all(), _dm
KD = 10 ** (-AB_VEGA_J / 5)
C_OLD = C[["name", "d_pc", "d_lo_wide", "d_hi_wide", "Z_pc"]].copy()
C["Z_pc"] = (C.Z_pc - 27) * KD + 27  # Z = d sin b + 27
for c_ in ("d_pc", "d_lo", "d_hi", "d_lo_wide", "d_hi_wide"):
    C[c_] = C[c_] * KD

# ---------- parsed check outputs ----------
sel = txt("select.txt")
n_src = grab(r"five-band area, deduplicated\s+(\d+)", sel, int); n_s1 = grab(r"C4 F087-F129\s+(\d+)", sel, int)
assert n_s1 == len(S2) == 43
n_auto = int(S2.pass_auto.sum())
rf_old = txt("recall_folded.txt"); rf = open("pf/audit12/recall_folded_ab.txt", encoding="utf-8").read()  # pf_recall.py rerun with templates_ab.csv
ex = [float(x) for x in grab(r"T4-T9: expected passing stage 1 = ([0-9.]+) \(H 119-324 pc, thick 0-12%: ([0-9.]+) - ([0-9.]+); with the flux scale \+-0.25 mag \(A9\): ([0-9.]+) - ([0-9.]+)\)", rf, n=0).groups()]
ct = txt("contam.txt"); leak_c = grab(r"compact:.*?expected false entries ~ ([0-9.]+)", ct); leak_e = grab(r"extended:.*?expected false entries ~ ([0-9.]+)", ct)
sz = txt("size_null.txt")
sz_all = grab(r"^candidates in the window: (\d+) of (\d+); expected if drawn like Q2-Q5 sources of the same F158: ([0-9.]+) \(Poisson P\(>= \d+\) = ([0-9.e+-]+)\)", sz, n=0).groups()
sz_b = grab(r"^\s+F158 25-30: (\d+) of (\d+) in the window, ([0-9.]+) expected", sz, n=0).groups()
szc_all = grab(r"^conditioned: candidates in the window: (\d+) of (\d+); expected ([0-9.]+) \(Poisson P\(>= \d+\) = ([0-9.e+-]+)\)", sz, n=0).groups()
szc_a = grab(r"^\s+conditioned F158 0-25: (\d+) of (\d+) in the window, ([0-9.]+) expected \(Poisson P\(>= \d+\) = ([0-9.e+-]+)\)", sz, n=0).groups()
szc_b = grab(r"^\s+conditioned F158 25-30: (\d+) of (\d+) in the window, ([0-9.]+) expected \(Poisson P\(>= \d+\) = ([0-9.e+-]+)\)", sz, n=0).groups()
ex_u = grab(r"^exact \(Poisson-binomial\) tails, all Q2-Q5 sources: all 26 P\(>= \d+ of \d+\) = ([0-9.e+-]+); F158 0-25 P\(>= \d+ of \d+\) = ([0-9.e+-]+); F158 25-30 P\(>= \d+ of \d+\) = ([0-9.e+-]+)", sz, n=0).groups()
ex_c = grab(r"^exact \(Poisson-binomial\) tails, Q2-Q5 sources with r50 <= 0.17\": all 26 P\(>= \d+ of \d+\) = ([0-9.e+-]+); F158 0-25 P\(>= \d+ of \d+\) = ([0-9.e+-]+); F158 25-30 P\(>= \d+ of \d+\) = ([0-9.e+-]+)", sz, n=0).groups()
cbins = {float(m.group(1)): (float(m.group(2)), int(m.group(3))) for m in re.finditer(r"^\s+F158 ([0-9.]+)-[0-9.]+:\s+\d+ Q2-Q5 sources with r50 <= 0.17\", ([0-9.]+) in window; candidates (\d+)", sz, re.M)}
bright = [v[0] for b, v in cbins.items() if b < 24.5 and v[1] > 0]; f2425, n2425 = cbins[24.5]
cl_groups = re.findall(r"^\s+z ([0-9.]+)-([0-9.]+): (\d+) models; \[OIII\] in (\S+), Halpha in (\S+)$", txt("contam_lines.txt"), re.M)
zr = lambda a, b: f"z {a}" if a == b else f"z {a}-{b}"
mech_txt = ("Strong nebular lines do it, in filters that depend on redshift: " + "; ".join(f"at {zr(a, b)} ({int(n):,} models) [OIII] falls in {o} and Halpha in {h}" for a, b, n, o, h in cl_groups) + ".")
nn = {b: float(grab(rf"{b} \| new-new: med [+-][0-9.]+ MAD-over-pairs ([0-9.]+)", txt("vercross2.txt"))) for b in BANDS}
sh = grab(r"both halves inside C1 and C2: (\d+) of (\d+) \(tier A (\d+) of (\d+)\); \|early-late\| > 3 sigma in C1: (\d+), in C2: (\d+); chi2 of the differences: C1 ([0-9.]+), C2 ([0-9.]+) for (\d+) dof", txt("splithalf.txt"), n=0).groups()
mg = txt("margins.txt")
mA = [float(x) for x in grab(r"tier A \(\d+\): smallest margin inside each cut, mag \(sigma\): C1 ([0-9.]+) \(([0-9.]+)\), C2 ([0-9.]+) \(([0-9.]+)\), C3 ([0-9.]+) \(([0-9.]+)\), C4 measured ([0-9.]+) \(([0-9.]+)\)", mg, n=0).groups()]
c4low = re.findall(r"tier B (261p72x\S+): C4 margin ([0-9.]+) mag = ([0-9.]+) sigma", mg)
cs = txt("contam_sed.txt")
n_gal = grab(r"^galaxies: (\d+) models", cs, int); n_qso = grab(r"^quasars: (\d+) models", cs, int)
g4 = grab(r"^galaxies: .*?pass C1-C4: (\d+); z ([0-9.]+)-([0-9.]+)", cs, n=0).groups()
g3 = grab(r"^galaxies: .*?pass C1-C3 but not C4: (\d+); z ([0-9.]+)-([0-9.]+)", cs, n=0).groups()
gE1 = grab(r"E\[OIII\]\s+1000 A: (\d+) models; min D4000 ([0-9.]+)", cs, n=0).groups()
minE = min(int(x) for x in re.findall(r"E\[OIII\]\s+(\d+) A: \d+ models", cs))
q4 = grab(r"^quasars: .*?pass C1-C4: (\d+)", cs, int)
tA_gal = grab(r"tier A best galaxies: z ([0-9.]+)-([0-9.]+); EW\(\[OIII\]\) (\d+)-(\d+) A; D4000 ([0-9.]+)-([0-9.]+) \(= 3.0, the grid maximum, for (\d+) of (\d+)\)", cs, n=0).groups()
n_phys = grab(r"physical subset: (\d+) of (\d+) galaxy models", txt("contam_sed_prior.txt"), int)
fr = txt("f087rate.txt")
fr_base = grab(r"and have F087 pixels: (\d+)", fr, int); fr_rm = grab(r"removed by the F087 rule alone: (\d+) \((\d+)%\)", fr, int)
fr_ci = [float(x) for x in grab(r"binomial 95% interval \[([0-9.]+), ([0-9.]+)\]", fr, n=0).groups()]
fr_tc = grab(r"expected number that the F087 rule would have removed, at this rate: ([0-9.]+)", fr)
nm = {m.group(1): m.groups() for m in re.finditer(r"^\s+(261p72x\S+): F087-F129 ([0-9.]+) \((measured|lower limit), F087 S/N ([0-9.]+)\); F129 ([0-9.]+), F158 ([0-9.]+); C1 ([+-][0-9.]+), C2 ([+-][0-9.]+), F106-F129 ([0-9.]+); catalogue r50 ([0-9.]+)\"", fr, re.M)}
resolved_nm = [v for v in nm.values() if float(v[9]) > 0.17]
kf = txt("known_fast.txt")
blocks = {m.group(1): m.group(0) for m in re.finditer(r"^(261p72x\S+)  RA .*?(?=^\S|\Z)", kf, re.S | re.M)}
assert set(C.name) <= set(blocks), "known_fast does not cover the 26"
kn = {s: sum(bool(re.search(rf"{s} <= \d\": none", blocks[n])) for n in C.name) for s in ("SIMBAD", "Gaia DR3", "CatWISE2020")}
rad = {s: grab(rf"{s} <= (\d)\"", kf, int) for s in ("SIMBAD", "Gaia DR3", "CatWISE2020")}
kc = txt("known_ctl.txt")
ctl_hits = {s: len(re.findall(rf"{s} <= \d\": 1 ", kc)) for s in ("SIMBAD", "Gaia DR3", "CatWISE2020")}
ctl_names = re.findall(r"SIMBAD <= \d\": 1 \"([^\"]+)\"", kc); ctl_g = grab(r"Gaia DR3 <= \d\": 1 1652370022960486016,([0-9.]+)", kc)
assert len(ctl_names) == 2, ctl_names
viz_r = grab(r'"-c\.rs": "(\d+)", "-out\.max": "50"', src("pf_known.py"), int)
kh = txt("known_hits.txt")
viz = grab(r"over the (\d+) final candidates: answered (\d+), failed (\d+)(?: \(([^)]*)\))?, not run (\d+)", kh, n=0).groups()
viz_fail = [x.strip() for x in (viz[3] or "").split(",") if x.strip()]
RAWS = [os.path.basename(d.rstrip("/\\")) for d in grab(r"^# raw replies from: (.+)$", kh, str).split()]  # exactly the runs behind known_hits.txt
assert RAWS[:3] == ["known_raw", "known_raw2", "known_raw3"], RAWS
RUNS = ["known" + d[9:] + ".txt" for d in RAWS]
k_t = [grab(r"^# known-object check, \d+ candidates, (\d{4}-\d\d-\d\d \d\d:\d\d) UTC", txt(f), str) for f in RUNS]
assert len({t[:10] for t in k_t}) == 1, k_t  # the page gives one UTC date for all runs
assert all(os.path.exists(f"pf/{d_}/vizier_{n_}.tsv") for d_ in RAWS for n_ in viz_fail)  # still failing: queried in every run
hit_tabs = dict(re.findall(r"^  (\S+): (\d+) of \d+ answered positions$", kh, re.M))
assert set(hit_tabs) == {"VI/42/out", "I/267/out", "I/350/comscanl"} and int(hit_tabs["VI/42/out"]) == int(viz[1]) \
    and hit_tabs["I/267/out"] == hit_tabs["I/350/comscanl"] == "1", f"VizieR hits changed: review before building ({hit_tabs})"
kcomp = grab(r"^SUMMARY: replies that look cut off: (\d+) of (\d+)$", txt("known_complete.txt"), n=0).groups()
assert kcomp == ("0", viz[1]), f"known_complete.txt is stale or found a cut-off reply: {kcomp}"
apm = grab(r"I/267/out \[Output\] at (261p72x\S+) \(tier (\w), F129 ([0-9.]+)\):\s+_r=([0-9.]+); APM-ID=(\S+);.*?rmag=([0-9.]+); l_rmag=L;.*?bmag=([0-9.]+);.*?brightest F087 ([0-9.]+)", kh, n=0).groups()
csl = grab(r"I/350/comscanl \[[^\]]*\] at (261p72x\S+) \(tier (\w), F129 [0-9.]+\):\s+_r=([0-9.]+)", kh, n=0).groups()
ucd_cats = re.findall(r'"(J/[^"]+)": "([^"]+)"', src("pf_ucd.py")); ucd_r = grab(r"^R = ([0-9.]+)", src("pf_ucd.py"))
assert len(ucd_cats) == 5, ucd_cats
ucd = txt("ucd.txt") if os.path.exists("pf/ucd.txt") else ""
ucd_rows = re.findall(r"^(J/\S+)\s+(.+?) \[.*?\| (.*?) \| (\d+) of (\d+) queries answered \| (CHECKED|NOT CHECKED[^|]*) \| (.*)$", ucd, re.M)
ucd_done = len(ucd_rows) == len(ucd_cats)  # a run still in progress (or cut short) is neither quoted nor attached
pm = txt("pm.txt"); pm_gal = grab(r"galaxy\s+n=\s+(\d+)\s+mux\s+([+-][0-9.]+) \+-\s+([0-9.]+)\s+muy\s+([+-][0-9.]+) \+-\s+([0-9.]+)", pm, n=0).groups()
pm_cand = grab(r"candidate\s+n=\s+(\d+)\s+mux\s+([+-][0-9.]+) \+-\s+([0-9.]+)\s+muy\s+([+-][0-9.]+) \+-\s+([0-9.]+)", pm, n=0).groups()
pmp = grab(r"galaxy\s+n=\s+(\d+)\s+mux\s+([+-][0-9.]+)\s+muy\s+([+-][0-9.]+)", txt("pm_parallax.txt"), n=0).groups()
g88s = grab(r"covered by >= 1 grism exposure: (\d+) of (\d+) \| tier A: (\d+) of (\d+)", txt("g1088_coverage.txt"), n=0).groups()
assert int(g88s[2]) == nA
cut = {m.group(1): m.groups() for m in re.finditer(r"^(f\d+): visit (\d+) (\S+) exptime (\d+) s; forced flux (\d+) \+- (\d+) nJy \(S/N (\d+)\)", txt("cutout_311.txt"), re.M)}
assert set(cut) == set(BANDS)
vc = txt("vercross2.txt")
voff = {b: float(grab(rf"{b} \|.*?old-new: med ([+-][0-9.]+)", vc)) for b in BANDS}
vcol = {"F087-F129": voff["f087"] - voff["f129"], "F106-F129": voff["f106"] - voff["f129"],
        "F129-F158": voff["f129"] - voff["f158"], "F158-F184": voff["f158"] - voff["f184"]}
vmax = max(vcol, key=lambda k: abs(vcol[k]))
n_locus = grab(r"with F087-F106 in M1-M8 range: (\d+)", txt("locus_primary.txt"), int)
LIB = pd.read_csv("pf/library_colours.csv")
LIBt = LIB[LIB.cls.isin(["field", "subdwarf"])].dropna(subset=["F087-F106", "F106-F129", "F129-F158", "F158-F184"])  # as pf_type.py
n_lib, n_lib_sd = len(LIBt), int((LIBt.cls == "subdwarf").sum())
R50 = pd.read_csv("pf/r50_cand.csv"); r50_nv = (int(R50.n_f158.min()), int(R50.n_f158.max()))
w88 = [os.path.basename(f) for f in glob.glob("pf/g1088/w_*_wfi*.asdf")]
n88 = {k: len({m.group(2) for m in (re.match(r"w_(grism|prism)(\d+)_wfi", f) for f in w88) if m and m.group(1) == k}) for k in ("grism", "prism")}
d88 = sorted({d.decode() for f in sorted(glob.glob("pf/g1088/w_*_wfi01.asdf")) for d in re.findall(rb"start_time: !time/time-[0-9.]+ (\d{4}-\d\d-\d\d)T", open(f, "rb").read())})
assert len(d88) == 1, d88
d_f087 = FOOT[FOOT["filter"] == "f087"].date.min()
fb = FOOT.groupby("filter").agg(visits=("visit", "nunique"), dates=("date", "nunique"))
d0, d1 = FOOT.date.min(), FOOT.date.max()
# exposure list (tools/exposures.py): program-1084 exposures after the last catalogue, and program-1088 spectral exposures
EX = pd.read_csv("inv/exposures.tsv", sep="\t", dtype=str)
EX["date"] = EX.start.str[:10]; EX["t"] = EX.exptime.astype(float)
late = EX[EX.visit.str.startswith("r01084") & (EX.date > d1)].copy()
e88 = EX[EX.visit.str.startswith("r01088") & (EX.exptype == "WFI_SPECTRAL")].copy()
lt = {f: (len(g), sorted(g.date.unique()), sorted(g.t.round(0).astype(int).unique())) for f, g in late.groupby("filt")}
assert set(lt) == {"f087", "f158", "prism"}, lt
n_pp = (late[late.filt == "prism"].target_ra.astype(float).round(2).astype(str) + late[late.filt == "prism"].target_dec.astype(float).round(2).astype(str)).nunique()
t88 = {f: (len(g), sorted(g.date.unique()), sorted(g.t.round(0).astype(int).unique())) for f, g in e88.groupby("filt")}
assert t88["grism"][0] == n88["grism"] and t88["prism"][0] == n88["prism"] and t88["grism"][1] == d88 == t88["prism"][1], (t88, n88, d88)
assert len(t88["grism"][2]) == 1 and t88["grism"][2] == t88["prism"][2], t88
KEYS = {L: pd.read_csv(f"inv/keys_1084_{L}.tsv.gz", sep="\t", header=None, usecols=[0], names=["key"]).key for L in ("L2", "L3", "L4")}
n_l4x = int(KEYS["L4"].str.contains(r"/r01084140\d+_\d{4}_wfi\d\d_(?:f087|f158)_cat\.parquet$").sum())
n_l2p = int(KEYS["L2"].str.contains(r"/r01084140\d+_\d{4}_wfi\d\d_prism_cal\.asdf$").sum())
assert n_l4x > 0 and n_l2p > 0 and not any(KEYS[L].str.contains("r01084_p_v140").any() for L in ("L3", "L4")) and not KEYS["L3"].str.contains("r01084140").any()
c5 = set(open("pf/cells5.txt").read().split()); f087t = FOOT[(FOOT["filter"] == "f087") & FOOT.skycell.isin(c5)].exposure_time
cosmos = grab(r"^short_description: ([^\n]*)$", open(os.path.join(repo, "findings", "cosmos2025-665004.md"), encoding="utf-8").read(), str)

lead = C.iloc[0]; assert lead["name"] == "261p72x41y66_311"
A = C[C.tier == "A"]; Bt = C[C.tier == "B"]
area = CAL["area_deg2_5band"]; area10 = CAL10["area_deg2_5band"]
lo_q5 = LO[LO.reason.str.startswith("fails only Q5")]
lo_s2 = LO[LO.stage == "stage 2"]
q5_compact = lo_q5[lo_q5.reason.str.extract(r"r50 ([0-9.]+)")[0].astype(float) <= 0.17]
s2_087only = lo_s2[lo_s2.reason.str.startswith("F087 rule only")]
s2_failed = lo_s2[lo_s2.reason.str.startswith("failed:")]
n_s2_blend = int(s2_failed.reason.str.contains("veto b").sum())
assert len(s2_failed) + len(s2_087only) + 2 == len(lo_s2) == n_s1 - len(C), (len(s2_failed), len(s2_087only), len(lo_s2))
short = lambda n: n.replace("261p72x", "")

# ---------- catalogue ----------
cat = pd.DataFrame({
    "tier": C.tier, "name": C.name, "ra_deg": C.ra.round(6), "dec_deg": C.dec.round(6),
    "F129_AB": C.m_f129.round(3), "F158_AB_forced": C.m_f158_forced.round(3), "F158_AB_catalogue": C.m_f158_cat.round(3),
    "F129_F158": C.c129_158.round(3), "F129_F158_err": C.e129_158.round(3), "F158_F184": C.c158_184.round(3), "F158_F184_err": C.e158_184.round(3),
    "F106_F129": C.c106_129.round(3), "F106_F129_err": C.e106_129.round(3), "F087_F129": C.c087_129.round(3), "F087_F129_err": C.e087_129.round(3),
    "F087_F129_kind": C.c087_129_kind.fillna("no F087 pixels"), "r50_F158_arcsec": C.r50_med.round(4), "r50_se": C.r50_se.round(4),
    "P_point_tierA_only": C.P_point, "phot_type_best": C.best, "phot_type_range": C.type_range, "n_library_spectra_in_range": C.n_ok,
    "chi2_T_templates": C.chi2.round(2), "chi2_galaxy_any": C.chi2_galaxy_any.round(1), "chi2_galaxy_plausible": C.chi2_galaxy_plausible.round(1),
    "chi2_quasar": C.chi2_quasar.round(1), "d_pc_best": C.d_pc.round(0), "d_pc_lo": C.d_lo_wide.round(0), "d_pc_hi": C.d_hi_wide.round(0),
    "d_range_widened_pm1_subtype": C.widened, "Z_pc": C.Z_pc.round(0), "grism_exposures_1088": C.grism_exposures,
    "prism_exposures_1088": C.prism_exposures, "note": C.note.fillna("")})
codedir = os.path.join(repo, "findings", "code", ID); assetdir = os.path.join(repo, "findings", "assets", ID)
os.makedirs(codedir, exist_ok=True); os.makedirs(assetdir, exist_ok=True)
cat.to_csv(os.path.join(codedir, "catalog.csv"), index=False, lineterminator="\n")
LO.to_csv(os.path.join(codedir, "left_out.csv"), index=False)
pd.concat([late, e88])[["visit", "exp", "filt", "start", "exptime", "exptype", "target_ra", "target_dec"]].to_csv(
    os.path.join(codedir, "exposures_extract.csv"), index=False)
for b in BANDS:
    shutil.copy(os.path.join("pf/cutout_311", f"{b}.webp"), os.path.join(assetdir, f"{b}.webp"))

# ---------- plot: F087-F129 vs F158-F184 ----------
S = pd.read_parquet("pf/sources.parquet", columns=["grid5", "r50_158"] + [f"{p}_{b}" for p in ("f", "e2", "m") for b in BANDS])
ok = S.grid5.astype(bool)
for b in BANDS:
    ok &= (S[f"f_{b}"] / S[f"e2_{b}"] >= 10)
F = S[ok]
stars = F[F.r50_158.between(0.10, 0.15) & (F.m_f158 < 24)].sample(400, random_state=1)
gals = F[F.r50_158 > 0.25].sample(400, random_state=1)
L = LIB[(LIB.cls == "field") & (LIB.sptnum >= 34) & (LIB.sptnum < 40)].dropna(subset=["F087-F106", "F106-F129", "F158-F184"]).copy()
assert L.spt.str.match(r"^T[4-9]").all(), L.spt.unique()
L["x"] = L["F087-F106"] + L["F106-F129"] + OFF["F087-F106"] + OFF["F106-F129"]; L["y"] = L["F158-F184"] + OFF["F158-F184"]
pts = lambda xs, ys, es=None: [[round(float(x), 3), round(float(y), 3)] + ([round(float(e), 3)] if es is not None else []) for x, y, e in zip(xs, ys, es if es is not None else xs)]
s_st = pts(stars.m_f087 - stars.m_f129, stars.m_f158 - stars.m_f184)
s_ga = pts(gals.m_f087 - gals.m_f129, gals.m_f158 - gals.m_f184)
s_lib = pts(L.x, L.y)
Bm = Bt[Bt.c087_129_kind == "measured"]; Bl = Bt[Bt.c087_129_kind == "lower limit"]
s_A = pts(A.c087_129, A.c158_184, A.e158_184); s_Bm = pts(Bm.c087_129, Bm.c158_184, Bm.e158_184); s_Bl = pts(Bl.c087_129, Bl.c158_184, Bl.e158_184)


def series_yaml(label, color, style, P):
    return f"      - label: \"{label}\"\n        color: '{color}'\n        style: {style}\n        points:\n" + "".join(f"          - {p}\n" for p in P)


# ---------- page text ----------
typeA = f"T{int(min(sptn(s) for s in A.best))}-T{int(max(sptn(s) for s in A.best))}"
dA = (A.d_pc.min(), A.d_pc.max()); dAw = (A.d_lo_wide.min(), A.d_hi_wide.max())
ZA = (A.Z_pc.min(), A.Z_pc.max())
dgA_any, dgA_pl, dqA = A.dchi2_gal_any, A.dchi2_gal_plaus, A.dchi2_qso
dgB_pl, dqB = Bt.dchi2_gal_plaus, Bt.dchi2_qso
amb_neg = Bt[Bt.dchi2_gal_any <= 0].sort_values("dchi2_gal_any")
amb_4 = Bt[(Bt.dchi2_gal_any > 0) & (Bt.dchi2_gal_any < 4)].sort_values("dchi2_gal_any")
pA = A.sort_values("P_point").iloc[0]
qz = (float(FIT.loc[A.name, "qso_z"].min()), float(FIT.loc[A.name, "qso_z"].max()))
n311 = (float(cut["f087"][5]), float(cut["f087"][3]))  # 311's deepest F087 visit: forced-flux error (nJy), exposure (s)
lim1 = 31.4 - 2.5 * math.log10(2 * n311[0] * math.sqrt(n311[1] / lt["f087"][2][0]))
tcm = C[C.tier == "C"].m_f129.sort_values().tolist()
errs = []
for d_ in RAWS:
    for n_ in viz_fail:
        t_ = open(f"pf/{d_}/vizier_{n_}.tsv", encoding="utf-8", errors="replace").read()
        errs.append("unreachable" if "not currently reachable" in t_ else "dropped" if "IncompleteRead" in t_ else
                    "bare" if "bare reply" in t_ else "timeout" if "timed out" in t_.lower() else "other")
assert len(errs) == len(RAWS) * len(viz_fail) and "other" not in errs, errs
err_txt = andjoin([x for x in (f"{errs.count('unreachable')} replies said 'The database is not currently reachable'" if errs.count("unreachable") else "",
                               f"{errs.count('dropped')} connections dropped" if errs.count("dropped") else "",
                               f"{errs.count('bare')} replies were empty (the query was never run)" if errs.count("bare") else "",
                               f"{errs.count('timeout')} queries timed out" if errs.count("timeout") else "") if x])
nword = {1: "one run", 2: "two runs", 3: "three runs", 4: "four runs", 5: "five runs", 6: "six runs", 7: "seven runs", 8: "eight runs"}
ordw = ["first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth"]
ans_run = {}  # the run in which each candidate's all-catalogue cone was first answered (processed reply, no error)
for i_, d_ in enumerate(RAWS):
    for f_ in sorted(glob.glob(f"pf/{d_}/vizier_*.tsv")):
        n_, t_ = os.path.basename(f_)[7:-4], open(f_, encoding="utf-8", errors="replace").read()
        if n_ not in ans_run and not t_.startswith("ERROR") and not re.search(r"^#INFO\s+Error=", t_, re.M) and re.search(r"^#INFO\s+-c=", t_, re.M):
            ans_run[n_] = i_
assert len(ans_run) == int(viz[1]), (len(ans_run), viz[1])
by_run = [sum(1 for v in ans_run.values() if v == i_) for i_ in range(len(RAWS))]
runs_txt = f"{nword[len(RUNS)]} started {andjoin([t[-5:] for t in k_t])} UTC on {k_t[0][:10]}, during a VizieR outage"
got_txt = andjoin([f"{k} in the {ordw[i]}" for i, k in enumerate(by_run) if k])
assert vmax == "F106-F129" and min(mA[0::2]) == mA[4]
resolved_txt = "; ".join(f"{short(v[0])} (r50 {float(v[9]):.2f}\", F087-F129 {float(v[1]):.2f} at S/N {float(v[3]):.1f})" for v in resolved_nm)
nearmiss_txt = ", ".join(f"{short(v[0])} ({float(v[1]):.2f}{'' if v[2] == 'measured' else ', a limit'}; r50 {float(v[9]):.2f}\")" for v in nm.values())
n_nm_lim = sum(v[2] == "lower limit" for v in nm.values())
q5c_txt = ", ".join(short(r["name"]) + " (" + r["reason"].split("; ")[1] + ")" for _, r in q5_compact.iterrows())
flux_txt = ", ".join(f"{b.upper()} {cut[b][4]}" for b in BANDS)
c4low_txt = ", ".join(short(n) for n, _, _ in c4low[:-1]) + " and " + short(c4low[-1][0]) if len(c4low) > 1 else short(c4low[0][0])
c4low_sig = (f"{float(c4low[0][2]):.1f} sigma each" if len({s for _, _, s in c4low}) == 1 else ", ".join(f"{float(s):.1f}" for _, _, s in c4low) + " sigma")
t_exp = lead.grism_s / lead.grism_exposures
assert abs(t_exp - t88["grism"][2][0]) < 1, (t_exp, t88)
tw = lambda nmz: andjoin([short(n) for n in nmz])
fp = lambda p: f"{float(p):.2f}" if float(p) >= 0.01 else f"{float(p):.1e}".replace("e-0", "e-")


def fmt_c087(r):
    if r.c087_129_kind == "measured":
        return f"{r.c087_129:.2f} +- {r.e087_129:.2f}"
    if r.c087_129_kind == "lower limit":
        return f"> {r.c087_129:.2f} (2 sigma)"
    return "no data"


meas_rows = "\n".join(
    f"| {r.tier} | {short(r.name)} | {r.ra:.5f} | {r.dec:+.5f} | {r.m_f129:.2f} | {r.m_f158_cat:.2f} | {r.c129_158:+.2f} +- {r.e129_158:.2f} | "
    f"{r.c158_184:+.2f} +- {r.e158_184:.2f} | {r.c106_129:.2f} +- {r.e106_129:.2f} | {fmt_c087(r)} | {r.r50_med:.3f} +- {r.r50_se:.3f} | {r.grism_exposures} |"
    for r in C.itertuples())
inf_rows = "\n".join(
    f"| {r.tier} | {short(r.name)} | {r.best.replace('.0', '')} ({r.type_range}) | {r.chi2:.1f} | {r.d_pc:.0f} | {r.d_lo_wide:.0f}-{r.d_hi_wide:.0f}{' (widened)' if r.widened else ''} | "
    f"{r.Z_pc:.0f} | {'' if pd.isna(r.P_point) else f'{r.P_point:.2f}'} | {r.dchi2_gal_plaus:+.1f} | {r.dchi2_gal_any:+.1f} | {r.dchi2_qso:+.1f} | {r.note if isinstance(r.note, str) else ''} |"
    for r in C.itertuples())
lab = {"f087": "0.87", "f106": "1.06", "f129": "1.29", "f158": "1.58", "f184": "1.84"}
cut_yaml = "".join(f"  - src: findings/assets/{ID}/{b}.webp\n    label: \"Roman {b.upper()} ({lab[b]} um) · {cut[b][2]} · {cut[b][4]} nJy (S/N {cut[b][6]})\"\n" for b in BANDS)
viz_line = (f"VizieR all-catalogue cone of {viz_r}\\\" (CfA mirror): "
            + (f"answered for {viz[1]} of {viz[0]} ({got_txt} of {runs_txt}), with no sign of a cut-off reply (known_complete.txt); "
               f"{viz[2]} not checked ({', '.join(short(x) for x in viz_fail)}): the mirror answered none of their all-catalogue queries: {err_txt}. "
               if viz_fail else
               f"answered for all {viz[0]} ({got_txt} of {runs_txt}; each status is re-derived from the raw replies, so an outage "
               f"reply counts as a failure, not as 'none'), with no sign of a cut-off reply (known_complete.txt). ") +
            f"Rows within {viz_r}\\\": VI/42 (a constellation look-up table) at every answered position; at {short(csl[0])}, I/350/comscanl {csl[2]}\\\" away, "
            f"a record of where Gaia was pointing (scanning law), not a source; at {short(apm[0])}, APM-North {apm[4]} {apm[3]}\\\" away, a blue-plate "
            f"detection (B {apm[6]}; red plate at its limit) with no Roman source within 4\\\" brighter than F087 {apm[7]}, so not this object, "
            f"whose B - F129 would be {float(apm[6]) - float(apm[2]):.1f}")
ucd_names = "; ".join(f"{lab_} ({c})" for c, lab_ in ucd_cats)
ucd_rowhits = [(r[0], h) for r in ucd_rows for h in r[6].split("; ") if re.search(r"\d+ row\(s\)$", h)]
ctl_n = lambda r: [int(x) for x in re.findall(r": (\d+) row\(s\)", r[2])]
ctl_pass = lambda r: bool(ctl_n(r)) and min(ctl_n(r)) > 0
n_tab = sum(len(ctl_n(r)) for r in ucd_rows)
ucd_unc = [r for r in ucd_rows if r[5] != "CHECKED"]
if not ucd_done:
    ucd_line = (f"Targeted {ucd_r:.0f}\\\" VizieR cones on {len(ucd_cats)} ultracool-dwarf catalogues ({ucd_names}): NOT YET DONE. The run on "
                f"2026-12-11 overlapped the VizieR outage; it is repeated when VizieR answers")
    n_ucd_pending = len(ucd_cats)
else:
    head_ = (f"Targeted {ucd_r:.0f}\\\" VizieR cones (CfA mirror) on {len(ucd_rows)} ultracool-dwarf catalogues ({ucd_names}), with a positive "
             f"control for each of their {n_tab} object tables: the same cone at the table's own first row must return that row")
    rows_ = (f"no row within {ucd_r:.0f}\\\" of any candidate" if not ucd_rowhits else "rows returned: " + "; ".join(f"{c}: {h}" for c, h in ucd_rowhits))
    if not ucd_unc:
        assert all(ctl_pass(r) and r[3] == r[4] == "26" for r in ucd_rows)
        ucd_line = (f"{head_}. Every control passed and all 26 queries were processed for every catalogue: {rows_}. A reply that did not echo "
                    f"the query position was treated as a failure and repeated, because during the outage the mirror also sent empty replies "
                    f"for queries it never ran (ucd.txt)")
    else:
        ucd_line = (f"{head_}: complete for {len(ucd_rows) - len(ucd_unc)}; incomplete for " + "; ".join(
            f"{r[0]} ({r[3]} of {r[4]} queries answered{'' if ctl_pass(r) else ', control not passed'})" for r in ucd_unc)
            + f" (control not passed or queries unanswered); {rows_}")
    n_ucd_pending = len(ucd_unc)
ucd_pending = n_ucd_pending > 0
pending = []
if int(viz[2]):
    pending.append(f"the VizieR all-catalogue cones for {viz[2]} candidates")
if ucd_pending:
    pending.append(f"the ultracool-dwarf cones for {n_ucd_pending} of {len(ucd_cats)} catalogues")
pending_txt = " and ".join(pending)
assert not ucd_rowhits, f"an ultracool-dwarf catalogue returned a row near a candidate: review before building ({ucd_rowhits})"
pend_result = f" Not yet complete: {pending_txt} (VizieR outage)." if pending else ""
pend_open = f"- **Known-object checks to finish:** {pending_txt}, once VizieR is reachable again.\n" if pending else ""
# ---------- prism spectrum of 41y66_311 (added 2026-12-11; pf/spec311, pf/PLAN.md "SPECTRA" amendments S1-S9) ----------
import ast
SP = "pf/spec311"
spec_scripts = ["pf_spec_cov.py", "fetch_cal.py", "pf_spec_geom.py", "pf_spec_wave.py", "pf_spec_edges.py", "pf_spec_mdwarf.py", "pf_spec_snr.py",
                "pf_spec_noise.py", "pf_spec_preflight.py", "pf_spec_strip.py", "pf_spec_field.py", "pf_spec_width.py", "pf_spec_fm.py", "pf_spec_extract.py",
                "pf_spec_classify.py", "pf_spec_pseudo.py", "pf_spec_controls.py", "pf_spec_inject.py", "pf_spec_unblind.py", "pf_spec_explist.py",
                "pf_spec_prereg.py", "pf_spec_s9.py", "pf_spec_types.py", "pf_spec_plot.py"]  # 311's spectrum scripts (attached below)
src311 = lambda s: os.path.join(SP, "frozen_code", s) if os.path.exists(os.path.join(SP, "frozen_code", s)) else os.path.join("tools", s)  # 311's frozen versions
WORD = os.environ.get("PF_311_WORDING", "confirmed")  # the user chose "confirmed" (2026-12-11)  # "measured" or "confirmed": the user's choice of wording for 311
assert WORD in ("measured", "confirmed"), WORD
spx = lambda f: open(os.path.join(SP, f), encoding="utf-8").read()
ul = spx("unblind_log.txt")
sp_dec = grab(r"^FINAL DECISION: ([^\n]+?)\s*$", ul, str)
assert sp_dec == "T", sp_dec
spsc = {}
for s in ("all", "1084", "1088"):
    m = grab(rf"^  {s}: best (\S+) \(red chi2 ([\d.]+)\); best T (\S+) range \('(\S+)', '(\S+)'\); best non-T (\S+) \(best M/L (\S+)\); "
             rf"dchi2\(nonT - T\) \+([\d.]+); bins (\d+)", ul, n=0)
    spsc[s] = dict(best=m.group(1), red=float(m.group(2)), bT=m.group(3), rng=(m.group(4), m.group(5)), bN=m.group(6), dchi=float(m.group(8)), bins=int(m.group(9)))
assert all(v["best"] == v["bT"] == spsc["all"]["bT"] for v in spsc.values())
sp_T = spsc["all"]["bT"].replace(".0", "")
sp_chi0 = ast.literal_eval(grab(r"^zero-flux chi2 / bins: (\{.*?\}) blank ranges", ul, str))
sp_blank = ast.literal_eval(grab(r"blank ranges: (\{.*?\})$", ul, str))
sp_flux = ast.literal_eval(grab(r"^synthetic / catalogue flux: (\{.*?\})$", ul, str))
sp_red_max = grab(r"red chi2 [\d.]+ \(max ([\d.]+)\)", ul)
sp_lim = grab(r"flux outside limits (\S+);", ul, str)
assert sp_lim == "none"
sp_snr = {rl: (grab(rf"^  roll {rl}: \d+ exposures; 1250-nm bin: predicted (\d+) nJy, blank noise (\d+) nJy -> S/N ([\d.]+)", ul, n=0)) for rl in ("1084", "1088")}
sp_par = "par of all 8 tiles identical to the blinded run; all pass" in ul
assert sp_par
s3 = spx("snr311.txt")
sp_snr0 = {rl: grab(rf"roll {rl}: \d+ exposures; 1250-nm bin: predicted \d+ nJy, blank noise (\d+) nJy -> S/N ([\d.]+)", s3, n=0) for rl in ("1084", "1088")}
ty = spx("types311.txt")
sp_dt = {k: grab(rf"^  {k} \+([\d.]+)$", ty) for k in ("T4.0", "T5.0", "T7.0", "T8.0", "M7.0")}
sp_gal = grab(r"^  best galaxy \S+ \+([\d.]+)$", ty); sp_qso = grab(r"^  best quasar \S+ \+([\d.]+)$", ty)
sp_ex = grab(r"^frozen rule with T6\.0 removed: (\S+); best (\S+); delta chi2 \(best non-T minus best T\) \+([\d.]+)", ty, n=0)
pr = spx("prereg.txt")
assert "match: True" in pr and "mismatches 0" in pr
sp_plan_sha = grab(r"^PLAN\.md sha256 logged at unblinding: ([0-9a-f]{64})", pr, str)
sp_plan_cut = grab(r"^PLAN\.md bytes 0-(\d+)", pr, int)
sp_log_sha = grab(r"^unblind_log\.txt sha256 ([0-9a-f]{64})", pr, str)
el = spx("explist.txt")
sp_prog = {p: grab(rf"^program {p}: (\d+) detector-exposures cover 311, (\d+) used \((\d+) s\); dates (\S+) to \S+; PA_V3 ([\d.]+)-([\d.]+) deg", el, n=0).groups() for p in ("1084", "1088")}
sp_prog = {p: (int(v[0]), int(v[1]), int(v[2]), v[3], v[4], v[5]) for p, v in sp_prog.items()}
sp_texp = {p: grab(rf"^\s+{p} r\d+ \d{{4}}\s+\d\d \S+\s+([\d.]+)", el) for p in ("1084", "1088")}
s9 = grab(r"^pseudo-targets F129 21-23: (\d+) of (\d+) inside ([\d.]+)-([\d.]+)", spx("s9_limits.txt"), n=0)
ct = spx("ctrl.txt")
sp_i = [float(x) for x in re.findall(r"^  roll \d+ f\d+: n \d+, median ([\d.]+),", ct, re.M)]
sp_i_n = [int(x) for x in re.findall(r"^  roll \d+ f\d+: n (\d+),", ct, re.M)]
assert len(sp_i) == 6 and ct.count("-> PASS") >= 8
sp_iv = grab(r"^\(iv\) classifier on (\d+) pseudo-targets F129 21-23: ([^\n]+)", ct, str, 0)
sp_iv_T = int(re.search(r"(?<!not )\bT (\d+)", sp_iv.group(2)).group(1)) if re.search(r"(?<!not )\bT \d+", sp_iv.group(2)) else 0
sp_vi = re.findall(r"^  roll (\d+): (\d+) tiles \(\d+ with an edge\), median \|dt_edge\| ([\d.]+), median \|dx\| ([\d.]+),", ct, re.M)
assert len(sp_vi) == 2
sp_pseudo_n = len(pd.read_csv(os.path.join(SP, "pseudo.csv")))
IJ = pd.read_csv(os.path.join(SP, "inject/summary.csv")); IJd = pd.read_csv(os.path.join(SP, "inject/summary_dim.csv"))
t5 = IJ[IJ.kind == "T5"]; nul = IJ[IJ.kind.isin(["M5", "L5", "flat", "blank"])]
t5d = IJd[IJd.kind == "T5d"]; l5d = IJd[IJd.kind == "L5d"]
assert (t5.decision == "T").sum() == len(t5) and (t5.best == "T5.0").all()
sp_null_T = int((nul.decision == "T").sum()); sp_null_n = len(nul)
sp_null_max = float(max(nul.dchi.max(), l5d.dchi.max()))
sp_t5d = (int((t5d.decision == "T").sum()), len(t5d), float(t5d.dchi.min()), float(t5d.dchi.max()), sorted(set(t5d.best)), sorted(set(t5d.excl_best)),
          int((t5d.excl_decision == "T").sum()))
sp_l5d = (int((l5d.decision == "T").sum()) + int((l5d.excl_decision == "T").sum()), len(l5d))
sp_t5d_snr = [dict(x.split(":") for x in s.split(";")) for s in t5d.snr]
sp_t5d_snr = (min(float(d["1084"]) for d in sp_t5d_snr), max(float(d["1084"]) for d in sp_t5d_snr), min(float(d["1088"]) for d in sp_t5d_snr), max(float(d["1088"]) for d in sp_t5d_snr))
sp_c0 = [dict((k, int(v.split("/")[0])) for k, v in (x.split(":") for x in s.split(";"))) for s in IJ[IJ.kind == "blank"].chi2_zero]
sp_c0 = {rl: (min(d[rl] for d in sp_c0), max(d[rl] for d in sp_c0)) for rl in ("1084", "1088")}
assert sp_c0 == {k: tuple(v) for k, v in sp_blank.items()}, (sp_c0, sp_blank)
sp_word = {"measured": f"has a Roman prism spectrum classified {sp_T} +- 1", "confirmed": f"is a spectroscopically confirmed {sp_T} dwarf (Roman prism spectrum, {sp_T} +- 1)"}[WORD]
sp_pa = (float(sp_prog["1088"][4]), float(sp_prog["1088"][5]), float(sp_prog["1084"][4]), float(sp_prog["1084"][5]))
sp_dpa = min(sp_pa[0], sp_pa[1]) - max(sp_pa[2], sp_pa[3])
sp_min_roll = min(spsc["1084"]["dchi"], spsc["1088"]["dchi"])
sp_lead_val = {"measured": f"{sp_T} prism spectrum", "confirmed": f"spectroscopically confirmed {sp_T}"}[WORD]
sp_corr = {"measured": "", "confirmed": f", and {short(lead['name'])} is now called a spectroscopically confirmed {sp_T} dwarf rather than a candidate"}[WORD]
sp_lab = {p: f"program {p}, {sp_prog[p][3]}, {sp_prog[p][1]} x {sp_texp[p]:.0f} s" for p in ("1088", "1084")}
shutil.copy(os.path.join(SP, "spec311.webp"), os.path.join(assetdir, "spec311.webp"))
# ---------- prism spectra of 39y69_515 and 42y67_764 (pf/PLAN.md amendment S10; built only with PF_S10=1) ----------
S10 = os.environ.get("PF_S10") == "1"
S10W = os.environ.get("PF_S10_WORDING", "measured")  # "measured" (default) or "confirmed": the user's choice of wording for 515 and 764
assert S10W in ("measured", "confirmed"), S10W
S2 = "pf/spec2"
X10 = {}
if S10:
    for tag, nm in (("515", "261p72x39y69_515"), ("764", "261p72x42y67_764")):
        u2 = open(f"{S2}/t{tag}/unblind{tag}_log.txt", encoding="utf-8").read()
        assert grab(r"^FINAL DECISION: ([^\n]+?)\s*$", u2, str) == "T"
        sc = {}
        for s_ in ("all", "1084", "1088"):
            m = grab(rf"^  {s_}: best (\S+) \(red chi2 ([\d.]+)\); best T (\S+) range \('(\S+)', '(\S+)'\); best non-T (\S+) \(best M/L (\S+)\); "
                     rf"dchi2\(nonT - T\) \+([\d.]+); bins (\d+)", u2, n=0)
            sc[s_] = dict(best=m.group(1), red=float(m.group(2)), bT=m.group(3), bN=m.group(6), dchi=float(m.group(8)), bins=int(m.group(9)))
        assert all(v["best"] == v["bT"] for v in sc.values())
        assert grab(r"rolls counted \[([^\]]*)\]", u2, str) == "'1084', '1088'"
        assert grab(r"flux outside limits (\S+);", u2, str) == "none"
        ty2 = open(f"{S2}/post/types{tag}.txt", encoding="utf-8").read()
        ct2 = open(f"{S2}/t{tag}/ctrl.txt", encoding="utf-8").read()
        iv = grab(r"^\(iv\) classifier on (\d+) pseudo-targets F129 21-(\d+): ([^\n]+)", ct2, str, 0)
        IJ2 = pd.read_csv(f"{S2}/t{tag}/inject/summary.csv"); IJ2d = pd.read_csv(f"{S2}/t{tag}/inject/summary_dim.csv")
        t5_ = IJ2[IJ2.kind == "T5"]; nul_ = IJ2[IJ2.kind.isin(["M5", "L5", "flat", "blank"])]
        t5d_ = IJ2d[IJ2d.kind == "T5d"]; l5d_ = IJ2d[IJ2d.kind == "L5d"]
        X10[tag] = dict(
            name=nm, sh=short(nm), sc=sc, T=sc["all"]["bT"].replace(".0", ""), bN=sc["all"]["bN"].replace(".0", ""),
            cfg=json.load(open(f"{S2}/t{tag}/unblind_config.json", encoding="utf-8")),
            flux=ast.literal_eval(grab(r"^synthetic / catalogue flux: (\{.*?\})$", u2, str)),
            chi0=ast.literal_eval(grab(r"^zero-flux chi2 / bins: (\{.*?\}) blank ranges", u2, str)),
            nexp={rl: grab(rf"^  roll {rl}: (\d+) exposures;", u2, int) for rl in ("1084", "1088")},
            snr_un={rl: grab(rf"^  roll {rl}: \d+ exposures; 1250-nm bin: predicted \d+ nJy, blank noise \d+ nJy -> S/N ([\d.]+)", u2) for rl in ("1084", "1088")},
            cover={rl: grab(rf"^  roll {rl}: ([\d.]+) of the 950-1750 nm bins finite -> counted", u2) for rl in ("1084", "1088")},
            red_max=grab(r"red chi2 [\d.]+ \(max ([\d.]+)\)", u2),
            dt={k: grab(rf"^  {k} \+([\d.]+)$", ty2) for k in [f"T{i}.0" for i in range(3, 10)] + ["M9.0", "L9.0"]},
            gal=grab(r"^  best galaxy \S+ \+([\d.]+)$", ty2), qso=grab(r"^  best quasar \S+ \+([\d.]+)$", ty2),
            ex=grab(r"^frozen rule with \S+ removed: (\S+); best (\S+); delta chi2 \(best non-T minus best T\) \+([\d.]+)", ty2, n=0),
            i_med=[float(x) for x in re.findall(r"^  roll \d+ f\d+: n \d+, median ([\d.]+),", ct2, re.M)],
            iv=(int(iv.group(1)), iv.group(2), len(re.findall(r"(?<!not )\bT \d+", iv.group(3)))),
            vi=re.findall(r"^  roll (\d+): \d+ tiles \(\d+ with an edge\), median \|dt_edge\| ([\d.]+), median \|dx\| ([\d.]+),", ct2, re.M),
            t5=(int((t5_.decision == "T").sum()), len(t5_), int(sum(("1084" in x and "1088" in x) for x in t5_.per_roll_best))),
            t5d=(int((t5d_.decision == "T").sum()), len(t5d_), int((t5d_.excl_decision == "T").sum()), sorted(set(t5d_.excl_best)), float(t5d_.dchi.min())),
            nullT=int((nul_.decision == "T").sum() + (l5d_.decision == "T").sum() + (l5d_.excl_decision == "T").sum()), nulln=len(nul_) + len(l5d_),
            nullmax=float(max(nul_.dchi.max(), l5d_.dchi.max())),
            dry=grab(r"^FINAL DECISION: ([^\n]+?)\s*$", open(f"{S2}/t{tag}/unblind{tag}_dryrun_log.txt", encoding="utf-8").read(), str),
            row=C[C.name == nm].iloc[0])
        assert len(X10[tag]["i_med"]) == 6 and len(X10[tag]["vi"]) == 2 and X10[tag]["iv"][2] == 0 and X10[tag]["nullT"] == 0
        assert X10[tag]["t5"][0] == X10[tag]["t5"][1] and X10[tag]["t5d"][0] == X10[tag]["t5d"][1]
        X10[tag]["t5d_both"] = int(sum(("1084" in x and "1088" in x) for x in t5d_.per_roll_best))
        xl2 = open(f"{S2}/post/explist_s10.txt", encoding="utf-8").read()
        X10[tag]["cov"] = {p_: tuple(int(v) for v in grab(rf"^program {p_}: (\d+) detector-exposures cover {tag}, (\d+) used", xl2, n=0).groups()) for p_ in ("1088", "1084")}
        assert all(X10[tag]["cov"][p_][1] == X10[tag]["nexp"][p_] for p_ in ("1088", "1084"))
        shutil.copy(f"{S2}/post/spec{tag}.webp", os.path.join(assetdir, f"spec{tag}.webp"))
    pre10 = open(f"{S2}/post/prereg_s10.txt", encoding="utf-8").read()
    assert pre10.count("cut reproduces it: True") == 2 and "mismatches against SHA256SUMS 0" in pre10 and pre10.count("logged inputs") == pre10.count("mismatches 0") - 0 and pre10.count("frozen copy match: True") == 2
    s10_cut = grab(r"^PLAN\.md bytes 0-(\d+)", pre10, int); s10_sha = grab(r"^PLAN\.md bytes 0-\d+ .*?sha256 ([0-9a-f]{64})", pre10, str)
    a5, a7 = X10["515"], X10["764"]
    s10_min = min(min(x["sc"]["1084"]["dchi"], x["sc"]["1088"]["dchi"]) for x in X10.values())
# ---------- prism attempts on the other six tier-A candidates (pf/PLAN.md amendment S11; built only with PF_S11=1) ----------
S11 = os.environ.get("PF_S11") == "1"
assert not S11 or S10
S3 = "pf/spec3"
if S11:
    u8 = open(f"{S3}/t845/unblind845_log.txt", encoding="utf-8").read()
    s11_final = grab(r"^FINAL DECISION: ([^\n]+?)\s*$", u8, str)
    assert s11_final == "inconclusive (contaminated)", s11_final
    assert grab(r"^classifier decision \(threshold ([\d.]+), rolls counted \[([^\]]*)\], rolls required \[([^\]]*)\]\): (\S+)", u8, str, 0).group(4) == "T"
    sc8 = {}
    for s_ in ("all", "1084", "1088"):
        m = grab(rf"^  {s_}: best (\S+) \(red chi2 ([\d.]+)\); best T (\S+) range \('(\S+)', '(\S+)'\); best non-T (\S+) \(best M/L (\S+)\); "
                 rf"dchi2\(nonT - T\) \+([\d.]+); bins (\d+)", u8, n=0)
        sc8[s_] = dict(best=m.group(1), red=float(m.group(2)), bT=m.group(3), bN=m.group(6), bML=m.group(7), dchi=float(m.group(8)), bins=int(m.group(9)))
    f8 = ast.literal_eval(grab(r"^synthetic / catalogue flux: (\{.*?\})$", u8, str))
    cfg8 = json.load(open(f"{S3}/t845/unblind_config.json", encoding="utf-8"))
    fail8 = grab(r"^contamination test FAILS: flux outside \(([\d.]+), ([\d.]+)\): \[([^\]]*)\]", u8, str, 0)
    bp8 = {rl: grab(rf"^  roll {rl}: median box/profile flux ratio 950-1750 nm ([\d.]+)", u8) for rl in ("1084", "1088")}
    snr8 = {rl: grab(rf"^  roll {rl}: \d+ exposures; 1250-nm bin: predicted \d+ nJy, blank noise \d+ nJy -> S/N ([\d.]+)", u8) for rl in ("1084", "1088")}
    nex8 = {rl: grab(rf"^  roll {rl}: (\d+) exposures;", u8, int) for rl in ("1084", "1088")}
    dry8 = grab(r"^FINAL DECISION: ([^\n]+?)\s*$", open(f"{S3}/t845/unblind845_dryrun_log.txt", encoding="utf-8").read(), str)
    ct8 = open(f"{S3}/t845/ctrl.txt", encoding="utf-8").read(); ct8a = open(f"{S3}/t845/ctrl150.txt", encoding="utf-8").read()
    i8 = [float(x) for x in re.findall(r"^  roll \d+ f\d+: n \d+, median ([\d.]+),", ct8a, re.M)]; assert len(i8) == 6
    iv8 = grab(r"^\(iv\) classifier on (\d+) pseudo-targets F129 21-24: ([^\n]+)", ct8, str, 0)
    iv8T = len(re.findall(r"(?<!not )\bT \d+", iv8.group(2))); assert iv8T == 0
    vi8 = re.findall(r"^  roll (\d+): \d+ tiles \(\d+ with an edge\), median \|dt_edge\| ([\d.]+), median \|dx\| ([\d.]+),", ct8, re.M); assert len(vi8) == 2
    IJ8 = pd.read_csv(f"{S3}/t845/inject/summary.csv"); IJ8d = pd.read_csv(f"{S3}/t845/inject/summary_dim.csv")
    t58 = IJ8[IJ8.kind == "T5"]; nul8 = IJ8[IJ8.kind.isin(["M5", "L5", "flat", "blank"])]; t5d8 = IJ8d[IJ8d.kind == "T5d"]; l5d8 = IJ8d[IJ8d.kind == "L5d"]
    assert (t58.decision == "T").all() and (t5d8.decision == "T").all() and (t5d8.excl_decision == "T").all()
    n8T = int((nul8.decision == "T").sum() + (l5d8.decision == "T").sum() + (l5d8.excl_decision == "T").sum()); assert n8T == 0
    s9c = open(f"{S3}/t845/s9check.txt", encoding="utf-8").read()
    s9fail = sum(1 for l in s9c.splitlines() if any(not 0.75 <= float(v) <= 1.40 for v in re.findall(r"F1[25][89] ([\d.]+)", l)))
    pre11 = open(f"{S3}/post/prereg_s11.txt", encoding="utf-8").read()
    assert "cut reproduces it: True" in pre11 and "mismatches against SHA256SUMS 0" in pre11 and "logged inputs 33; mismatches 0" in pre11
    s11_cut = grab(r"^PLAN\.md bytes 0-(\d+)", pre11, int); s11_sha = grab(r"^PLAN\.md bytes 0-\d+ .*?sha256 ([0-9a-f]{64})", pre11, str)
    # step 3 per candidate
    S11C = [("845", "261p72x40y69_845"), ("1298", "261p72x38y67_1298"), ("5994", "261p72x42y64_5994"), ("1274", "261p72x35y66_1274"),
            ("1495", "261p72x32y66_1495"), ("1238", "261p72x35y66_1238")]
    st3 = {}
    for tag, nm in S11C:
        ts = open(f"{S3}/t{tag}/tiles_summary.txt", encoding="utf-8").read()
        nall = len(re.findall(r"^r01\S+: ", ts, re.M)); nuse = ts.count("-> USE")
        r88, r84 = (int(v) for v in grab(r"^FINAL \S+: roll 1088 (\d+), roll 1084 (\d+)", ts, str, 0).groups())
        host = sum(1 for l in open(f"{S3}/hosting.txt") if l.split()[0] == f"t{tag}")
        d = dict(name=nm, sh=short(nm), row=C[C.name == nm].iloc[0], nall=nall, nuse=nuse, r88=r88, r84=r84, host=host, snr={}, tot=None)
        if nuse:
            sn = open(f"{S3}/t{tag}/snr{tag}.txt", encoding="utf-8").read()
            d["snr"] = {rl: grab(rf"^  roll {rl}: \d+ exposures; 1250-nm bin: predicted \d+ nJy, blank noise \d+ nJy -> S/N ([\d.]+)", sn) for rl in ("1084", "1088") if f"roll {rl}:" in sn}
            d["tot"] = grab(r"both rolls in quadrature: S/N ([\d.]+)", sn)
        st3[tag] = d
    n5994edge = len(re.findall(r"'edge:[^']*dk", open(f"{S3}/t5994/tiles_summary.txt", encoding="utf-8").read()))
    assert st3["845"]["tot"] >= 5 and all(st3[t]["tot"] is None or st3[t]["tot"] < 5 for t in st3 if t != "845")
    shutil.copy(f"{S3}/post/spec845.webp", os.path.join(assetdir, "spec845.webp"))
    n_not = sum(1 for t in st3 if t != "845")
    s11_out_txt = []
    for tag, d in st3.items():
        if tag == "845": res = f"prism S/N {d['tot']:.1f} -> extracted; decision \"{s11_final}\""
        elif d["tot"] is None: res = "no exposure passes the tile check -> not extracted"
        else: res = f"prism S/N {d['tot']:.1f} (< 5) -> not extracted"
        s11_out_txt.append((d, res))

claim = (f"In {area:.2f} deg2 of the Roman PFAC deep field (program 1084, romancal 1.2.0 cells), a colour selection frozen "
         f"before any candidate was viewed finds 26 photometric T-dwarf candidates, {nA + nB} of them with data in all five bands (F129 {C.m_f129.min():.2f}-{C.m_f129.max():.2f}). The {nA} "
         f"with F158 < 25 have the half-light radii of point sources and fit T-dwarf templates better than every physically plausible galaxy "
         f"model tried (chi2 worse by >= {fl(dgA_pl.min()):.0f}) and every quasar model (>= {fl(dqA.min()):.0f}), giving photometric types "
         f"{typeA} at about {dA[0]:.0f}-{dA[1]:.0f} pc. The brightest, {short(lead['name'])}, {sp_word}: under rules fixed before its "
         f"spectrum was seen, the SpeX {sp_T} standard fits best in each of two independent visits (programs 1088 and 1084), better than every "
         f"M, L, galaxy and quasar template by delta-chi2 >= {fl(sp_min_roll):.0f}. " + (({"measured": f"Two more tier-A candidates, {a5['sh']} and {a7['sh']}, pass the same test, frozen again before their spectra were seen: the best standards are {a5['T']} and {a7['T']}, a T standard fits best in each visit, and every non-T template is worse by delta-chi2 >= {fl(s10_min):.0f} in each visit. ", "confirmed": f"Two more tier-A candidates, {a5['sh']} and {a7['sh']}, are spectroscopically confirmed {a5['T']} and {a7['T']} dwarfs under the same test, frozen again before their spectra were seen (a T standard best in each visit; every non-T template worse by delta-chi2 >= {fl(s10_min):.0f} in each visit). "}[S10W] + ("The other 23 candidates' spectra have not been extracted." if not S11 else f"The other six tier-A candidates were attempted under the same rules, frozen again before any of their spectra was seen: five did not reach the pre-registered S/N or trace checks, and for {short('261p72x40y69_845')} the rule returns 'inconclusive (contaminated)'; none of the six has a spectral type. The other 17 candidates' spectra have not been extracted.")) if S10 else "The other 25 candidates' spectra have not been extracted."))
sdesc = f"26 T-dwarf candidates in Roman's PFAC deep field; the brightest (~{lead.d_pc:.0f} pc) " + {"measured": f"has a {sp_T} prism spectrum", "confirmed": f"is a spectroscopically confirmed {sp_T}"}[WORD]
if S10: sdesc = f"26 T-dwarf candidates in Roman's PFAC field; the brightest is a confirmed {sp_T}, the next two have {a5['T']} and {a7['T']} prism spectra" if WORD == "confirmed" else f"26 T-dwarf candidates in Roman's PFAC deep field; the 3 brightest have {sp_T}, {a5['T']} and {a7['T']} prism spectra"
sp_judg = {
    "measured": f"**Judgment:** that tier A are T dwarfs. For {short(lead['name'])} the Roman prism spectrum now shows the methane and water bands "
                f"directly ({sp_T}). Calling it a confirmed T dwarf rests on one reduction of one dataset (two visits), with no distance or proper motion yet. "
                f"The other {nA - 1} rest on photometry: every alternative we could test fails, but their spectra have not been extracted. One spectrum that "
                f"matches its photometric type supports the selection; it is not a measured success rate. The \"plausible galaxy\" restriction is also a judgment. By tier:",
    "confirmed": f"**Judgment:** that tier A are T dwarfs. {short(lead['name'])} is a spectroscopically confirmed {sp_T} dwarf: its Roman prism spectrum shows the methane and water "
                 f"bands directly. That rests on one reduction of one dataset (two visits), with no distance or proper motion yet. The other {nA - 1} rest on photometry: every alternative we could test fails, "
                 f"but their spectra have not been extracted. One spectrum that matches its photometric type supports the selection; it is not a measured "
                 f"success rate. The \"plausible galaxy\" restriction is also a judgment. By tier:"}[WORD]
if S10:
    sp_judg = sp_judg.replace(f"The other {nA - 1} rest on photometry: every alternative we could test fails, but their spectra have not been extracted. One spectrum that matches its photometric type supports the selection; it is not a measured success rate.",
        f"{a5['sh']} and {a7['sh']} also pass the pre-registered prism test ({a5['T']} and {a7['T']}){', and are called confirmed' if S10W == 'confirmed' else ''}; their spectra are noisier, and for {a7['sh']} one visit is a single exposure. The other {nA - 3} rest on photometry: every alternative we could test fails, but their spectra have not been extracted. Three spectra that all match their photometric types (within one subtype) support the selection; they are not a measured success rate.")
    assert f"The other {nA - 3} rest on photometry" in sp_judg
    if S11:
        sp_judg = sp_judg.replace(f"The other {nA - 3} rest on photometry: every alternative we could test fails, but their spectra have not been extracted.",
            f"The other {nA - 3} rest on photometry: every alternative we could test fails. Their prism spectra were attempted under the same rules and reached no decision: for 40y69_845 the T template fits best but a visit fails the contamination test, and the other five fall below the S/N or trace checks.")
        assert "reached no decision" in sp_judg
C88 = pd.read_csv("pf/spec_cov.csv", dtype={"program": str}); C88 = C88[C88.on_det]
cov = {(p, e): (C88[(C88.program == p) & (C88.element == e)].name.nunique(), C88[(C88.program == p) & (C88.element == e) & (C88.tier == "A")].name.nunique())
       for p, e in (("01084", "prism"), ("01088", "prism"), ("01088", "grism"))}
xl = spx("explist.txt")
sp_drop = (sum(1 for l_ in xl.splitlines() if "engineering_quality SUSPECT" in l_), xl.count("(S1 rule 3)"), xl.count("width rule)") + xl.count("flux rule)"))
assert len(sdesc) <= 120, len(sdesc)

spec_row = (f"""    value: "{short(lead['name'])}: {sp_T} +- 1"
    dim: "Roman prism, 2 visits; {sp_T} best in each, delta-chi2 >= {fl(sp_min_roll):.0f} vs every non-T template; the other 25 not extracted\"""" if not S10 else
    f"""    value: "{short(lead['name'])} {sp_T}, {a5['sh']} {a5['T']}, {a7['sh']} {a7['T']} (+- 1)"
    dim: "Roman prism, 2 visits each; a T standard best in each visit, delta-chi2 >= {fl(min(sp_min_roll, s10_min)):.0f} vs every non-T template; {'6 more tier A attempted: no decision (1 inconclusive, 5 below the S/N or trace checks); 17 not attempted' if S11 else 'the other 23 not extracted'}\"""")
# ---------- S10 page text (empty unless PF_S10=1) ----------
s11_evid = s11_meas = s11_left = s11_repro = s11_corr = ""
if S11:
    rows11 = "".join(f"  | {d['sh']} | {d['row'].m_f129:.2f} | {d['host']} | {d['nuse']} ({d['r88']} + {d['r84']}) | " +
                     (" / ".join((f"{d['snr'][rl]:.1f}" if rl in d['snr'] else "-") for rl in ('1088', '1084')) if d['snr'] else "-") + f" | {res} |\n" for d, res in s11_out_txt)
    s11_evid = f"""
**Prism attempts on the other six tier-A candidates (added 2026-12-11).**
- **Rules, frozen again before any of their spectra was seen** (PLAN.md amendment S11): the S10 method and thresholds, unchanged code (the 11 frozen scripts match the S10 hashes), and one rule for every candidate: extract only if the blank-aperture S/N at 1250 nm, predicted after the neighbours' traces are subtracted and with every candidate blanked, reaches 5 for the two programs combined. All six had failed the pilot's S/N test before contamination was modelled. The exposure list of each was frozen and written into PLAN.md before its S/N was computed.
- **Trace models** were fitted for 31 new pointing groups (`spec_s11_geometry.txt`). Two program-1088 detectors gave no usable model at any starting value; all of {st3['1495']['sh']}'s program-1088 exposures are on them, so it has no program-1088 data; the exposure-quality rules and the requirement that a target lie inside the stars that calibrate its trace model (or have >= 3 check stars) removed more.
- **Outcome:**

  | Candidate | F129 | covering exposures | kept (1088 + 1084) | S/N at 1250 nm, 1088 / 1084 | result |
  |---|---|---|---|---|---|
{rows11}
  For {st3['5994']['sh']}, {st3['5994']['host'] - st3['5994']['nall']} of its {st3['5994']['host']} exposures were removed by the exposure-quality rules and all {st3['5994']['nall']} others failed the trace check: the fitted dispersion-scale offset failed its limit in every tile ({n5994edge} of them at the edge of the search grid), in a field with about twice as many sources per tile as the others. It was not investigated further. {st3['1274']['sh']}'s program-1088 exposures were removed by the exposure-quality rules or failed the check-star test.
- **{st3['845']['sh']}: controls**, run before unblinding with all 26 candidates blanked: field sources on the same exposures give synthetic / catalogue fluxes {min(i8):.2f}-{max(i8):.2f} per visit and band (pass 0.90-1.10); {iv8T} of {iv8.group(1)} field sources with F129 21-24 (within 250") are called T; a SpeX T5 added to the pixels at {len(t58)} nearby positions is called T at {int((t58.decision == 'T').sum())}/{len(t58)}; nulls (M5, L5, flat, nothing, dimmed L5) are called T at {n8T} of {len(nul8) + len(l5d8)}; trace alignment {vi8[0][1]} / {vi8[1][1]} rows (programs 1084 / 1088). The injection positions are noisier than {st3['845']['sh']} itself, so the dimmed-T5 test ran at full brightness. The contamination test failed on the injected T5 at {s9fail} of the 3 positions matched to {st3['845']['sh']}'s contamination, and the dry run of the unblinding script on one of them returned "{dry8}".
- **One run.** {st3['845']['sh']} was unblinded once by the frozen unblinding script. The run logged the sha256 of PLAN.md: the attached PLAN.md cut before its "### SPECTRA RESULT (S11)" heading (the first {s11_cut:,} bytes, ending before the empty line) reproduces it ({s11_sha[:16]}...), and the script, config and all 33 logged inputs match (`spec_s11_prereg.txt`).
"""
    s11_meas = f"""
**Prism spectrum of {st3['845']['sh']}: rule result "{s11_final}"** (`spec_s11_845_roll1088.csv`, `spec_s11_845_roll1084.csv`; 950-1750 nm). By the rule only program 1084 had to show a T best fit (program 1088's predicted S/N, {cfg8['snr']['1088']}, is below 5):

| | program 1088 | program 1084 | both visits |
|---|---|---|---|
| best template | SpeX {sc8['1088']['best'].replace('.0', '')} | SpeX {sc8['1084']['best'].replace('.0', '')} | SpeX {sc8['all']['best'].replace('.0', '')} |
| delta-chi2, best non-T minus best T | +{sc8['1088']['dchi']:.0f} ({sc8['1088']['bN'].replace('.0', '')}) | +{sc8['1084']['dchi']:.0f} ({sc8['1084']['bN'].replace('.0', '')}; best M/L {sc8['1084']['bML'].replace('.0', '')}) | +{sc8['all']['dchi']:.0f} ({sc8['all']['bN'].replace('.0', '')}) |
| reduced chi2 of the best T | {sc8['1088']['red']:.2f} | {sc8['1084']['red']:.2f} | {sc8['all']['red']:.2f} |
| exposures | {nex8['1088']} x 190 s | {nex8['1084']} x 699 s | |
| S/N at 1250 nm: frozen in the config (used by the rule) / recomputed in the unblinding run | {cfg8['snr']['1088']} / {snr8['1088']:.1f} | {cfg8['snr']['1084']} / {snr8['1084']:.1f} | |
| synthetic / catalogue flux, F106 / F129 / F158 | {f8['1088 f106']:.2f} / {f8['1088 f129']:.2f} / {f8['1088 f158']:.2f} | {f8['1084 f106']:.2f} / {f8['1084 f129']:.2f} / {f8['1084 f158']:.2f} | |
| box / profile flux | {bp8['1088']:.2f} | {bp8['1084']:.2f} | |

- The classifier returns "T", but the contamination test (synthetic / catalogue F129 and F158 within {cfg8['flux_lim'][0]:.2f}-{cfg8['flux_lim'][1]:.2f}) fails in program 1088 (F158 {f8['1088 f158']:.2f}), so the rule's result is "{s11_final}". The two visits also disagree on the subtype ({sc8['1088']['best'].replace('.0', '')} and {sc8['1084']['best'].replace('.0', '')}). {st3['845']['sh']} stays a photometric candidate.
- Not part of the rule (after unblinding): program 1088's trace has a red, extended galaxy (F158 23.6, r50 0.42") 43 rows along it, which the model held at its catalogue colours instead of refitting. Extra light from it would explain the excess red flux in that visit, but this was not tested.

![Roman prism spectrum of {st3['845']['sh']} with the SpeX {sc8['all']['bT'].replace('.0', '')} standard (rule result: {s11_final})](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/assets/{ID}/spec845.webp)

"""
    s11_left = f"""- **For the six other tier-A candidates (S11):**
  - {st3['845']['sh']}'s rule result rests on program 1084 alone for the T requirement: one detector, one pointing, 2 x 699 s. Its program-1088 tiles had no check stars.
  - the exposures removed by rules written before the spectra were seen (`spec_s11_geometry.txt`, `spec_s11_step3.txt`). These are limits of this pipeline's trace models and contamination model, not necessarily of the data: {st3['1495']['sh']} kept {st3['1495']['nuse']} of {st3['1495']['host']} covering exposures, {st3['1298']['sh']} lost one program-1084 pair to the trace check, {st3['1274']['sh']} has program 1084 only, and {st3['5994']['sh']} has no usable exposure.
  - one rule outcome depended on which other pointings had been fetched: of each program-1088 pair 0002/0003 the wider exposure was dropped on two detectors and kept on a third (PLAN.md S11). This does not affect any decision.
  - for {st3['845']['sh']}'s field fewer field sources lie within 150" than the false-positive control needs, so that control was widened to 250" as the plan required.
"""
    s11_repro = """10. **The other six tier-A candidates** (PLAN.md S11): the same frozen tools (hashes `spec_s11_SHA256SUMS.txt`, identical to S10's), driven by the scripts in `spec_s11_scripts.txt` (each under a `### <name>` header: per-group trace models, the re-implemented flux rule, the rule table, the tile summary, the run scripts); `s11_plot3.py` and `s11_prereg3.py` for this page. Trace models and widths of the groups used are in `spec_s11_field_models.txt`; per-candidate pre-flight, hull, tile and S/N outputs in `spec_s11_step3.txt`.
"""
    s11_corr = (f"- 2026-12-11: added prism attempts on the other six tier-A candidates under rules frozen and hashed before any of their spectra was seen (PLAN.md S11; Evidence, Measured, Left out). "
                f"None reached a spectral type: 40y69_845's rule result is 'inconclusive (contaminated)', and the other five did not pass the S/N or trace checks. The claim, the spectra row, the judgment and the open questions now say so; every other number is unchanged.\n")

s10_evid = s10_meas = s10_inf = s10_comp = s10_left = s10_repro = s10_corr = ""
if S10:
    def ctl_rows(x):
        return [("Flux scale: field sources on the same exposures, synthetic F106 / F129 / F158 vs catalogue", f"median ratio {min(x['i_med']):.2f}-{max(x['i_med']):.2f} per visit and band (pass 0.90-1.10)"),
                ("False positives: field sources with F129 21-24", f"{x['iv'][2]} of {x['iv'][0]} called T"),
                ("Trace alignment of the brighter field sources, program 1084 / 1088 (pass <= 0.75 rows, <= 0.5 px)", f"median {x['vi'][0][1]} / {x['vi'][1][1]} rows along, {x['vi'][0][2]} / {x['vi'][1][2]} px across"),
                ("SpeX T5 added to the pixels at 6 nearby positions, at the target's F129", f"T at {x['t5'][0]}/{x['t5'][1]} ({x['t5'][2]} of the 6 with both visits usable)"),
                ("The same T5 dimmed to the target's predicted S/N", f"T at {x['t5d'][0]}/{x['t5d'][1]} ({x['t5d_both']} of {x['t5d'][1]} with both visits usable; delta-chi2 >= +{fl(x['t5d'][4]):.0f}); with T5 removed from the templates, T at {x['t5d'][2]}/{x['t5d'][1]} (best {'/'.join(v.replace('.0', '') for v in x['t5d'][3])})"),
                ("Nulls added to the pixels: SpeX M5, L5, flat, nothing, and L5 dimmed", f"{x['nullT']} of {x['nulln']} called T; largest null delta-chi2 {x['nullmax']:+.1f}")]
    assert [r[0] for r in ctl_rows(a5)] == [r[0] for r in ctl_rows(a7)]
    ctl_md = "".join(f"  | {l} | {v5} | {v7} |\n" for (l, v5), (_, v7) in zip(ctl_rows(a5), ctl_rows(a7)))
    s10_evid = f"""
**Prism spectra of {a5['sh']} and {a7['sh']} (added 2026-12-11).**
- **Why these two.** They are the next-brightest tier-A candidates (F129 {a5['row'].m_f129:.2f} and {a7['row'].m_f129:.2f}, against {lead.m_f129:.2f} for {short(lead['name'])}), and the plan named them as the next two to extract.
- **Rules, frozen again before either trace was seen** (PLAN.md amendment S10). The method and every threshold are those of {short(lead['name'])} (delta-chi2 25; contamination test {a5['cfg']['flux_lim'][0]:.2f}-{a5['cfg']['flux_lim'][1]:.2f} and reduced chi2 <= {a5['red_max']:.1f}). S10 adds what the new detectors needed: trace models for them (on one program-1084 detector the blue edge drifts with position, so that model has a linear term), a refit of neighbours that are bright in F158 but faint in F129, and a visit counts only if >= 75% of its 950-1750 nm bins are usable (both visits of both targets: {a5['cover']['1084']:.2f} / {a5['cover']['1088']:.2f} and {a7['cover']['1084']:.2f} / {a7['cover']['1088']:.2f}). The S/N used by the rule was predicted from blank apertures before unblinding: {a5['cfg']['snr']['1084']} / {a5['cfg']['snr']['1088']} for {a5['sh']} and {a7['cfg']['snr']['1084']} / {a7['cfg']['snr']['1088']} for {a7['sh']} (programs 1084 / 1088).
- **Data.** The target's undispersed position falls on a detector in {a5['cov']['1088'][0]} program-1088 and {a5['cov']['1084'][0]} program-1084 exposures for {a5['sh']}, and {a7['cov']['1088'][0]} and {a7['cov']['1084'][0]} for {a7['sh']}. The rules kept {a5['cov']['1088'][1]} (190 s each) and {a5['cov']['1084'][1]} (699 s each) for {a5['sh']}, and {a7['cov']['1088'][1]} and {a7['cov']['1084'][1]} for {a7['sh']}; `spec_s10_explist.txt` gives the reason for each one left out (pipeline flag, trace off the array, a trace-model group failing the geometry rule, the star-width and star-flux rules). For {a7['sh']}, four program-1088 exposures on a second detector were dropped after their tiles had been fitted, but before unblinding: the target lies outside the stars that calibrate that trace model and each tile had only one check star (PLAN.md S10). So {a7['sh']}'s program-1088 spectrum is 1 of {a7['cov']['1088'][0]} covering exposures.
- **One run each.** Each target was unblinded once by `s10_pf_spec_unblind2.py`. Both runs logged the sha256 of PLAN.md: the attached PLAN.md cut before its "### SPECTRA RESULT (S10)" heading (the first {s10_cut:,} bytes) reproduces it ({s10_sha[:16]}...), and the scripts, configs and inputs match the logged hashes (`spec_s10_prereg.txt`).
- **Controls**, run before unblinding with all 26 candidates blanked:

  | Control | {a5['sh']} | {a7['sh']} |
  |---|---|---|
{ctl_md}
  A dry run of the unblinding script on an injected, dimmed T5 (no candidate pixels) returned "T" for {a7['sh']}'s field. For {a5['sh']}'s field it returned "{a5['dry']}": the contamination test compares the synthetic fluxes with {a5['sh']}'s own catalogue fluxes, which the dimmed template does not match by construction; against the injected template's own fluxes it passes (`spec_s10_515_s9check.txt`).
"""
    def mtab(x):
        sc = x["sc"]; f = x["flux"]
        return f"""**Prism spectrum of {x['sh']}** (`spec_s10_{x['sh'][-3:]}_roll1088.csv`, `spec_s10_{x['sh'][-3:]}_roll1084.csv`; 950-1750 nm):

| | program 1088 | program 1084 | both visits |
|---|---|---|---|
| best template | SpeX {sc['1088']['best'].replace('.0', '')} | SpeX {sc['1084']['best'].replace('.0', '')} | SpeX {sc['all']['best'].replace('.0', '')} |
| delta-chi2, best non-T minus best T | +{sc['1088']['dchi']:.0f} ({sc['1088']['bN'].replace('.0', '')}) | +{sc['1084']['dchi']:.0f} ({sc['1084']['bN'].replace('.0', '')}) | +{sc['all']['dchi']:.0f} ({sc['all']['bN'].replace('.0', '')}) |
| reduced chi2 of the best T | {sc['1088']['red']:.2f} | {sc['1084']['red']:.2f} | {sc['all']['red']:.2f} |
| bins | {sc['1088']['bins']} | {sc['1084']['bins']} | {sc['all']['bins']} |
| exposures | {x['nexp']['1088']} x 190 s | {x['nexp']['1084']} x 699 s | |
| S/N at 1250 nm: predicted (used by the rule) / measured after unblinding | {x['cfg']['snr']['1088']} / {x['snr_un']['1088']:.1f} | {x['cfg']['snr']['1084']} / {x['snr_un']['1084']:.1f} | |
| synthetic / catalogue flux, F106 / F129 / F158 | {f['1088 f106']:.2f} / {f['1088 f129']:.2f} / {f['1088 f158']:.2f} | {f['1084 f106']:.2f} / {f['1084 f129']:.2f} / {f['1084 f158']:.2f} | |

- Relative to {x['T']} (both visits, rescaled): """ + ", ".join(f"{k.replace('.0', '')} +{v:.0f}" for k, v in x["dt"].items() if k.startswith("T") and v > 0) + f"""; M9 +{x['dt']['M9.0']:.0f}, L9 +{x['dt']['L9.0']:.0f}; best galaxy +{x['gal']:.0f}, best quasar +{x['qso']:.0f} (`spec_s10_{x['sh'][-3:]}_types.txt`, computed after unblinding). With {x['T']} removed, the rule still returns {x['ex'].group(1)} (best {x['ex'].group(2).replace('.0', '')}).

![Roman prism spectrum of {x['sh']} with the SpeX {x['T']} standard](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/assets/{ID}/spec{x['sh'][-3:]}.webp)

"""
    s10_meas = "\n" + mtab(a5) + mtab(a7)
    s10_inf = f"- For {a5['sh']} and {a7['sh']} the prism types ({a5['T']} and {a7['T']}, +- 1) are within one subtype of the photometric types ({a5['row'].best.replace('.0', '')} and {a7['row'].best.replace('.0', '')}); their distances are from the photometric types and are unchanged.\n"
    s10_comp = f", and of {a5['sh']} and {a7['sh']}"
    s10_left = f"""- **For the spectra of {a5['sh']} and {a7['sh']}:**
  - {a7['sh']}'s program-1088 spectrum is a single 190 s exposure. Its measured S/N at 1250 nm after unblinding is {a7['snr_un']['1088']:.1f}, below the rule's per-visit threshold of 5; the rule used the S/N predicted before unblinding ({a7['cfg']['snr']['1088']}), as for {short(lead['name'])}. That visit alone gives delta-chi2 +{a7['sc']['1088']['dchi']:.0f}; program 1084 alone gives +{a7['sc']['1084']['dchi']:.0f}. Its spectral indices in that visit are noisy and are not used.
  - {a5['sh']}'s program-1084 reduced chi2 is {a5['sc']['1084']['red']:.2f} (both visits {a5['sc']['all']['red']:.2f}, against the limit of {a5['red_max']:.1f}): the J-band peak near 1.27 um stands above the {a5['T']} and T6 standards. This was not investigated further.
  - for {a5['sh']}, at 2 of the 6 injection positions every program-1084 tile failed the tile checks, so the T5 injection there tested program 1088 only.
  - not modelled: a source 1.4" from {a7['sh']} detected only on 2026-10-10 (5 visit-band detections), and in none of the 37 detections of {a7['sh']} on later dates, 2026-10-14 to 2026-12-01 (`spec_s10_764_neighbour.txt`); the prism visits are 2026-10-17 and 2026-12-06. Also a red neighbour of {a7['sh']} that the F158 rule selected for refitting on the program-1088 exposure was not refitted (either its trace misses the tile or its trace S/N is below 10).
  - changes made while the targets were blinded but after some control results, each dated in PLAN.md (S10): trace models refitted per pointing group, the blue-edge drift term, the per-visit coverage rule and the refit of F158-bright neighbours.
"""
    # S10 frozen scripts byte-identical to 311's frozen copies (attached under their plain names) are not attached twice (PR file limit)
    S10_SAMEL = sorted(f for f in os.listdir(f"{S2}/frozen_code") if f.endswith(".py") and f in spec_scripts
                       and open(f"{S2}/frozen_code/{f}", "rb").read() == open(src311(f), "rb").read())
    S10_SAME = (", ".join(f"`{f}`" for f in S10_SAMEL[:-1]) + (" and " if len(S10_SAMEL) > 1 else "") + f"`{S10_SAMEL[-1]}`" + " did not change for S10: the attached copies under those names are byte-identical to the S10 frozen files (same sha256 as in `spec_s10_SHA256SUMS.txt`), so no `s10_` copy of them is attached.") if S10_SAMEL else ""
    s10_repro = f"""9. **Prism spectra of {a5['sh']} and {a7['sh']}** (PLAN.md S10; frozen hashes in `spec_s10_SHA256SUMS.txt`): the `s10_*.py` scripts are the frozen S10 versions of the tools above (run as `tools/<name without s10_>`; `s10_pf_spec_tb0.py` and `s10_pf_spec_hull.py` are new), with `s10_pf_spec_unblind2.py` (the single unblinding run per target, configs `spec_s10_*_unblind_config.json`), and for this page `s10_types2.py`, `s10_plot2.py`, `s10_prereg2.py`, `s10_explist2.py` and `s10_s9check.py`; {S10_SAME} The six shell scripts `run_*.sh`, concatenated in `spec_s10_run_scripts.txt` (each under a `### <name>` header, bytes otherwise unchanged), give the environment settings and options used for the trace models, tiles, field-source controls and injections.
"""
    s10_corr = (f"- 2026-12-11: added the Roman prism spectra of {a5['sh']} ({a5['T']}) and {a7['sh']} ({a7['T']}), extracted under rules frozen and hashed before either spectrum was seen (PLAN.md S10; Evidence, Measured, Inferred, Left out). "
                f"The claim, the short description, the spectra row, the judgment and the open questions now say so{', and both are called spectroscopically confirmed' if S10W == 'confirmed' else ''}; the photometric selection and every other number are unchanged. The other 23 candidates' spectra remain unextracted.\n")

md = f"""---
id: {ID}
name: "26 T-dwarf candidates in the Roman PFAC deep field"
batch_count: 26
short_description: "{sdesc}"
claim: "{claim}"
claim_type: new discovery
kind: brown-dwarf-candidates
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-11'
viewer: data-plot
images:
  cutouts:
{cut_yaml}  fov_arcsec: 5.6
  scale_label: '5.6" across, centred on {lead['name']} (RA {lead.ra:.5f}, Dec {lead.dec:+.5f}); deepest single visit per band, all five frames on one brightness scale; north up, east left (skycell grid, within ~2 deg)'
  figure: findings/assets/{ID}/spec311.webp
  figure_caption: 'Roman WFI prism spectrum of {short(lead['name'])} from two visits ({sp_lab['1088']}; {sp_lab['1084']}), with the best T standard (SpeX {sp_T}) and the best non-T template (SpeX {spsc['all']['bN'].replace('.0', '')}), each scaled by least squares over the shaded fit range. Error bars: scatter of blank apertures beside the trace.'
coords:
  ra_deg: {lead.ra:.6f}
  dec_deg: {lead.dec:.6f}
identifiers:
  - "Roman WFI program 1084 (PFAC deep field): romancal 1.2.0 L4 per-visit skycell catalogues and L3 per-visit skycell coadds"
  - "Candidate names are <skycell>_<catalogue source id>, e.g. {lead['name']}"
summary_rows:
  - label: candidates
    value: "26 ({nA} + {nB} + {nCt})"
    dim: "tier A: F158 < 25, stellar sizes · B: fainter, all five bands · C: no F087 data"
  - label: {"lead candidate" if WORD == "measured" else "brightest (confirmed)"}
    value: "{short(lead['name'])}: {sp_lead_val}, ~{lead.d_pc:.0f} pc"
    dim: "F129 {lead.m_f129:.2f} · distance from its photometric type {lead.best.replace('.0', '')}, range {lead.d_lo_wide:.0f}-{lead.d_hi_wide:.0f} pc"
  - label: galaxies / quasars
    value: "tier A: chi2 worse by >= {fl(dgA_pl.min()):.0f} / >= {fl(dqA.min()):.0f}"
    dim: "{n_phys:,} plausible galaxy and {n_qso:,} quasar models vs T templates; tier C not separable without F087"
  - label: size
    value: "{szc_all[0]}/{szc_all[1]} in the stellar r50 window"
    dim: "{szc_all[2]} expected for compact sources of the same F158 (exact P {fp(ex_c[0])}); window chosen after inspection"
  - label: expected count
    value: "{n_s1} at stage 1 vs {ex[0]:.1f}"
    dim: "T4-T9 expected (range {ex[3]:.1f}-{ex[4]:.1f}); 26 after stage 2"
  - label: known objects
    value: "none listed"
    dim: "SIMBAD, Gaia DR3, CatWISE2020, {len(ucd_rows)} ultracool-dwarf catalogues (positive controls pass); VizieR all-catalogue {viz[1]}/{viz[0]} answered"
  - label: spectra
{spec_row}
viewer_data:
  export_pill: "Roman PFAC deep field · 26 T-dwarf candidates · {f"{short(lead['name'])}: confirmed {sp_T} · {a5['sh']}: {a5['T']} · {a7['sh']}: {a7['T']} (prism)" if S10 else f"{short(lead['name'])}: {sp_T} prism spectrum"}"
  plot:
    mode: scatter
    x_label: "F087 - F129 (AB mag): steepness of the red optical slope"
    y_label: "F158 - F184 (AB mag): methane absorption makes T dwarfs negative"
    x_min: -0.5
    x_max: 4.0
    y_min: -1.4
    y_max: 0.8
    x_ref: {R['c087_129_min']}
    y_ref: {R['c158_184_max']}
    legend_pos: bottom-left
    annotations:
      - x: {lead.c087_129:.3f}
        y: {lead.c158_184:.3f}
        text: "{short(lead['name'])} (cutout)"
        align: left
        color: '#b91c1c'
    series:
{series_yaml("Roman point sources in the field (r50 0.10-0.15\\\", F158 < 24, S/N >= 10 in all five bands; random 400)", "#9ca3af", "points", s_st)}{series_yaml("Resolved galaxies (r50 > 0.25\\\", same S/N; random 400)", "#93c5fd", "points", s_ga)}{series_yaml(f"SpeX field T4-T9 spectra through the Roman filters, with the A4 offsets ({len(L)})", "#16a34a", "points", s_lib)}{series_yaml("Tier B, F087 measured (F158 >= 25)", "#f59e0b", "points", s_Bm)}{series_yaml("Tier B, F087 a 2-sigma limit (x is a lower limit)", "#fcd34d", "points", s_Bl)}{series_yaml("Tier A (F158 < 25); tier C has no F087 and is not shown", "#b91c1c", "points", s_A)}reproduce:
  command: "python -I tools/pf_entry.py <repo_root>   # last step; the full order is under Reproduce, run from a folder holding tools/ (these scripts) and pf/ (inputs)"
  files:
    - path: findings/code/{ID}/catalog.csv
      label: "The 26 candidates: positions, forced photometry and colours with errors, size, photometric types, distances, galaxy/quasar fits, grism coverage"
    - path: findings/code/{ID}/left_out.csv
      label: "Everything left out, with the reason (stage-2 failures, post-inspection removals, Q5-only failures, the romancal 1.0.x cells)"
    - path: findings/code/{ID}/PLAN.md
      label: "Pre-registered plan with dated amendments and notes (what came after inspection is marked)"
    - path: findings/code/{ID}/STEELMAN.md
      label: "The strongest case against the claim, tested point by point"
    - path: findings/code/{ID}/exposures_extract.csv
      label: "Program-1084 exposures after the last catalogue (2026-12-06/07) and the program-1088 grism/prism exposures, from the exposure list"
__FILES__
  repo: null
  data_inputs: "Roman WFI program 1084 L4 per-visit skycell catalogues (columns read by HTTP range) and L3 per-visit skycell coadds (101 x 101 px stamps read by HTTP range) from the STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1084/); L2 WCS headers of programs 1084 and 1088 (exposure list and grism coverage only); SPLAT (github.com/aburgasser/splat) Roman WFI filter curves and SpeX prism spectra; SIMBAD and VizieR (CfA mirrors), Gaia DR3 (ESA TAP), CatWISE2020 (IRSA TAP). About 4.5 GB of catalogue columns, not kept in the repo."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument: program 1084 (PFAC deep field, {d0} to {d1} in the catalogues used); program 1088 (grism and prism, {d88[0]})"
  measured_by: "Roman SOC pipeline (romancal 1.2.0 catalogues and coadds); forced photometry, selection, typing and every control by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Roman WFI program 1084 (PFAC deep field)"
  release: "romancal 1.2.0 products as listed in the STScI open-data bucket on 2026-12-10 UTC"
  usage_rules: "Public files in the STScI open-data bucket"
known_check:
  date: "2026-12-11"
  sources:
    - "SIMBAD (CfA mirror TAP, {rad['SIMBAD']}\\\"): none for {kn['SIMBAD']} of 26. Gaia DR3 (ESA TAP, {rad['Gaia DR3']}\\\"): none for {kn['Gaia DR3']} of 26. CatWISE2020 (IRSA TAP, {rad['CatWISE2020']}\\\"): none for {kn['CatWISE2020']} of 26. Positive control on the same code path: {ctl_names[0]} and {ctl_names[1]} (G {ctl_g:.1f}) in the field were returned by SIMBAD ({ctl_hits['SIMBAD']}/2), Gaia ({ctl_hits['Gaia DR3']}/2) and CatWISE ({ctl_hits['CatWISE2020']}/2)"
    - "{viz_line}"
    - "{ucd_line}"
    - "Legacy Surveys DR9: the field is covered (a g, r, z cutout has data everywhere), but the candidates are far below its depth, so its catalogue is not used as evidence (the Data Lab catalogue service was also failing with pool timeouts)"
    - "Literature and Skydex (arXiv abstract searches and a Skydex search, 2026-12-10/11): no search for T dwarfs in Roman data found. arXiv:2612.08216 gives synthetic Roman colours of brown dwarfs; arXiv:2611.31352 simulates quasar selection with the Roman grism, including separation from M/L/T dwarfs, and names no PFAC object. Skydex has no T dwarf from Roman data"
  result: "No catalogue checked lists any of the 26. None of them reaches these magnitudes, so this is expected and is not evidence of novelty.{pend_result}"
reported_to: "not yet"
---

## Evidence

**Data.**
- Roman WFI program 1084 imaged the PFAC deep field (Galactic latitude +31 deg) in F087, F106, F129, F158 and F184. The catalogues used span {d0} to {d1}.
- Visits per band:

  | Band | Visits | Dates |
  |---|---|---|
  | F087 | {fb.loc['f087', 'visits']} | {fb.loc['f087', 'dates']} |
  | F106 | {fb.loc['f106', 'visits']} | {fb.loc['f106', 'dates']} |
  | F129 | {fb.loc['f129', 'visits']} | {fb.loc['f129', 'dates']} |
  | F158 | {fb.loc['f158', 'visits']} | {fb.loc['f158', 'dates']} |
  | F184 | {fb.loc['f184', 'visits']} | {fb.loc['f184', 'dates']} |

- Later exposures are not used: {lt['f087'][0]} F087 ({lt['f087'][1][0]}), {lt['f158'][0]} F158 ({lt['f158'][1][0]}) and {lt['prism'][0]} prism ({lt['prism'][1][0]}). When the data were listed (2026-12-10 UTC) they had L2 images and, for F087 and F158, {n_l4x} per-exposure catalogues, but no skycell catalogues or coadds. The prism exposures were later used only for the {'spectra of ' + short(lead['name']) + ', ' + a5['sh'] + ' and ' + a7['sh'] if S10 else 'spectrum of ' + short(lead['name'])} (below).
- The search used the public per-visit skycell catalogues (L4) and coadds (L3) of the 111 skycells processed with romancal 1.2.0: {area:.4f} deg2 with detections in all five bands, holding {n_src:,} sources.
- The other 80 skycells, processed with romancal 1.0.x ({area10:.2f} deg2), measure the same compact sources {min(abs(v) for v in voff.values()):.2f}-{max(abs(v) for v in voff.values()):.2f} mag differently per band. They were set aside before any selection was run.

**Rule, frozen before any candidate was viewed** (PLAN.md; every amendment is dated there).

*Stage 1* works on the catalogues. A source must satisfy all of the following:
- detected in F158 in >= 2 visits on >= 2 dates, and in F129 and F184;
- S/N >= 10 in F129, F158 and F184;
- median F158 half-light radius 0.08-0.17" (the upper bound applies only at F158 < 24);
- constant flux across visits (chi2 p >= 0.001 in F129, F158 and F184);
- F129 - F158 <= 0 and F158 - F184 <= {R['c158_184_max']} (methane absorption);
- F106 - F129 >= {R['c106_129_min']} and F087 - F129 >= {R['c087_129_min']} where F106 or F087 is detected (S/N >= 5). This very red optical slope separates T dwarfs from emission-line galaxies at z ~ 1-2. A missing F087 or F106 detection is settled in stage 2.

The thresholds were set from SpeX T4-T9 library spectra passed through the Roman filter curves, and from published T-subdwarf colours (for F106 - F129). Offsets between these data and the templates were then measured on {n_locus:,} M dwarfs. Those above the pre-declared 0.03 mag were applied (F106 - F129 {OFF['F106-F129']:+.4f}, F158 - F184 {OFF['F158-F184']:+.4f}).

*Stage 2* re-measures every stage-1 source with forced 0.2" aperture photometry. It uses the L3 stamps of the covering visits: all visits in F087, F106, F129 and F184, and the 6 deepest in F158.
- The colour cuts are applied again. F087 and F106 enter as measured values (S/N >= 3) or as 2-sigma limits.
- The F129 visits must agree with each other.
- Without its highest-S/N visit, a source must still have S/N >= 5 in F158 and in F184.
- Five listed vetoes are checked on the stamps: diffraction spikes or bright stars, blends, knots of galaxies, edges or masks, and published PFAC transients.

*Count trail:*
- {n_src:,} five-band sources -> {n_s1} pass stage 1 -> {n_auto} pass the automatic stage 2 -> 26 after the visual veto of 37y68_1154 (a knot of a galaxy) and the blend veto of 42y63_5271.
- Two changes were made after the first stage-2 pass, and both only removed sources:
  - the forced photometry now accepts a visit when the pixels inside the aperture are good. It had rejected 44y68_1184's only F087 visit for masked pixels further out; with F087 measured, 1184 fails the F087 rule;
  - the blend veto, first coded on F158 only, is applied in every band. It caught 5271's F087-only neighbour.

**Expected number.**
- Method: a recall simulation of SpeX T dwarfs through the stage-1 rule, with the measured pass rates of the size and constancy cuts folded in, times the Kirkpatrick et al. 2021 space densities in the Aganze et al. 2022 disk model.
- Expected: {ex[0]:.1f} T4-T9 dwarfs at stage 1. Over scale heights of 119-324 pc and thick-disk fractions of 0-12% the range is {ex[1]:.1f}-{ex[2]:.1f}; with the +-0.25 mag flux-scale uncertainty it is {ex[3]:.1f}-{ex[4]:.1f}.
- Observed: {n_s1}, which passes the pre-declared gate (not above 3x the upper end, nor far below the lower end). This says the count is plausible, not that any object is a T dwarf.

**Galaxies and quasars, the main alternative, tested in reverse.** Rather than showing that typical templates miss the box, we searched for any model that gets in.

The model grids (every model gets the same data-minus-template offsets as the T templates):
- {n_gal:,} galaxy models: redshift 0.05-10, UV slope -3 to +1, 4000 A break 1-3, A_V 0-5, nebular lines up to EW([OIII]) 3000 A rest.
- {n_qso:,} quasar models: power laws with broad lines and IGM absorption.

What gets into the box:
- **Quasars:** {q4} pass all four colour cuts.
- **Galaxies:** {int(g4[0]):,} pass, all at z {g4[1]}-{g4[2]} and all with EW([OIII]) >= {minE} A. At {minE} A they also need a 4000 A break of {gE1[1]}. {mech_txt}
- **Without the F087 cut**, another {int(g3[0]):,} galaxies would pass (z {g3[1]}-{g3[2]}).

Next, each candidate's own four colours were fitted with the same errors, the same 0.05 mag allowance and the same treatment of limits as the T-template fit. The table gives the chi2 difference, galaxy or quasar minus T:

| | Quasars | Any galaxy | Plausible galaxies only |
|---|---|---|---|
| Tier A | smallest +{fl(dqA.min(), 1):.1f} | median {np.median(dgA_any):+.1f}, smallest {dgA_any.min():+.1f} | median {np.median(dgA_pl):+.1f}, smallest {dgA_pl.min():+.1f} |
| Tier B | smallest +{fl(dqB.min(), 1):.1f} | {len(amb_neg)} fit a galaxy at least as well ({tw(amb_neg.name)}); {len(amb_4)} more within 4 ({tw(amb_4.name)}) | median {np.median(dgB_pl):+.1f}, smallest {dgB_pl.min():+.1f} |
| Tier C | | fit as well as T templates | fit as well as T templates |

- "Plausible" excludes galaxies that combine EW([OIII]) >= 1000 A with a 4000 A break > 1.5 or A_V > 1 ({n_phys:,} models remain). This restriction is a judgment.
- Every best-fitting galaxy for tier A needs a 4000 A break of {tA_gal[4]} (the grid edge) with EW([OIII]) {tA_gal[2]}-{tA_gal[3]} A.
- For tier A the best quasars sit at z {qz[0]:.2f}-{qz[1]:.2f}, the classic T-dwarf mimic, and still fail.

**Galaxies do reach the methane colours, and F087 removes them.**
- Of {fr_base} stage-1 sources that pass every other automatic stage-2 test and have F087 pixels, the F087 rule alone removed {fr_rm} ({int(round(100 * fr_rm / fr_base))}%; 95% interval {fr_ci[0]:.0%}-{fr_ci[1]:.0%}).
- {len(resolved_nm)} of those are resolved galaxies that pass the methane cuts: {resolved_txt}.
- At that rate the two tier-C candidates, which have no F087 pixels, carry about {fr_tc:.1f} expected interlopers between them.

**Noise and calibration.**
- Bright sources degraded to stage-1 depth predict that noise alone scatters about {leak_c} compact and {leak_e} extended sources into the stage-1 box. Stage 2 then re-measured every colour independently.
- Tier-A colours sit inside every cut by at least {min(mA[0::2]):.2f} mag:

  | Cut | Smallest tier-A margin |
  |---|---|
  | C1 (F129 - F158) | {mA[0]:.2f} mag ({mA[1]:.1f} sigma) |
  | C2 (F158 - F184) | {mA[2]:.2f} mag ({mA[3]:.1f} sigma) |
  | C3 (F106 - F129) | {mA[4]:.2f} mag ({mA[5]:.1f} sigma) |
  | C4 (F087 - F129) | {mA[6]:.2f} mag ({mA[7]:.1f} sigma) |

  The two romancal versions differ by up to {abs(vcol[vmax]):.2f} mag in a colour ({vmax}), only {mA[4] - abs(vcol[vmax]):.2f} mag less than the smallest tier-A margin, which is in that same colour. Within romancal 1.2.0, overlapping skycells agree to {min(nn.values()):.3f}-{max(nn.values()):.3f} mag per band (vercross2.txt), far below every tier-A margin.
- Tier B is tighter: {c4low_txt} pass the F087 rule by only {c4low_sig}.

**Size.**
- {szc_all[0]} of the 26 have a median F158 half-light radius inside the stellar window (0.115-0.135"). The window was chosen after the size histograms were seen.
- Stage 2 left only compact sources (it removed every stage-1 source with r50 > 0.17"), so the fair comparison is with compact sources (r50 <= 0.17") that pass the same quality cuts at the same F158. P is the exact chance of at least that many in the window, given each candidate's own magnitude bin:

  | Sample | In the window | Expected | P |
  |---|---|---|---|
  | All 26 | {szc_all[0]} | {szc_all[2]} | {fp(ex_c[0])} |
  | Tier A (F158 < 25) | {szc_a[0]} of {szc_a[1]} | {szc_a[2]} | {fp(ex_c[1])} |
  | F158 >= 25 | {szc_b[0]} of {szc_b[1]} | {szc_b[2]} | {fp(ex_c[2])} |

  Against all quality-passing sources, without the r50 restriction, {sz_all[2]} would be expected in the window (P {fp(ex_u[0])}).
- For tier A the test is weaker but still significant: {min(bright) * 100:.1f}-{max(bright) * 100:.1f}% of compact sources sit in the window below F158 = 24.5, but only {f2425 * 100:.1f}% at 24.5-25, where {n2425} of the {nA} lie.
- The faint candidates are far more concentrated in the window than faint compact sources in general. Individually, though, a compact galaxy can still fall in the window at those magnitudes.

**Repeatability and artefacts.**
- Recomputing F129 - F158 and F158 - F184 from the earlier and the later half of each candidate's visits keeps {sh[0]} of {sh[1]} inside both cuts. No early-late difference exceeds 3 sigma in either colour, and the chi2 of the differences is {sh[6]} and {sh[7]} for {sh[8]} dof.
- Every candidate is detected on >= 2 dates in F158 and survives removal of its best visit.
- No candidate lies within 1" of a published PFAC transient.

**Prism spectrum of {short(lead['name'])} (added 2026-12-11).**
- **Data.** Roman WFI slitless prism (about 0.75-1.85 um) L2 calibrated exposures with {short(lead['name'])} on a detector: {sp_prog['1088'][0]} from program 1088 ({sp_prog['1088'][3]}, {sp_texp['1088']:.0f} s each, PA_V3 {sp_pa[0]:.0f} deg) and {sp_prog['1084'][0]} from program 1084 ({sp_prog['1084'][3]}, {sp_texp['1084']:.0f} s each, PA_V3 {sp_pa[2]:.0f} deg). The roll angles differ by {sp_dpa:.0f} deg, so different neighbours' spectra overlap the trace in the two visits. Exposure-quality rules kept {sp_prog['1088'][1]} of the program-1088 exposures ({sp_prog['1088'][2]} s) and all {sp_prog['1084'][1]} of program 1084 ({sp_prog['1084'][2]} s); `spec311_explist.txt` gives the reason for each exposure left out. The rules use only field stars and were added while {short(lead['name'])}'s trace was blinded (PLAN.md S1-S4), but two of them were prompted by problems seen in the first exposure of a dither group (image motion), and those exposures were then dropped.
- **Method** (PLAN.md, "SPECTRA" and amendments S1-S9). The public WCS has no dispersion model, so the trace position, tilt, blue edge and dispersion scale were fitted per detector from field stars. Around {short(lead['name'])} each exposure is modelled as the sum of every catalogued source's spectrum (its five-band SED through the prism throughput), fitted for small shifts, a count-rate scale and a background plane; then the fluxes of neighbours with F129 <= 24 and a significant trace are refitted (non-negative least squares). {short(lead['name'])}'s own trace was masked from every fit, and the pixels of all 26 candidates were blanked until the end. Extraction is profile-weighted on the data minus all other sources; a per-row pedestal and the noise come from 32 blank apertures 12-57 px either side of the trace; exposures are combined per visit.
- **Decision rule, fixed in advance.** Templates: the SpeX prism standards M0-T9, every galaxy model of the grid above that passes the colour cuts, and z = 6.5-7.5 quasars, fitted over 950-1750 nm with a free scale per visit. "T" requires a T standard to fit best in both visits combined and in each visit with predicted S/N >= 5, and to beat every non-T template by delta-chi2 >= 25 after rescaling by the best fit's reduced chi2. A contamination test can still overturn a "T": the synthetic F129 and F158 must be within {float(s9.group(3)):.2f}-{float(s9.group(4)):.2f} of the catalogue in each visit ({s9.group(1)} of {s9.group(2)} faint field sources pass), and the reduced chi2 must be <= {sp_red_max:.1f}.
- **Pre-registration can be checked.** The unblinding script logged the sha256 of PLAN.md ({sp_plan_sha[:16]}...). The attached PLAN.md, cut before its "SPECTRA RESULT" heading (the first {sp_plan_cut:,} bytes), reproduces it, and the scripts that ran match hashes frozen before the run (`spec311_prereg.txt`). The hashes are of the exact bytes, so use the raw files, not a checkout that converts line endings.
- **Controls**, all run before unblinding with every candidate blanked:

  | Control | Result |
  |---|---|
  | Flux scale: {sp_pseudo_n} real compact sources (F129 18-23) on the same exposures, each extracted like {short(lead['name'])}; synthetic F106, F129, F158 vs catalogue | median ratio {min(sp_i):.2f}-{max(sp_i):.2f} per visit and band (n {min(sp_i_n)}-{max(sp_i_n)}; pass window 0.90-1.10) |
  | False positives: the {sp_iv.group(1)} of them with F129 21-23 | {sp_iv_T} called T |
  | Trace alignment: the brighter of them (F129 <= 21), own blue edge and centroid against the fitted geometry | median offset (program {sp_vi[0][0]} / {sp_vi[1][0]}) {sp_vi[0][2]} / {sp_vi[1][2]} rows along, {sp_vi[0][3]} / {sp_vi[1][3]} px across (pass: <= 0.75 and <= 0.5) |
  | SpeX T5 added to the pixels at {short(lead['name'])}'s F129, at 6 nearby blank positions (3 clean, 3 as contaminated as its own trace) | T5 recovered at {len(t5)}/{len(t5)} |
  | The same T5 dimmed to {short(lead['name'])}'s predicted S/N or below (S/N {sp_t5d_snr[2]:.1f}-{sp_t5d_snr[3]:.1f} in program 1088, {sp_t5d_snr[0]:.1f}-{sp_t5d_snr[1]:.1f} in 1084) | T at {sp_t5d[0]}/{sp_t5d[1]} (best {'/'.join(x.replace('.0', '') for x in sp_t5d[4])}, delta-chi2 +{sp_t5d[2]:.0f} to +{sp_t5d[3]:.0f}); with T5 removed from the templates, T at {sp_t5d[6]}/{sp_t5d[1]} (best {'/'.join(x.replace('.0', '') for x in sp_t5d[5])}) |
  | Nulls added to the pixels: SpeX M5, L5, a flat spectrum, nothing ({sp_null_n}), plus L5 dimmed ({sp_l5d[1]}) | {sp_null_T + sp_l5d[0]} called T; the largest null delta-chi2 (non-T minus T) is {sp_null_max:+.1f} |
{s10_evid}{s11_evid}
## Measured

Forced 0.2" aperture photometry (AB; F129 and the colours are forced, F158 is the catalogue mean used for the tiers). Errors are 1 sigma. r50 is the median F158 half-light radius over {r50_nv[0]}-{r50_nv[1]} visits, with its standard error. The last column is the number of program-1088 grism exposures covering the position.

| tier | name | RA | Dec | F129 | F158 | F129-F158 | F158-F184 | F106-F129 | F087-F129 | r50 (") | grism exp. |
|---|---|---|---|---|---|---|---|---|---|---|---|
{meas_rows}

The cutout shows {short(lead['name'])} in the deepest single visit of each band, all five frames on one brightness scale (forced fluxes {flux_txt} nJy). It is faint in F087, brightest in F129 and fainter again in F184: the T-dwarf pattern.

**Prism spectrum of {short(lead['name'])}** (`spec311_roll1088.csv`, `spec311_roll1084.csv`; 950-1750 nm):

| | program 1088 | program 1084 | both visits |
|---|---|---|---|
| best template | SpeX {spsc['1088']['best'].replace('.0', '')} | SpeX {spsc['1084']['best'].replace('.0', '')} | SpeX {spsc['all']['best'].replace('.0', '')} |
| delta-chi2, best non-T ({spsc['all']['bN'].replace('.0', '')}) minus {sp_T} | +{spsc['1088']['dchi']:.0f} | +{spsc['1084']['dchi']:.0f} | +{spsc['all']['dchi']:.0f} |
| reduced chi2 of {sp_T} | {spsc['1088']['red']:.2f} | {spsc['1084']['red']:.2f} | {spsc['all']['red']:.2f} |
| bins | {spsc['1088']['bins']} | {spsc['1084']['bins']} | {spsc['all']['bins']} |
| predicted S/N at 1250 nm (fixed before unblinding) | {sp_snr0['1088'].group(2)} | {sp_snr0['1084'].group(2)} | |
| synthetic / catalogue flux, F106 / F129 / F158 | {sp_flux['1088 f106']:.2f} / {sp_flux['1088 f129']:.2f} / {sp_flux['1088 f158']:.2f} | {sp_flux['1084 f106']:.2f} / {sp_flux['1084 f129']:.2f} / {sp_flux['1084 f158']:.2f} | |
| chi2 of zero flux (blank positions) | {sp_chi0['1088'][0]:.0f} ({sp_blank['1088'][0]}-{sp_blank['1088'][1]}) | {sp_chi0['1084'][0]:.0f} ({sp_blank['1084'][0]}-{sp_blank['1084'][1]}) | |

- Relative to {sp_T} (both visits, rescaled): T5 +{sp_dt['T5.0']:.0f}, T7 +{sp_dt['T7.0']:.0f}, T4 +{sp_dt['T4.0']:.0f}, T8 +{sp_dt['T8.0']:.0f}; the best galaxy +{sp_gal:.0f} and the best quasar +{sp_qso:.0f} (`spec311_types.txt`, computed after unblinding). With {sp_T} removed, the rule still returns {sp_ex.group(1)} (best {sp_ex.group(2).replace('.0', '')}).
- Type: {sp_T} +- 1. The dimmed-T5 control returned {'/'.join(x.replace('.0', '') for x in sp_t5d[5])} once T5 was removed from the templates, so the standards grid alone is good to about one subtype.

![Roman prism spectrum of {short(lead['name'])} with the SpeX {sp_T} standard](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/assets/{ID}/spec311.webp)
{s10_meas}{s11_meas}
## Inferred

Photometric types and distances, assuming single field T dwarfs:
- **Type:** the best of {n_lib} SpeX library spectra ({n_lib - n_lib_sd} field, {n_lib_sd} subdwarf; those with all four colours), fitted over the four colours with a 0.05 mag allowance. The range covers spectra within delta-chi2 2.3.
- **Distance:** from the Dupuy & Liu 2012 MKO J absolute magnitudes (rms 0.39 mag), converted to F129 with synthetic F129 - J colours. The range adds the photometric error and the +-0.25 mag flux-scale uncertainty, as an envelope over the fitted type range.
- **Widened ranges:** where <= 3 library spectra set the type range, the distance range is widened by +-1 subtype.
- **Height above the plane:** Z = d sin b + 27 pc.

The table also gives the chi2 excess of the best plausible galaxy, the best galaxy of any kind and the best quasar over the T-template fit. P(point) is quoted for tier A only; its model was chosen after inspection.

| tier | name | type (range) | chi2 (4 colours) | d (pc) | d range (pc) | Z (pc) | P(point) | galaxy, plausible | galaxy, any | quasar | flags |
|---|---|---|---|---|---|---|---|---|---|---|---|
{inf_rows}

- For {short(lead['name'])} the prism type ({sp_T}) agrees with the photometric type ({lead.best.replace('.0', '')}); its distance is from the photometric type and is unchanged.
{s10_inf}- Tier A spans {typeA}, at {dA[0]:.0f}-{dA[1]:.0f} pc (ranges {dAw[0]:.0f}-{dAw[1]:.0f}) and {ZA[0]:.0f}-{ZA[1]:.0f} pc above the plane.
- At these heights some could belong to the thick disk. Position alone does not decide this, and no population is claimed.
- Low-metallicity T subdwarfs have different colours and absolute magnitudes. The library holds only {n_lib_sd} subdwarf spectra, and without K-band (F213) data subdwarfs cannot be told apart here. Unresolved equal-mass binaries would be up to sqrt(2) farther.
- Distant T dwarfs have been found in HST parallel fields (Aganze et al. 2022, to ~400-800 pc) and in JWST deep fields. Skydex has one from JWST: cosmos2025-665004 ("{cosmos}"). We found no earlier search for T dwarfs in Roman data.

## Confidence

**Computed:**
- the selection and its count trail;
- the expected number;
- noise leakage;
- the galaxy and quasar model search and fits;
- both size nulls;
- the split-half test;
- the colour margins;
- the known-object checks with their positive controls;
- the prism extraction of {short(lead['name'])}, its controls and its classification{s10_comp}.

{sp_judg}
- **Tier A ({nA}):** the strongest.
  - Each has the half-light radius of a point source at magnitudes where the stellar ridge is distinct. P(point) is {A.P_point.min():.2f}-{A.P_point.max():.2f} (lowest {short(pA['name'])}), from a model chosen after inspection.
  - The colours sit well inside the cuts.
  - Quasars and plausible galaxies fit far worse.
- **Tier B ({nB}):** colour selected in all five bands, but size cannot confirm stellarity for any single one.
  - {len(amb_neg)} fit an unrestricted galaxy model at least as well, and {len(amb_4)} more nearly as well.
  - {c4low_txt} pass F087 by only {c4low_sig}.
  - 37y65_2125 and 35y70_1472 fit the T templates poorly (chi2 12.4 and 8.2).
  - 37y67_2686 has faint neighbours.
- **Tier C ({nCt}):** four-band candidates with no F087 pixels. These data cannot separate them from extreme emission-line galaxies at z ~ 1-2.
- **Expected false positives:**
  - about {leak_c + leak_e:.1f} sources scattered into the stage-1 box by noise, before stage 2 re-measured every colour;
  - about {fr_tc:.1f} galaxy interlopers in tier C.
  - The tier-B galaxy-model ambiguity is not converted into a rate.

## Left out

All of these are listed in left_out.csv.
- **The romancal 1.0.x skycells** (80 cells, {area10:.2f} deg2), because of their calibration offset. They were set aside before selection.
- **{len(lo_s2)} stage-1 sources that are not in the final list:**
  - {len(s2_087only)} failed the F087 rule only. These are the near misses (F087 - F129; cut {R['c087_129_min']}): {nearmiss_txt}. {n_nm_lim} of those are non-constraining 2-sigma limits; 44y68_1184 is the source removed by the forced-photometry change above.
  - {len(s2_failed)} failed other stage-2 tests, most of them several at once: colours re-measured outside the box (often F087 - F129 too small), F129 visits that disagree, or a blend ({n_s2_blend} of the {len(s2_failed)}).
  - 37y68_1154 (visual veto: diffuse emission under it in F106/F129) and 42y63_5271 (a neighbour 0.27" away that is bright only in F087).
- **{len(lo_q5)} sources that pass every stage-1 condition except constancy across visits.** {len(lo_q5) - len(q5_compact)} are resolved. {len(q5_compact)} {'is' if len(q5_compact) == 1 else 'are'} compact: {q5c_txt}. These were not added.
- **Not used:**
  - K band (no F213 in PFAC);
  - proper motions: positions were tied to a frame of resolved galaxies, yet the galaxies themselves still show a median drift of {pm_gal[3]} +- {pm_gal[4]} mas/yr along grid y over the 61-day baseline ({pmp[2]} for galaxies matched to the candidates' S/N). The frame's systematics exceed any signal, so the candidates' median motion ({pm_cand[1]}, {pm_cand[3]} mas/yr) is not interpreted;
  - injection of fake T dwarfs into the pixels: recall is modelled at catalogue level;
  - a known T dwarf as a positive control: none lies in the field.
- **For the spectrum of {short(lead['name'])}:**
  - {"the spectra of the other 23 candidates (515 and 764, the next two the plan names, are in the Evidence and Measured sections)" if S10 else "the spectra of the other 25 candidates; the plan extracts 311 first and the others after it, and the next two it names (515 and 764) have not been run"}. Also all grism exposures ({lead.grism_exposures} cover {short(lead['name'])}), which the pilot judged contamination-limited (PLAN.md, "SPECTRA PILOT RESULTS");
  - {sp_prog['1088'][0] - sp_prog['1088'][1]} of the {sp_prog['1088'][0]} program-1088 prism exposures (`spec311_explist.txt`): {sp_drop[0]} flagged SUSPECT by the pipeline, {sp_drop[1]} on two pointings where {short(lead['name'])} lies outside the stars that calibrate the trace model, and {sp_drop[2]} that failed the star-width or star-flux rules;
  - changes made after some control results but before unblinding, each dated in PLAN.md (S6-S9): a bug fix in the tile star check ({short(lead['name'])}'s tiles had no check stars, so it never applied to them), injection positions matched to the trace's contamination, the injection test at its S/N, and the contamination test;
  - not modelled: the outer wings of bright neighbours' point-spread function (they spoiled one field source's spectrum in one visit; the two-visit rule caught it). At blank positions the program-1088 noise is underestimated by up to {sp_c0['1088'][1] / spsc['1088']['bins']:.1f}x in chi2 (zero-flux chi2 up to {sp_c0['1088'][1]} over {spsc['1088']['bins']} bins) (`spec311_inject_summary.csv`);
  - after unblinding, the program-1088 blank-aperture noise changed from {sp_snr0['1088'].group(1)} to {sp_snr['1088'].group(2)} nJy per bin, once the apertures nearest the trace were read for the first time. This is unexplained; that visit's own delta-chi2 is +{spsc['1088']['dchi']:.0f}.
{s10_left}{s11_left}
## Open questions

- **Spectra of the other {(17 if S11 else 23) if S10 else 25} candidates{' (and a better reduction of the six tier-A attempts)' if S11 else ''}.**
  - Program 1088 took {n88['grism']} grism and {n88['prism']} prism exposures ({t88['grism'][2][0]} s each) at this pointing on {d88[0]}. They cover {g88s[0]} of the 26 candidates and all {nA} of tier A; {short(lead['name'])} falls on {lead.grism_exposures} grism exposures ({lead.grism_s:,} s) and {lead.prism_exposures} prism exposures.
  - Program 1084 itself took {lt['prism'][0]} prism exposures of {lt['prism'][2][0]} s on {lt['prism'][1][0]}, at {n_pp} pointings across the field; their L2 calibrated files are public ({n_l2p} detector files). They put {cov[('01084', 'prism')][0]} of the 26 candidates (all {cov[('01084', 'prism')][1]} of tier A) on a detector (`spec_cov.csv`; undispersed position, so not every trace is usable).
  - The trace models and the extraction built for {short(lead['name'])} {'have since been run on ' + a5['sh'] + ' and ' + a7['sh'] + ' (above); ' + ('they have also been run on the other six tier-A candidates, which reached no decision (above). A contamination model that refits extended neighbours, and trace models for the detectors that gave none, could change that' if S11 else 'they could be run on the other ' + str(nA - 3) + ' tier-A candidates') if S10 else 'could be run on the other tier-A candidates'}. A methane spectrum, or emission lines, would confirm or refute each one directly.
{pend_open}- **The {lt['f087'][1][0]} F087 exposures** are {lt['f087'][2][0]} s each, against {f087t.min():.0f}-{f087t.max():.0f} s per skycell in the {d_f087} visit. Scaling the noise of 41y66_311's deepest F087 visit ({n311[0]:.0f} nJy in {n311[1]:.0f} s), one exposure reaches F087 ~{lim1:.1f} (2 sigma). For the tier-C candidates (F129 {tcm[0]:.2f} and {tcm[1]:.2f}) that could reveal a galaxy-like F087 - F129 below {lim1 - tcm[0]:.1f} or {lim1 - tcm[1]:.1f}, but not confirm the T-dwarf colour (>= {R['c087_129_min']}). Whether they cover the tier-C positions has not been computed.
- **Later Roman visits** could give proper motions, once the frame systematics above are solved.
- **The 80 romancal 1.0.x skycells** could be searched with their own calibration.

## Reproduce

Scripts are under `findings/code/{ID}/`. Run them from a working folder with `tools/` (these scripts) and `pf/` (inputs), in this order:
1. **Catalogues:** `inventory.py` (bucket key lists), `exposures.py` (exposure list), `pf_footers.py`, `pf_fetch.py`, `pf_merge.py` (with PF_VERSION=1.2), `pf_calib.py`, `pf_vercross.py`, `pf_vercross2.py`.
2. **Templates:** `pf_templates.py`, `pf_library.py`, `pf_locus.py`.
3. **Stage 1 and controls:** `pf_select.py` (stage 1), `pf_recall.py` (expected number), `pf_contam.py` (noise leakage).
4. **Stage 2:** `pf_stamps.py`, `pf_forced.py`, `pf_stage2.py`, `pf_nbr_any.py`.
5. **Typing and tiers:** `pf_type.py`, `pf_size.py`, `pf_final.py`, `pf_dwide.py`, `pf_r50.py`, `pf_size_null.py`, `pf_leftout.py`.
6. **Checks:** `pf_splithalf.py`, `pf_margins.py`, `pf_contam_sed.py`, `pf_contam_sed_prior.py`, `pf_contam_lines.py`, `pf_f087rate.py`, `pf_pm.py`, `pf_pm_parallax.py`, `pf_known.py`, `pf_known_hits.py`, `pf_known_complete.py`, `pf_ucd.py`, `pf_g1088.py`.
7. **Figures and this page:** `pf_sheet.py`, `pf_montage.py`, `pf_cutout.py`, `pf_entry.py`.
8. **Prism spectrum of {short(lead['name'])}** (PLAN.md "SPECTRA"; frozen hashes in `spec311_SHA256SUMS`): `pf_spec_cov.py` (coverage), `fetch_cal.py` (data, dq and err blocks of the L2 files), pilot `pf_spec_geom.py`, `pf_spec_wave.py`, `pf_spec_edges.py`, `pf_spec_mdwarf.py`, `pf_spec_snr.py`, `pf_spec_noise.py`; then `pf_spec_preflight.py`, `pf_spec_strip.py`, `pf_spec_field.py` (trace models), `pf_spec_width.py` (exposure quality), `pf_spec_fm.py` (forward model per tile), `pf_spec_extract.py`, `pf_spec_classify.py`, `pf_spec_pseudo.py` and `pf_spec_controls.py` (field-source controls), `pf_spec_inject.py` (injections), `pf_spec_unblind.py` (the single unblinding run), and for this page `pf_spec_explist.py`, `pf_spec_prereg.py`, `pf_spec_s9.py`, `pf_spec_types.py`, `pf_spec_plot.py`.
{s10_repro}{s11_repro}
The printed outputs of every check are attached. Inputs not produced by these scripts: `pfac_transients.csv` (positions from three Skydex PFAC transient entries), `stage1_edgefix.csv` (one edge source mapped to its overlapping skycell; PLAN.md), the program-1088 L2 `*_wcs.asdf` files that `pf_g1088.py` reads (from the same bucket; not attached), and the SPLAT filter curves and spectra.

## Corrections

- 2026-12-11: added the Roman prism spectrum of {short(lead['name'])} ({sp_T} +- 1 in each of two visits; Evidence, Measured, Left out). It was extracted under rules fixed and hashed before the spectrum was seen. The claim, the summary rows, the figure, the judgment and the open questions now say so{sp_corr}; the photometric selection and every other number are unchanged. The other 25 candidates' spectra remain unextracted.
{s10_corr}{s11_corr}"""
# ---------- audit correction of 2026-12-14 (S12): earlier records credited, numbers corrected, page shortened ----------
AUD = "pf/audit12"
assert WORD == "measured" and S10 and S11, "build with PF_311_WORDING=measured PF_S10=1 PF_S11=1"
_sep = lambda ra1, de1, ra2, de2: math.hypot((ra1 - ra2) * math.cos(math.radians(de1)), de1 - de2) * 3600
HV = pd.read_csv(f"{AUD}/horava_candidates.csv")                       # Zenodo 10.5281/zenodo.25061490, data/derived/candidates.csv
PMA = pd.read_csv(os.path.join(repo, "findings", "code", "roman-wfi-t-dwarf-candidates", "stageA_all.csv"))
PMF = pd.read_csv(os.path.join(repo, "findings", "code", "roman-wfi-t-dwarf-candidates", "catalog.csv"))
HEN = open(os.path.join(repo, "findings", "code", "roman-pfac-diff-transients-hendrik", "known_checks", "skydex_crossmatch.txt"), encoding="utf-8").read()
hen = [(m_.group(1), float(m_.group(2)), float(m_.group(3))) for m_ in re.finditer(r"^(P\d+)\s+([\d.]+) \+([\d.]+)\s+<30\": \[\(0\.0, 'origin/main', 'findings/code/" + ID + "/catalog.csv'", HEN, re.M)]
S1 = pd.concat([pd.read_csv("pf/stage1.csv"), pd.read_csv("pf/stage1_edgefix.csv")])
pm_rows = []
for r_ in C.itertuples():
    dH = [_sep(r_.ra, r_.dec, a_, b_) for a_, b_ in zip(HV.ra, HV.dec)]; iH = int(np.argmin(dH))
    dA_ = [_sep(r_.ra, r_.dec, a_, b_) for a_, b_ in zip(PMA.ra, PMA.dec)]; iA = int(np.argmin(dA_))
    dF_ = min(_sep(r_.ra, r_.dec, a_, b_) for a_, b_ in zip(PMF.ra, PMF.dec))
    hh = [h_[0] for h_ in hen if _sep(r_.ra, r_.dec, h_[1], h_[2]) < 0.5]
    d1 = [_sep(r_.ra, r_.dec, a_, b_) for a_, b_ in zip(S1.ra, S1.dec)]; i1 = int(np.argmin(d1)); assert d1[i1] < 0.05, (r_.name, d1[i1])
    inH = dH[iH] < 0.5
    pm_rows.append(dict(tier=r_.tier, name=r_.name, ra_deg=round(r_.ra, 6), dec_deg=round(r_.dec, 6),
                        horava_name=HV.name[iH] if inH else "", horava_grade=HV.grade[iH] if inH else "", horava_sep_arcsec=round(dH[iH], 3) if inH else "",
                        horava_spectrum=(HV.spectrum[iH] if inH and isinstance(HV.spectrum[iH], str) else ""),
                        pmcao_stageA_name=PMA.name[iA] if dA_[iA] < 0.5 else "", pmcao_in_final_catalogue=bool(dF_ < 0.5),
                        hendrik_label=";".join(hh), f158_dates=int(S1.nd_f158.iloc[i1])))
PM = pd.DataFrame(pm_rows)
PM.to_csv(os.path.join(codedir, "prior_match.csv"), index=False, lineterminator="\n")
hv_in = PM[PM.horava_name != ""]; hv_out = PM[PM.horava_name == ""]
n_hv, n_pa, n_pf, n_hen = len(hv_in), int((PM.pmcao_stageA_name != "").sum()), int(PM.pmcao_in_final_catalogue.sum()), int((PM.hendrik_label != "").sum())
assert (n_hv, n_pa, n_pf, n_hen, len(HV)) == (19, 17, 0, 6, 24), (n_hv, n_pa, n_pf, n_hen, len(HV))
ours_only = [short(n_) for n_ in hv_out.name]
assert sorted(x.split("_")[1] for x in ours_only) == sorted(["845", "1298", "3769", "4773", "2740", "2136", "3321"]), ours_only
hv_only = len(HV) - n_hv
no_list = hv_out[(hv_out.pmcao_stageA_name == "") & (hv_out.hendrik_label == "")]
n_none = len(no_list); n_out_pm = int((hv_out.pmcao_stageA_name != "").sum())
assert (n_none, n_out_pm) == (4, 3) and set(hv_out[hv_out.hendrik_label != ""].name) <= set(hv_out[hv_out.pmcao_stageA_name != ""].name), (n_none, n_out_pm)
out_t = {t_: int((hv_out.tier == t_).sum()) for t_ in "ABC"}; assert out_t == {"A": 2, "B": 3, "C": 2}, out_t
_outB = C[C.name.isin(hv_out.name) & (C.tier == "B")].dchi2_gal_any.sort_values()          # chi2(best galaxy model) - chi2(T fit)
assert len(_outB) == 3 and _outB.min() > 0 and _outB.max() < 4, _outB
# distances: old (Vega zero point) and corrected (AB)
old311 = C_OLD[C_OLD.name == lead["name"]].iloc[0]
ex_old = [float(x) for x in grab(r"T4-T9: expected passing stage 1 = ([0-9.]+) \(H 119-324 pc, thick 0-12%: ([0-9.]+) - ([0-9.]+); with the flux scale \+-0.25 mag \(A9\): ([0-9.]+) - ([0-9.]+)\)", rf_old, n=0).groups()]
assert ex[0] < ex_old[0] and n_s1 > ex[4], (ex, ex_old)
open(os.path.join(codedir, "ab_fix.txt"), "w", encoding="utf-8", newline="\n").write(open(f"{AUD}/ab_fix.txt", encoding="utf-8").read().replace("\r\n", "\n"))
assert abs(KD - grab(r"distance factor = ([\d.]+)", open(f"{AUD}/ab_fix.txt", encoding="utf-8").read())) < 1e-4
# our own proper motions (pf_pm.py, pf_pm_parallax.py)
pmt, pmp = txt("pm.txt"), txt("pm_parallax.txt")
_pm311 = grab(r"^\s*%s\s+A\s+\d+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+\S+\s+\S+\s+\S+\s+\d+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)" % lead["name"], pmt, n=0)
pm311, pm311_null = float(_pm311.group(1)), float(_pm311.group(2))
gal_all = grab(r"^  galaxy\s+n=\s*\d+\s+mux\s+\S+ \+-\s+\S+\s+muy\s+\+([\d.]+) \+-", pmt)
gal_snr = grab(r"^  galaxy\s+n=\s*\d+\s+mux\s+\S+\s+muy\s+\+([\d.]+)\s*$", pmp)
pm_days = grab(r"^\s*%s\s+A\s+\d+\s+([\d.]+)" % lead["name"], pmt)
# prism limits of the two new types
assert a7["nexp"]["1088"] == 1 and a7["snr_un"]["1088"] < 5 <= float(a7["cfg"]["snr"]["1088"]), (a7["nexp"], a7["snr_un"], a7["cfg"]["snr"])
f7 = [v for k, v in a7["flux"].items() if k.startswith("1088")]
assert a5["sc"]["1084"]["red"] > a5["red_max"] >= a5["sc"]["all"]["red"]
vis = lambda x: "/".join(x["sc"][r_]["bT"].replace(".0", "") for r_ in ("1088", "1084"))
# re-query of 2026-12-14 (SIMBAD TAP upload cone and VizieR cones; outputs of the audit, the 26 positions read from catalog.csv)
_sb = json.load(open(f"{AUD}/requery_simbad_all.json", encoding="utf-8")); _vz = json.load(open(f"{AUD}/requery_vizier.json", encoding="utf-8"))
assert _sb["control_ok"] and _sb["hits_within_finding_radius"]["tdwarf"] == [] and set(_vz["targets"]) == set(C.name)
assert all(v["answered"] and v["hits"] == [] for v in _vz["targets"].values())
_sb30 = [r_ for r_ in _sb["rows_within_30arcsec"] if r_["id"].startswith("tdwarf:")]
vz_ok = sorted(k for k, v in _vz["tables"].items() if v["checked"]); vz_no = sorted(k for k, v in _vz["tables"].items() if not v["checked"])
assert "I/355/gaiadr3" in vz_ok and "II/365/catwise" in vz_no and len(_sb30) == 1
rq = dict(date="2026-12-14",
          simbad=dict(method="TAP upload cone of 30 arcsec around each of the 26 positions of catalog.csv, plus a control position (Vega, read from SIMBAD)",
                      control_returned_itself=_sb["control_ok"], match_radius_arcsec=3.0, matches_within_3_arcsec=[], objects_within_30_arcsec=_sb30),
          vizier=dict(method="cone of %g arcsec around each position in every table below; a table counts as checked only if a control cone at one of its own rows returned that row" % _vz["radius_arcsec"],
                      tables_checked=vz_ok, tables_not_checked_no_control=vz_no, tables=_vz["tables"], targets=_vz["targets"]))
json.dump(rq, open(os.path.join(codedir, "requery_2026-12-14.json"), "w", encoding="utf-8", newline="\n"), indent=1)
_rqs = json.dumps(rq); assert not re.search(r"(?i)[a-z]:[\\/]|/users/|/home/|@", _rqs)
hrow = lambda n_: PM[PM.name.str.endswith(n_)].iloc[0]
h311, h515, h764 = hrow("_311"), hrow("_515"), hrow("_764")
assert h311.horava_name == "Roman J173245.6+730444" and h311.horava_grade == "A" and "T-dwarf" in h311.horava_spectrum
assert h515.horava_spectrum == "" and "contaminated" in h764.horava_spectrum
hv311 = HV[HV.name == h311.horava_name].iloc[0]
hv229 = HV[HV.name == "Roman J173353.8+725707"].iloc[0]
assert abs(lead.d_pc / float(hv311.d_pc_T6) - 1) < 0.05, (lead.d_pc, hv311.d_pc_T6)          # cross-check against Horava's distance for the same object and type
assert "40y64_229" in q5c_txt, q5c_txt
min_dates = int(PM.f158_dates.min()); assert min_dates >= 3
q5pt = grab(r"point-source locus \(r50 0\.10-0\.15, F158 < 24\): n=(\d+), Q5 pass ([\d.]+)", txt("select.txt"), str, 0)
q5c = open(f"{AUD}/q5_compact.txt", encoding="utf-8").read()                       # written by pf/audit12/q5_compact.py
q5b = {int(a_): float(b_) for a_, b_ in re.findall(r"^compact F158 (\d+)-\d+: n=\d+, removed by Q5 ([\d.]+)", q5c, re.M)}
assert re.search(r"compact F158 < 24: n=%s, Q5 pass %s" % (q5pt.group(1), q5pt.group(2)), q5c), "q5_compact.py does not reproduce select.txt"
_s229 = pd.read_parquet("pf/sources.parquet", columns=["cell", "sid", "ra", "dec"]); _s229 = _s229[(_s229.cell == "261p72x40y64") & (_s229.sid == 229)].iloc[0]
assert _sep(_s229.ra, _s229.dec, hv229.ra, hv229.dec) < 0.5, "40y64_229 is not Horava's J173353.8+725707"
_inj = [IJ] + [pd.read_csv(os.path.join(codedir, f_)) for f_ in ("spec_s10_515_inject_summary.csv", "spec_s10_764_inject_summary.csv", "spec_s11_845_inject_summary.csv")]
assert all((x_[x_.kind == "T5"].decision == "T").all() and len(x_[x_.kind == "T5"]) == 6 and not (x_[x_.kind != "T5"].decision == "T").any() for x_ in _inj)
blank88 = max((int(v.split("/")[0]) / int(v.split("/")[1]), int(v.split("/")[0]), int(v.split("/")[1]))
              for x in IJ[IJ.kind == "blank"].chi2_zero for k, v in (y.split(":") for y in x.split(";")) if k == "1088")
assert blank88[1] == sp_blank["1088"][1]
assert sp_drop[0] == 1 and sum(sp_drop) == sp_prog["1088"][0] - sp_prog["1088"][1], sp_drop
d845 = sc8["1088"]["dchi"]
plan = txt("PLAN.md")
assert "remains a CANDIDATE until a spectrum with\nindependent data (or proper motion) confirms it" in plan.replace("\r\n", "\n") and 'WORDING CORRECTION to the CAVEATS above: "remains a CANDIDATE until a spectrum ... confirms it" is withdrawn' in plan
assert plan.index("remains a CANDIDATE until a spectrum with") < plan.index("WORDING CORRECTION to the CAVEATS above")

claim12 = (f"Independent recovery, with additions: a colour selection frozen before any candidate was viewed gives 26 photometric T-dwarf candidates in the "
           f"Roman PFAC deep field. M. Horava (Zenodo 10.5281/zenodo.25061490, 2026-12-10) first reported the brightest, "
           f"{short(lead['name'])}, as a T dwarf and first listed {n_hv} of the 26; our prism reduction independently gives {sp_T}. "
           f"New here: prism types {a5['T']} and {a7['T']} for {a5['sh']} and {a7['sh']} (one reduction each); {len(ours_only)} candidates not in his list "
           f"({out_t['A']} tier A, {out_t['B']} B, {out_t['C']} C; photometry only).")
sdesc12 = f"26 T-dwarf candidates in Roman's PFAC field: {n_hv} already in M. Horava's list; 2 new prism types, {len(ours_only)} not in his list"
assert len(sdesc12) <= 120 and len(claim12.split()) <= 80, (len(sdesc12), len(claim12.split()))
head, _old_body = md.split("\n---\n\n## Evidence", 1)


def hsub(pat, new, count=1):
    global head
    head, n_ = re.subn(pat, lambda m_: new, head, flags=re.M)
    assert n_ == count, (pat, n_)


hsub(r"^short_description: .*$", f'short_description: "{sdesc12}"')
hsub(r"^claim: .*$", f'claim: "{claim12}"')
hsub(r"^claim_type: new discovery$", "claim_type: independent recovery")
hsub(r"^  - label: lead candidate\n    value: .*$", f"  - label: brightest\n    value: \"{short(lead['name'])}: {sp_T} prism type, ~{lead.d_pc:.0f} pc; first reported by M. Horava\"")
assert f"range {lead.d_lo_wide:.0f}-{lead.d_hi_wide:.0f} pc" in head, "summary row range is not the corrected one"
hsub(r"^(  - label: spectra\n    value: .*\n    dim: ).*$",
     f"  - label: spectra\n    value: \"{short(lead['name'])} {sp_T}, {a5['sh']} {a5['T']}, {a7['sh']} {a7['T']} (+- 1)\"\n"
     f"    dim: \"Roman prism, 2 visits each, one reduction; a T standard best in each visit, delta-chi2 >= {fl(min(sp_min_roll, s10_min)):.0f} vs every non-T template; 6 more tier A attempted, no decision; 17 not attempted\"\n"
     f"  - label: other records\n    value: \"{n_hv} of 26 in M. Horava's list (2026-12-10)\"\n"
     f"    dim: \"Zenodo 10.5281/zenodo.25061490, earlier than this entry; {n_pa} of 26 in @pmcao's later stage-A list (2026-12-12), none in its final catalogue; {len(ours_only)} not in Horava's list ({n_none} in no list)\"")
hsub(r"^  - label: expected count\n    value: .*\n    dim: .*$",
     f"  - label: expected count\n    value: \"{n_s1} at stage 1 vs {ex[0]:.1f} expected\"\n"
     f"    dim: \"T4-T9, range {ex[3]:.1f}-{ex[4]:.1f}: above the range (T9 not modelled); 17 of the 43 were removed at stage 2, and the 26 kept lie inside it\"")
hsub(r"^  export_pill: .*$", f"  export_pill: \"Roman PFAC deep field · 26 T-dwarf candidates · {n_hv} also in an earlier list · prism types {sp_T}, {a5['T']}, {a7['T']}\"")
hsub(r"^  date: \"2026-12-11\"$", '  date: "2026-12-14"')
hsub(r"^(  found_by: \"Claude \(Anthropic\), in a Claude Code session directed by @lbillings-pixel)\"$",
     f"  found_by: \"Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel. {short(lead['name'])} was first reported, and {n_hv} of the 26 first listed, by M. Horava (Zenodo 10.5281/zenodo.25061490)\"")
hsub(r"^    - \"Literature and Skydex \(arXiv abstract searches.*$",
     f"    - \"Zenodo (searched 2026-12-14; not searched before the first posting): record 10.5281/zenodo.25061490 by M. Horava, created 2026-12-10 16:35 UTC, about 12 h before this entry was merged, reports {short(lead['name'])} as the T dwarf Roman J173245.6+730444 (about T6; prism and grism spectra; proper motion) and lists 23 further candidates. {n_hv} of our 26 are in its 24 rows (prior_match.csv)\"\n"
     f"    - \"Skydex (2026-12-14): roman-wfi-t-dwarf-candidates (@pmcao, 2026-12-12) has {n_pa} of the 26 in its catalogue-level stage-A list and none in its final catalogue; roman-pfac-diff-transients-hendrik (@Ginandstocks) lists {n_hen} of the 26 under 'P' labels in its cross-match file\"\n"
     f"    - \"Literature (arXiv abstract searches, 2026-12-10/11): arXiv:2612.08216 gives synthetic Roman colours of brown dwarfs; arXiv:2611.31352 simulates quasar selection with the Roman grism, including separation from M/L/T dwarfs, and names no PFAC object\"")
hsub(r"^  result: \"No catalogue checked lists any of the 26\..*$",
     f"  result: \"SIMBAD, Gaia, CatWISE and the ultracool-dwarf catalogues list none of the 26 (expected at these magnitudes). SIMBAD (3 arcsec) and {len(vz_ok)} VizieR tables (5 arcsec; Gaia DR3 and ultracool-dwarf catalogues, each with a control) were queried again on 2026-12-14: no match (requery_2026-12-14.json); CatWISE was not re-queried. One earlier record does list them: M. Horava's Zenodo record has {n_hv}, including the brightest. {len(ours_only)} are not in Horava's list; {n_out_pm} of those are in @pmcao's later stage-A list; {n_none} are in no list we found.{pend_result}\"")
assert "confirmed" not in sdesc12 + head.split("summary_rows:")[1].split("viewer_data:")[0], "front matter still says confirmed"

tab12 = "\n".join(
    f"| {r_.tier} | {short(r_.name)} | {r_.m_f129:.2f} | {r_.best.replace('.0', '')} | {r_.d_pc:.0f} | "
    f"{PM.horava_grade[i_] if PM.horava_name[i_] else 'no'} | {'yes' if PM.pmcao_stageA_name[i_] else 'no'} |" for i_, r_ in enumerate(C.itertuples()) if r_.tier == "A")
body12 = f"""
## Summary

A colour selection in Roman's PFAC deep field (program 1084, {area:.2f} deg2), frozen before any candidate was viewed, gives **26 photometric T-dwarf candidates** (tiers A {nA}, B {nB}, C {nCt}).

**This is not the first report.** M. Horava's Zenodo record [10.5281/zenodo.25061490](https://doi.org/10.5281/zenodo.25061490) (2026-12-10 16:35 UTC, about 12 h before this entry was merged) reports the brightest ({short(lead['name'])} = Roman J173245.6+730444) as a T dwarf of about T6, with prism and grism spectra and a proper motion. Its list of 24 holds {n_hv} of our 26. We did not search Zenodo before posting.

**What is ours:**
- an independent recovery of those {n_hv}, and an independent prism reduction of {short(lead['name'])} that also gives {sp_T};
- prism types for {a5['sh']} ({a5['T']}) and {a7['sh']} ({a7['T']}). Horava's table lists no spectrum for the first and calls the second "partly T-like, contaminated by overlapping traces";
- {len(ours_only)} candidates not in his list ({out_t['A']} tier A, {out_t['B']} B, {out_t['C']} C; photometry only): {", ".join(ours_only)}. {n_out_pm} of them ({andjoin([short(n_).split("_")[1] for n_ in hv_out[hv_out.pmcao_stageA_name != ""].name])}) are in @pmcao's later stage-A list; {n_none} are in no list we found.

@pmcao's later `roman-wfi-t-dwarf-candidates` (2026-12-12) has {n_pa} of the 26 in its stage-A list and none in its final catalogue (`prior_match.csv`).

## Evidence

- **Selection** (PLAN.md): methane colours and a red optical slope. {n_src:,} five-band sources, {n_s1} pass the catalogue cuts, {n_auto} pass forced photometry, 26 remain after two vetoes.
- **Expected number:** {ex[0]:.1f} T4-T9 dwarfs at stage 1 (range {ex[3]:.1f}-{ex[4]:.1f}; `recall_folded_ab.txt`). {n_s1} sources pass stage 1, above that range. The expectation stops at stage 1 and does not cover the 26 kept.
- **Galaxies and quasars:** against {n_phys:,} plausible galaxy and {n_qso:,} quasar models, every tier-A candidate fits a T template better, by chi2 >= {fl(dgA_pl.min()):.0f} and >= {fl(dqA.min()):.0f}. "Plausible" is a judgment. {len(amb_neg)} of tier B fit some galaxy model at least as well, and tier C (no F087 data) cannot be separated from emission-line galaxies.
- **Size:** {szc_all[0]} of 26 have a half-light radius in the stellar window (0.115-0.135"), against {szc_all[2]} expected for compact sources of the same brightness (P {fp(ex_c[0])}). The window was chosen after inspection.
- **Prism spectra** (rules and code hashed before each spectrum was seen; two visits each):
  - {short(lead['name'])}: SpeX {sp_T} fits best in each visit; every non-T template is worse by delta-chi2 >= {fl(sp_min_roll):.0f}.
  - {a5['sh']} and {a7['sh']}: best standards {a5['T']} and {a7['T']}; every non-T template worse by >= {fl(s10_min):.0f} in each visit.
  - {st3['845']['sh']}: a T template fits best (delta-chi2 +{d845:.1f} and +{sc8['1084']['dchi']:.0f}), but one visit fails the contamination test, so the rule returns "{s11_final}". The other five tier-A attempts fall below the S/N or trace checks.
  - Controls before each of the four unblindings: 6 of 6 injected T5 spectra returned T; no injected M5, L5, flat or empty spectrum did (`*_inject_summary.csv`).

## Measured

Types and distances are photometric (SpeX library fits; Dupuy & Liu 2012 M_J moved to AB by +{AB_VEGA_J} mag, `ab_fix.py`). {short(lead['name'])}: {lead.d_pc:.0f} pc (range {lead.d_lo_wide:.0f}-{lead.d_hi_wide:.0f}); Horava gives {float(hv311.d_pc_T6):.0f} ({hv311.d_pc_T5_T7}). Tier A is shown; all 26 are in `catalog.csv`.

| tier | name | F129 | type | d (pc) | Horava grade | @pmcao stage A |
|---|---|---|---|---|---|---|
{tab12}

Prism types: {short(lead['name'])} {sp_T}, {a5['sh']} {a5['T']}, {a7['sh']} {a7['T']}, each +- 1 subtype.

## Confidence

- **{short(lead['name'])} is a T dwarf:** two independent reductions agree, and Horava adds a grism spectrum and a proper motion ({float(hv311.app_pm):.0f} mas/yr at {float(hv311.app_sigma):.1f} sigma as measured; {float(hv311.pm_plx_T6):.0f} mas/yr at {float(hv311.pm_plx_sigma):.1f} sigma after his parallax correction).
- **{a5['sh']} and {a7['sh']}:** each rests on our one reduction of one dataset. Earlier versions of this page called all three "spectroscopically confirmed". Our note on the first result said the object "remains a CANDIDATE until a spectrum with independent data (or proper motion) confirms it"; a later note withdrew that sentence. Both were written after the spectrum was seen (PLAN.md). We now use "confirmed" only for {short(lead['name'])}, because of the independent record.
- **The other {nA - 3} of tier A** rest on photometry and size; **tier B** on colours only; **tier C** is weak.
- **Our own proper-motion attempt was unusable.** Over {pm_days:.0f} days {short(lead['name'])} moves {pm311:.0f} mas/yr in our frames, but {pm311_null:.0%} of null draws move more, and resolved galaxies drift {gal_snr:.0f}-{gal_all:.0f} mas/yr (`pm.txt`, `pm_parallax.txt`). We measured no parallax.
- **The {len(ours_only)} not in Horava's list** have no usable spectrum ({st3['845']['sh']}'s is inconclusive). For the {out_t['B']} in tier B the best galaxy model is within chi2 {_outB.iloc[0]:.1f}, {_outB.iloc[1]:.1f} and {_outB.iloc[2]:.1f} of the T fit; the {out_t['C']} in tier C have no F087 data.

## Left out and limits

- **The constancy cut removes real point sources:** {q5b[23]:.0%} of point-like sources (half-light radius 0.10-0.15") at F158 23-24, {q5b[22]:.0%} at 22-23 and {q5b[21]:.0%} at 21-22 (`q5_compact.txt`). 40y64_229, which is Horava's Roman J173353.8+725707 (grade B, "{hv229.spectrum}"), fails only that cut and is not in our 26 (`left_out.csv`). {hv_only} of Horava's 24 are not in our list.
- **Latent images** were not tested. Every candidate is detected in F158 on at least {min_dates} dates.
- **Spectral templates** (SpeX via SPLAT; the galaxy and quasar grids) are not attached, so `verify.py` checks the template fits only against the saved logs.
- **Prism of {a7['sh']} and {a5['sh']}:** {a7['sh']}'s program-1088 visit is one 190 s exposure with measured S/N {a7['snr_un']['1088']:.1f} at 1250 nm, below the rule's 5 (the rule used the predicted {a7['cfg']['snr']['1088']}); its synthetic-to-catalogue flux ratios are {min(f7):.2f}-{max(f7):.2f}. {a5['sh']}'s program-1084 fit has reduced chi2 {a5['sc']['1084']['red']:.2f} ({a5['sc']['all']['red']:.2f} combined; limit {a5['red_max']:.1f}). Best standards per visit: {vis(a5)} and {vis(a7)}.
- **Prism of {short(lead['name'])}:** {sum(sp_drop)} of {sp_prog['1088'][0]} program-1088 exposures were not used ({sp_drop[0]} flagged SUSPECT by the pipeline, {sp_drop[1]} outside the stars that calibrate the trace, {sp_drop[2]} failing the star-width or star-flux rules). At blank positions that visit's noise is underestimated by up to {blank88[0]:.1f}x in chi2 ({blank88[1]} over {blank88[2]} bins).
- 80 skycells processed with romancal 1.0.x ({area10:.2f} deg2) were set aside before selection. No K band; no injection of fake T dwarfs into the pixels.
- `roman-pfac-diff-transients-hendrik` (@Ginandstocks) lists {n_hen} of the 26 under "P" labels in its cross-match file. We do not know what the labels mean.

## Reproduce

`pf_entry.py` builds this page from the pipeline tables. Run order: the scripts in the order listed under `reproduce.files`; then `ab_fix.py pf/templates.csv pf/audit12/templates_ab.csv`, `pf_recall.py` again with `templates_ab.csv` in place of `templates.csv` (output `recall_folded_ab.txt`), and `pf_entry.py` last. The pipeline tables are not attached. `verify.py <this folder> <entry .md>` (standard library only) checks the page against the attached files.

## Corrections

- 2026-12-11 (three updates): prism spectrum of {short(lead['name'])}; prism spectra of {a5['sh']} and {a7['sh']}; attempts on the other six tier-A candidates.
- 2026-12-14, after an audit with an independent reviewer:
  - **Priority.** M. Horava's Zenodo record predates this entry and is now credited. The claim and claim type change from "new discovery" to an independent recovery with additions.
  - **"Confirmed"** is withdrawn for {a5['sh']} and {a7['sh']} (see Confidence).
  - **Numbers.** Program-1088 exposures flagged SUSPECT: 0 -> {sp_drop[0]}. Blank-position noise: "3.4x over 57 bins" -> {blank88[0]:.1f}x over {blank88[2]}. {st3['845']['sh']} program-1088 delta-chi2: +144 -> +{d845:.1f}.
  - **Clock times in PLAN.md are unreliable.** The commit that published the first spectrum is stamped 2026-12-11 07:46 UTC, but the plan dates that result "~14:10 UTC". PLAN.md is left unchanged because its prefixes are hashed; their order is unaffected.
  - **Distances were too large by a factor {1 / KD:.2f}.** The absolute magnitudes were on the Vega zero point of MKO J, the photometry is AB, and the {AB_VEGA_J} mag between them (Hewett et al. 2006) was missing. {short(lead['name'])}: {old311.d_pc:.0f} -> {lead.d_pc:.0f} pc (range {old311.d_lo_wide:.0f}-{old311.d_hi_wide:.0f} -> {lead.d_lo_wide:.0f}-{lead.d_hi_wide:.0f}). Expected T4-T9 at stage 1: {ex_old[0]:.1f} ({ex_old[3]:.1f}-{ex_old[4]:.1f}) -> {ex[0]:.1f} ({ex[3]:.1f}-{ex[4]:.1f}), so the {n_s1} found are now above the range. Selection and types use colours only and are unchanged. PLAN.md, STEELMAN.md, `pf_templates.py` and `recall_folded.txt` keep the old values.
  - **Added:** the limits above, `verify.py`, the audit files, and Horava's table (`horava_candidates.csv`: his work, see `horava_ATTRIBUTION.txt`). The text was cut from about 8,750 words to about {{WORDS}}; the earlier text is in the page history.
"""
n_words = len(body12.split())
body12 = body12.replace("{WORDS}", f"{round(n_words, -1):,}")
md = head + "\n---\n" + body12
assert "spectroscopically confirmed" not in md.replace('called all three "spectroscopically confirmed"', "")
print(f"S12: body {n_words} words, claim {len(claim12.split())} words; Horava {n_hv}/26 (his only {hv_only}); pmcao stage A {n_pa}, final {n_pf}; Hendrik P labels {n_hen}; "
      f"min F158 dates {min_dates}; blank 1088 {blank88}; SUSPECT {sp_drop}; 845 dchi 1088 {d845}")

# ---------- attachments ----------
scripts = ["inventory.py", "exposures.py", "pf_footers.py", "pf_fetch.py", "pf_merge.py", "pf_calib.py", "pf_vercross.py", "pf_vercross2.py", "pf_templates.py",
           "pf_library.py", "pf_locus.py", "pf_select.py", "pf_recall.py", "pf_contam.py", "pf_stamps.py", "pf_forced.py", "pf_stage2.py",
           "pf_nbr_any.py", "pf_type.py", "pf_size.py", "pf_final.py", "pf_dwide.py", "pf_r50.py", "pf_size_null.py", "pf_leftout.py", "pf_splithalf.py",
           "pf_margins.py", "pf_contam_sed.py", "pf_contam_sed_prior.py", "pf_contam_lines.py", "pf_f087rate.py", "pf_pm.py", "pf_pm_parallax.py", "pf_known.py",
           "pf_known_hits.py", "pf_known_complete.py", "pf_ucd.py", "pf_g1088.py", "pf_sheet.py", "pf_montage.py", "pf_cutout.py", "pf_entry.py"]
outputs = ["stage1_edgefix.csv", "pfac_transients.csv", "size.txt", "contam_lines.txt", "select.txt", "recall_folded.txt", "contam.txt", "locus_primary.txt", "vercross.txt", "vercross2.txt", "size_null.txt", "r50_cand.csv",
           "splithalf.txt", "margins.txt", "contam_sed.txt", "contam_sed_fit.csv", "contam_sed_prior.txt", "f087rate.txt", "known_fast.txt",
           "known_ctl.txt"] + RUNS + ["known_hits.txt", "known_complete.txt", "g1088_coverage.txt", "pm.txt", "pm_parallax.txt", "nbr_any.txt", "leftout_q5.txt",
           "stage2.csv", "stage2_visual.csv", "forced4_bands.csv", "cutout_311.txt"] + (["ucd.txt"] if ucd_done else [])
NOTES = {"size.txt": "# NOTE (2026-12-11): the '0.9 expected' below compared the survivors with ALL sources and is withdrawn (PLAN.md); "
                     "size_null.txt has the comparisons used on the page. The P_point column is the tier-A P(point) quoted there.\n",
         "known.txt": "# NOTE (2026-12-11): for 9 positions the 'VizieR ... none' lines below were replies saying the database was unreachable; "
                      "the version of pf_known.py that wrote this file logged them as 'none' (the attached pf_known.py detects such replies). "
                      "known_hits.txt re-derives the VizieR result from the raw replies.\n"}
PRIV = re.compile(r"[A-Za-z]:[\\/]|/Users/|/home/|AppData|Warning:")  # output lines dropped (uv warnings, local paths)
# leak check on everything written; built from pieces so that this file does not match itself
LEAK = re.compile("(?i)" + "|".join([r"[a-z]:[\\/]+users[\\/]", r"/Users/[A-Za-z]", r"/home/[a-z]", "app" + r"data[\\/]", "lbill" + "ings@", "g" + "mail"]))
files, dropped = "", []
for s in scripts:
    assert not LEAK.search(src(s)), f"local path or personal detail in {s}"
    shutil.copy(os.path.join("tools", s), os.path.join(codedir, s))
    files += f"    - path: findings/code/{ID}/{s}\n      label: \"Script: {s}\"\n"
for a, b in (("pf/PLAN.md", "PLAN.md"), ("pf/steelman_2026-12-11.md", "STEELMAN.md")):
    assert not LEAK.search(open(a, encoding="utf-8").read()), a
    shutil.copy(a, os.path.join(codedir, b))
for f in outputs:
    keep, skip = [], False
    for l in open(os.path.join(P, f), encoding="utf-8", errors="replace").read().splitlines():
        if skip and l.startswith("  "):
            dropped.append(f"{f}: {l[:100]}"); skip = False; continue
        skip = False
        if PRIV.search(l):
            dropped.append(f"{f}: {l[:100]}"); skip = True; continue
        keep.append(l)
    body = NOTES.get(f, "") + "\n".join(keep) + "\n"
    assert not LEAK.search(body), f
    open(os.path.join(codedir, f), "w", encoding="utf-8").write(body)
    files += f"    - path: findings/code/{ID}/{f}\n      label: \"Output: {f}\"\n"
# spectrum of 41y66_311: scripts and outputs copied VERBATIM (the unblinding log's sha256 is quoted in spec311_prereg.txt), so a
# private-looking line stops the build instead of being filtered out
spec_out ={"spec311_unblind_log.txt": "spec311/unblind_log.txt", "spec311_unblind_dryrun_log.txt": "spec311/unblind_dryrun_log.txt",
            "spec311_result.json": "spec311/unblind/result.json", "spec311_roll1088.csv": "spec311/unblind/spec311_roll1088.csv",
            "spec311_roll1084.csv": "spec311/unblind/spec311_roll1084.csv", "spec311_snr.txt": "spec311/snr311.txt", "spec311_explist.txt": "spec311/explist.txt",
            "spec311_prereg.txt": "spec311/prereg.txt", "spec311_types.txt": "spec311/types311.txt", "spec311_s9_limits.txt": "spec311/s9_limits.txt",
            "spec311_ctrl.txt": "spec311/ctrl.txt", "spec311_ctrl_synth.csv": "spec311/ctrl_synth.csv", "spec311_ctrl_classify.csv": "spec311/ctrl_classify.csv",
            "spec311_ctrl_selfcheck.csv": "spec311/ctrl_selfcheck.csv", "spec311_ctrl_ripple.csv": "spec311/ctrl_ripple.csv", "spec311_pseudo.csv": "spec311/pseudo.csv",
            "spec311_inject_summary.csv": "spec311/inject/summary.csv", "spec311_inject_summary_dim.csv": "spec311/inject/summary_dim.csv",
            "spec311_inject_positions.csv": "spec311/inject/positions.csv", "spec311_specs8.txt": "spec311/specs8.txt", "spec311_preflight.txt": "spec311/preflight2.txt",
            "spec311_strip.txt": "spec311/strip.txt", "spec311_SHA256SUMS.txt": "spec311/frozen_code/SHA256SUMS", "spec_cov.csv": "spec_cov.csv"}
for f in sorted(glob.glob(os.path.join(SP, "fm_p*_field_model.json")) + glob.glob(os.path.join(SP, "fm_p*_widths.csv"))):
    spec_out["spec311_" + os.path.basename(f)] = os.path.relpath(f, P).replace("\\", "/")
for s in spec_scripts:
    body = open(os.path.join(SP, "frozen_code", s) if os.path.exists(os.path.join(SP, "frozen_code", s)) else os.path.join("tools", s), encoding="utf-8").read()
    assert not LEAK.search(body) and not re.search(r"(?<![A-Za-z])[A-Za-z]:[\\/]|/Users/|/home/|AppData", body), f"local path or personal detail in {s}"
    shutil.copy(src311(s), os.path.join(codedir, s))
    files += f"    - path: findings/code/{ID}/{s}\n      label: \"Script (spectrum): {s}\"\n"
for b, a in spec_out.items():
    raw = open(os.path.join(P, a), "rb").read()
    t = raw.decode("utf-8")
    assert not LEAK.search(t) and not re.search(r"(?<![A-Za-z])[A-Za-z]:[\\/]|/Users/|/home/|AppData", t), f"local path or personal detail in {a}"
    assert len(raw) <= 500 * 1024, (a, len(raw))
    open(os.path.join(codedir, b), "wb").write(raw)
    files += f"    - path: findings/code/{ID}/{b}\n      label: \"Output (spectrum): {b}\"\n"
if S10:  # S10 attachments: frozen S10 scripts under s10_ names, page scripts, outputs verbatim (hashes are of the exact bytes)
    PATHY = re.compile(r"(?<![A-Za-z])[A-Za-z]:[\\/]|/Users/|/home/|AppData")
    b = open("pf/spec2/post/pf_entry_s10.py", encoding="utf-8").read()
    assert not LEAK.search(b)  # (PATHY would match its own pattern here; LEAK is built from pieces)
    shutil.copy("pf/spec2/post/pf_entry_s10.py", os.path.join(codedir, "pf_entry.py"))  # the builder of this version of the page
    assert all(f in spec_scripts and open(os.path.join(codedir, f), "rb").read() == open(f"{S2}/frozen_code/{f}", "rb").read() for f in S10_SAMEL), S10_SAMEL
    s10_scripts = {f"s10_{f}": f"{S2}/frozen_code/{f}" for f in sorted(os.listdir(f"{S2}/frozen_code")) if f.endswith(".py") and f not in S10_SAMEL}
    s10_scripts.update({"s10_types2.py": f"{S2}/post/types2.py", "s10_plot2.py": f"{S2}/post/plot2.py", "s10_prereg2.py": f"{S2}/post/prereg2.py", "s10_s9check.py": f"{S2}/s9check.py", "s10_explist2.py": f"{S2}/post/explist2.py"})
    s10_out = {"spec_s10_SHA256SUMS.txt": f"{S2}/frozen_code/SHA256SUMS", "spec_s10_prereg.txt": f"{S2}/post/prereg_s10.txt",
               "spec_s10_regression311.txt": f"{S2}/regression2.txt", "spec_s10_fluxrule.txt": f"{S2}/fluxrule.txt", "spec_s10_tb0.txt": f"{S2}/tb0.txt",
               "spec_s10_515_masked.txt": f"{S2}/post/masked515.txt", "spec_s10_explist.txt": f"{S2}/post/explist_s10.txt",
               "spec_s10_764_neighbour.txt": f"{S2}/art764.txt"}
    runs = sorted(glob.glob(f"{S2}/run_*.sh")); assert len(runs) == 6, runs
    with open(f"{S2}/post/run_scripts.txt", "wb") as fh:  # concatenated (PR file limit); each file's bytes unchanged under a header
        for f in runs:
            fh.write(f"### {os.path.basename(f)}\n".encode()); raw_ = open(f, "rb").read(); fh.write(raw_ if raw_.endswith(b"\n") else raw_ + b"\n")
    s10_out["spec_s10_run_scripts.txt"] = f"{S2}/post/run_scripts.txt"
    for tag in ("515", "764"):
        T_ = f"{S2}/t{tag}"
        s10_out.update({f"spec_s10_{tag}_unblind_log.txt": f"{T_}/unblind{tag}_log.txt", f"spec_s10_{tag}_unblind_dryrun_log.txt": f"{T_}/unblind{tag}_dryrun_log.txt",
            f"spec_s10_{tag}_unblind_freeze_log.txt": f"{T_}/unblind{tag}_freeze_log.txt", f"spec_s10_{tag}_unblind_config.json": f"{T_}/unblind_config.json",
            f"spec_s10_{tag}_result.json": f"{T_}/unblind/result.json", f"spec_s10_{tag}_roll1088.csv": f"{T_}/unblind/spec{tag}_roll1088.csv",
            f"spec_s10_{tag}_roll1084.csv": f"{T_}/unblind/spec{tag}_roll1084.csv", f"spec_s10_{tag}_snr.txt": f"{T_}/snr{tag}.txt",
            f"spec_s10_{tag}_types.txt": f"{S2}/post/types{tag}.txt", f"spec_s10_{tag}_ctrl.txt": f"{T_}/ctrl.txt", f"spec_s10_{tag}_ctrl_synth.csv": f"{T_}/ctrl_synth.csv",
            f"spec_s10_{tag}_ctrl_classify.csv": f"{T_}/ctrl_classify.csv", f"spec_s10_{tag}_ctrl_selfcheck.csv": f"{T_}/ctrl_selfcheck.csv",
            f"spec_s10_{tag}_pseudo.csv": f"{T_}/pseudo.csv", f"spec_s10_{tag}_inject_summary.csv": f"{T_}/inject/summary.csv",
            f"spec_s10_{tag}_inject_summary_dim.csv": f"{T_}/inject/summary_dim.csv", f"spec_s10_{tag}_inject_positions.csv": f"{T_}/inject/positions.csv",
            f"spec_s10_{tag}_s9check.txt": f"{T_}/s9check.txt", f"spec_s10_{tag}_target_score.txt": f"{T_}/target_score.txt",
            f"spec_s10_{tag}_specs.txt": f"{S2}/specs_{tag}_final.txt", f"spec_s10_{tag}_specs_all.txt": f"{S2}/specs_{tag}_all.txt",
            f"spec_s10_{tag}_hull.txt": f"{S2}/hull_{tag}.txt", f"spec_s10_{tag}_preflight.txt": f"{S2}/preflight_{tag}.txt", f"spec_s10_{tag}_strip.txt": f"{S2}/strip_{tag}.txt"})
    for f in sorted(glob.glob(f"{S2}/fm_p*_widths.csv")):
        g = os.path.basename(f)[:-len("_widths.csv")]
        s10_out[f"spec_s10_{g}_field_model.json"] = f"{S2}/{g}_field_model.json"; s10_out[f"spec_s10_{g}_widths.csv"] = f
        s10_out[f"spec_s10_{g}_width.txt"] = f"{S2}/width_{g[3:]}.txt"
    for b_, a_ in s10_scripts.items():
        body = open(a_, encoding="utf-8").read()
        assert not LEAK.search(body) and not PATHY.search(body), f"local path or personal detail in {a_}"
        shutil.copy(a_, os.path.join(codedir, b_))
        files += f"    - path: findings/code/{ID}/{b_}\n      label: \"Script (S10 spectra): {b_}\"\n"
    for b_, a_ in s10_out.items():
        raw = open(a_, "rb").read(); t = raw.decode("utf-8")
        assert not LEAK.search(t) and not PATHY.search(t), f"local path or personal detail in {a_}"
        assert len(raw) <= 500 * 1024, (a_, len(raw))
        open(os.path.join(codedir, b_), "wb").write(raw)
        files += f"    - path: findings/code/{ID}/{b_}\n      label: \"Output (S10 spectra): {b_}\"\n"
if S11:
    PATHY = re.compile(r"(?<![A-Za-z])[A-Za-z]" + r":[\\/]|/Us" + "ers/|/ho" + "me/|App" + "Data")  # built from pieces so this file does not match itself
    b = open(f"{AUD}/pf_entry_s12.py", encoding="utf-8").read(); assert not LEAK.search(b)
    shutil.copy(f"{AUD}/pf_entry_s12.py", os.path.join(codedir, "pf_entry.py"))  # the builder of this version of the page
    b = open(f"{AUD}/verify.py", encoding="utf-8").read(); assert not LEAK.search(b) and not PATHY.search(b)
    shutil.copy(f"{AUD}/verify.py", os.path.join(codedir, "verify.py"))
    for f_ in ("q5_compact.py", "q5_compact.txt"):
        b = open(f"{AUD}/{f_}", encoding="utf-8").read(); assert not LEAK.search(b) and not PATHY.search(b)
        open(os.path.join(codedir, f_), "w", encoding="utf-8", newline="\n").write(b)
    for f_, l_ in (("ab_fix.py", "Audit 2026-12-14: ab_fix.py, moves the template absolute magnitudes from the Vega zero point of MKO J to AB (+0.938 mag)"),
                   ("ab_fix.txt", "Audit 2026-12-14: output of ab_fix.py"),
                   ("templates_ab.csv", "Audit 2026-12-14: synthetic colours and absolute F129 of the SpeX standards, old (Vega zero point) and corrected (AB)"),
                   ("recall_folded_ab.txt", "Audit 2026-12-14: expected number of T dwarfs, pf_recall.py rerun with templates_ab.csv; replaces recall_folded.txt"),
                   ("horava_candidates.csv", "Earlier record: data/derived/candidates.csv from M. Horava, Zenodo 10.5281/zenodo.25061490 (v1.0.1), unmodified; not our work, see horava_ATTRIBUTION.txt"),
                   ("horava_ATTRIBUTION.txt", "Attribution and licence note for horava_candidates.csv"),
                   ("requery_2026-12-14.json", "Audit 2026-12-14: SIMBAD and VizieR re-query of the 26 positions, with controls"),
                   ("q5_compact.py", "Audit 2026-12-14: q5_compact.py, writes q5_compact.txt (needs the source table, which is not attached)")):
        if f_ != "requery_2026-12-14.json":
            b = open(f"{AUD}/{f_}", encoding="utf-8").read(); assert not LEAK.search(b) and not PATHY.search(b), f_
            open(os.path.join(codedir, f_), "w", encoding="utf-8", newline="\n").write(b.replace("\r\n", "\n"))
        files += f"    - path: findings/code/{ID}/{f_}\n      label: \"{l_}\"\n"
    files += f"    - path: findings/code/{ID}/q5_compact.txt\n      label: \"Audit 2026-12-14: fraction of point-like sources removed by the constancy cut, by F158 magnitude (q5_compact.py)\"\n"
    files += f"    - path: findings/code/{ID}/verify.py\n      label: \"Check (2026-12-14): verify.py, standard library only; compares the page with the attached files\"\n"
    files += f"    - path: findings/code/{ID}/prior_match.csv\n      label: \"Audit 2026-12-14: the 26 candidates against the earlier lists of M. Horava (Zenodo), @pmcao and @Ginandstocks\"\n"
    def bundle(out, paths):  # concatenation, each file's bytes unchanged under a '### <path>' header
        with open(out, "wb") as fh:
            for f in paths:
                raw_ = open(f, "rb").read(); red = re.sub(rb"(?m)^cd /\S+$", b"cd <working folder: the roman-survey folder>", raw_)
                fh.write((f"### {f}" + (" (local path in the cd line replaced; other bytes unchanged)" if red != raw_ else "") + "\n").encode())
                fh.write(red if red.endswith(b"\n") else red + b"\n")
    os.makedirs(f"{S3}/post/bundles", exist_ok=True)
    bundle(f"{S3}/post/bundles/scripts.txt", sorted(glob.glob(f"{S3}/bin/*")))
    used = [l.split()[1] for l in open(f"{S3}/models.txt") if l.strip() and not l.startswith("#")]
    bundle(f"{S3}/post/bundles/field_models.txt", [f"{S3}/fm/fm_{m}_field_model.json" for m in used] + [f"{S3}/fm/fm_{m}_widths.csv" for m in used])
    bundle(f"{S3}/post/bundles/geometry.txt", [f"{S3}/groups.txt", f"{S3}/models.txt", f"{S3}/dropped.txt", f"{S3}/rules_pass1.txt", f"{S3}/fm/retry.txt", f"{S3}/fm/summary.txt"]
           + [f"{S3}/fm/width_{m}.txt" for m in used])
    bundle(f"{S3}/post/bundles/step3.txt", [f"{S3}/hosting.txt"] + [f"{S3}/t{t}/{k}" for t, _ in S11C for k in ("preflight.txt", "strip.txt", "hull.txt", "specs_all.txt", "tiles_summary.txt", "specs_final.txt")]
           + [f"{S3}/t{t}/snr{t}.txt" for t, _ in S11C if st3[t]["nuse"]])
    s11_scripts = {"s11_plot3.py": f"{S3}/post/plot3.py", "s11_prereg3.py": f"{S3}/post/prereg3.py"}
    T8 = f"{S3}/t845"
    s11_out = {"spec_s11_SHA256SUMS.txt": f"{S3}/frozen_code/SHA256SUMS", "spec_s11_prereg.txt": f"{S3}/post/prereg_s11.txt",
               "spec_s11_scripts.txt": f"{S3}/post/bundles/scripts.txt", "spec_s11_field_models.txt": f"{S3}/post/bundles/field_models.txt",
               "spec_s11_geometry.txt": f"{S3}/post/bundles/geometry.txt", "spec_s11_step3.txt": f"{S3}/post/bundles/step3.txt",
               "spec_s11_845_unblind_log.txt": f"{T8}/unblind845_log.txt", "spec_s11_845_unblind_dryrun_log.txt": f"{T8}/unblind845_dryrun_log.txt",
               "spec_s11_845_unblind_freeze_log.txt": f"{T8}/unblind845_freeze_log.txt", "spec_s11_845_unblind_config.json": f"{T8}/unblind_config.json",
               "spec_s11_845_result.json": f"{T8}/unblind/result.json", "spec_s11_845_roll1088.csv": f"{T8}/unblind/spec845_roll1088.csv",
               "spec_s11_845_roll1084.csv": f"{T8}/unblind/spec845_roll1084.csv", "spec_s11_845_ctrl.txt": f"{T8}/ctrl.txt", "spec_s11_845_ctrl150.txt": f"{T8}/ctrl150.txt",
               "spec_s11_845_inject_summary.csv": f"{T8}/inject/summary.csv", "spec_s11_845_inject_summary_dim.csv": f"{T8}/inject/summary_dim.csv",
               "spec_s11_845_inject_positions.csv": f"{T8}/inject/positions.csv", "spec_s11_845_s9check.txt": f"{T8}/s9check.txt",
               "spec_s11_845_pseudo.csv": f"{T8}/pseudo.csv", "spec_s11_845_target_score.txt": f"{T8}/target_score.txt"}
    for b_, a_ in s11_scripts.items():
        body = open(a_, encoding="utf-8").read()
        assert not LEAK.search(body) and not PATHY.search(body), f"local path or personal detail in {a_}"
        shutil.copy(a_, os.path.join(codedir, b_))
        files += f"    - path: findings/code/{ID}/{b_}\n      label: \"Script (S11 spectra): {b_}\"\n"
    for b_, a_ in s11_out.items():
        raw = open(a_, "rb").read(); t = raw.decode("utf-8")
        assert not LEAK.search(t) and not PATHY.search(t), f"local path or personal detail in {a_}"
        assert len(raw) <= 500 * 1024, (a_, len(raw))
        open(os.path.join(codedir, b_), "wb").write(raw)
        files += f"    - path: findings/code/{ID}/{b_}\n      label: \"Output (S11 spectra): {b_}\"\n"
md = md.replace("__FILES__\n", files)
assert not LEAK.search(md)
for f in ("catalog.csv", "left_out.csv", "exposures_extract.csv"):
    assert not LEAK.search(open(os.path.join(codedir, f), encoding="utf-8").read()), f
open(os.path.join(repo, "findings", f"{ID}.md"), "w", encoding="utf-8").write(md)
print(f"wrote findings/{ID}.md ({len(md):,} chars); tiers A {nA} B {nB} C {nCt}; tier A plausible-galaxy dchi2 >= {dgA_pl.min():.2f}, "
      f"quasar >= {dqA.min():.2f}; VizieR {viz[1]}/{viz[0]}; UCD {'done' if not ucd_pending else 'pending'}; short_description {len(sdesc)} chars")
print(f"output lines dropped by the privacy filter: {len(dropped)}")
for d in dropped:
    print("  ", d)
