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

# ---------- parsed check outputs ----------
sel = txt("select.txt")
n_src = grab(r"five-band area, deduplicated\s+(\d+)", sel, int); n_s1 = grab(r"C4 F087-F129\s+(\d+)", sel, int)
assert n_s1 == len(S2) == 43
n_auto = int(S2.pass_auto.sum())
rf = txt("recall_folded.txt")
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
cat.to_csv(os.path.join(codedir, "catalog.csv"), index=False)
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
claim = (f"In {area:.2f} deg2 of the Roman PFAC deep field (program 1084, romancal 1.2.0 cells), a colour selection frozen "
         f"before any candidate was viewed finds 26 photometric T-dwarf candidates, {nA + nB} of them with data in all five bands (F129 {C.m_f129.min():.2f}-{C.m_f129.max():.2f}). The {nA} "
         f"with F158 < 25 have the half-light radii of point sources and fit T-dwarf templates better than every physically plausible galaxy "
         f"model tried (chi2 worse by >= {fl(dgA_pl.min()):.0f}) and every quasar model (>= {fl(dqA.min()):.0f}), giving photometric types "
         f"{typeA} at about {dA[0]:.0f}-{dA[1]:.0f} pc. Grism and prism exposures covering all {nA} exist (program 1088) but have not been extracted.")
sdesc = f"26 methane brown-dwarf candidates in Roman's PFAC deep field; the 9 brightest lie ~{dA[0]:.0f}-{dA[1]:.0f} pc away"
assert len(sdesc) <= 120, len(sdesc)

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
  - label: lead candidate
    value: "{short(lead['name'])}: {lead.best.replace('.0', '')} at ~{lead.d_pc:.0f} pc"
    dim: "F129 {lead.m_f129:.2f} · range {lead.d_lo_wide:.0f}-{lead.d_hi_wide:.0f} pc · on {lead.grism_exposures} grism exposures"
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
    value: "exist, not extracted"
    dim: "program 1088 grism covers {g88s[0]}/{g88s[1]} candidates, {g88s[2]}/{g88s[3]} of tier A"
viewer_data:
  export_pill: "Roman PFAC deep field · 26 T-dwarf candidates · {short(lead['name'])}: {lead.best.replace('.0', '')} at ~{lead.d_pc:.0f} pc"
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

- Later exposures are not used: {lt['f087'][0]} F087 ({lt['f087'][1][0]}), {lt['f158'][0]} F158 ({lt['f158'][1][0]}) and {lt['prism'][0]} prism ({lt['prism'][1][0]}). When the data were listed (2026-12-10 UTC) they had L2 images and, for F087 and F158, {n_l4x} per-exposure catalogues, but no skycell catalogues or coadds.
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

## Measured

Forced 0.2" aperture photometry (AB; F129 and the colours are forced, F158 is the catalogue mean used for the tiers). Errors are 1 sigma. r50 is the median F158 half-light radius over {r50_nv[0]}-{r50_nv[1]} visits, with its standard error. The last column is the number of program-1088 grism exposures covering the position.

| tier | name | RA | Dec | F129 | F158 | F129-F158 | F158-F184 | F106-F129 | F087-F129 | r50 (") | grism exp. |
|---|---|---|---|---|---|---|---|---|---|---|---|
{meas_rows}

The cutout shows {short(lead['name'])} in the deepest single visit of each band, all five frames on one brightness scale (forced fluxes {flux_txt} nJy). It is faint in F087, brightest in F129 and fainter again in F184: the T-dwarf pattern.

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

- Tier A spans {typeA}, at {dA[0]:.0f}-{dA[1]:.0f} pc (ranges {dAw[0]:.0f}-{dAw[1]:.0f}) and {ZA[0]:.0f}-{ZA[1]:.0f} pc above the plane.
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
- the known-object checks with their positive controls.

**Judgment:** that tier A are T dwarfs. Every alternative we could test fails, but no spectrum has been taken or extracted. The "plausible galaxy" restriction is also a judgment. By tier:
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

## Open questions

- **Spectra exist and would settle it.**
  - Program 1088 took {n88['grism']} grism and {n88['prism']} prism exposures ({t88['grism'][2][0]} s each) at this pointing on {d88[0]}. They cover {g88s[0]} of the 26 candidates and all {nA} of tier A; {short(lead['name'])} falls on {lead.grism_exposures} grism exposures ({lead.grism_s:,} s) and {lead.prism_exposures} prism exposures.
  - Extracting them needs a dispersion/trace model, which the public WCS files do not carry.
  - Program 1084 itself took {lt['prism'][0]} prism exposures of {lt['prism'][2][0]} s on {lt['prism'][1][0]}, at {n_pp} pointings across the field; their L2 calibrated files are public ({n_l2p} detector files). Which candidates they cover has not been computed.
  - A methane spectrum, or emission lines, would confirm or refute each bright candidate directly.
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

The printed outputs of every check are attached. Inputs not produced by these scripts: `pfac_transients.csv` (positions from three Skydex PFAC transient entries), `stage1_edgefix.csv` (one edge source mapped to its overlapping skycell; PLAN.md), the program-1088 L2 `*_wcs.asdf` files that `pf_g1088.py` reads (from the same bucket; not attached), and the SPLAT filter curves and spectra.

## Corrections

None yet.
"""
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
