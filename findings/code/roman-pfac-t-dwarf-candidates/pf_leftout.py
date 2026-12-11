"""'Left out' accounting (advisor review 2026-12-11; diagnostic, not part of the frozen selection): sources that pass
every stage-1 condition EXCEPT Q5 (constancy), i.e. T-box colours but visits that disagree beyond the error model.
Reuses pf_select.py's code for Q2-Q5 and C1-C4. Usage: python -I pf_leftout.py pf/sources.parquet pf/merged12 pf/calib.json pf/rule.json"""
import sys
sys.argv = [sys.argv[0]] + sys.argv[1:5] + ["-", "-"]
src = open("tools/pf_select.py", encoding="utf-8").read().split("\nflow = [")[0]
exec(compile(src, "pf_select_head", "exec"))
allbut5 = q2 & q3 & q4 & c1 & c2 & c3 & c4
x = S[allbut5 & ~q5].copy()
x["p_const"] = S.p_const[allbut5 & ~q5]
print(f"pass all stage-1 conditions except Q5: {len(x)} (F158 < 24: {int((x.m_f158 < 24).sum())}); in stage 1: {int((allbut5 & q5).sum())}")
print(x.sort_values("m_f158")[["cell", "sid", "m_f129", "m_f158", "r50_158", "p_const", "n_f129", "n_f158", "n_f184"]].round(3).to_string(index=False))
