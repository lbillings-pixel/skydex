# Per-pointing-group field models where the joint fit (run_field.sh) left a group with < 8 stars (amendment S10 deviation from S1 rule 2:
# a pointing group whose offset lies outside the joint fit's search window gets its own model, same code and rules).
L=pf/spec_l2; W=pf/g1088; V=pf/p1084w; O=pf/spec2
R="uv run --no-project --with pandas --with pyarrow --with numpy --with asdf --with gwcs --with roman_datamodels python -I tools/pf_spec_field.py"
w() { echo $L/r0108801001001012001_00$1_wfi$2_prism.npz:$W/w_prism00$1_wfi$2.asdf; }
v() { echo $L/r010841400200100100$1_000$2_wfi$3_prism.npz:$V/r010841400200100100$1_000$2_wfi$3_prism_wcs.asdf; }
for A in -40 -30 -20 -10 0; do $R prism 12 $O/fm_p1088w12g07_a$A 18.5 $A 0.0099 0.0000 -28 $(w 07 12) $(w 08 12) $(w 09 12) > $O/fm_p1088w12g07_a$A.log 2>&1 & done
$R prism 12 $O/fm_p1088w12g10 18.5 -20.6 0.0100 0.0002 -28 $(w 10 12) $(w 11 12) $(w 12 12) > $O/fm_p1088w12g10.log 2>&1 &
$R prism 17 $O/fm_p1088w17g04 18.5 -116.5 0.0108 0.0012 -98 $(w 04 17) $(w 05 17) $(w 06 17) > $O/fm_p1088w17g04.log 2>&1 &
$R prism 17 $O/fm_p1088w17g02 18.5 -101 0.0112 0.0018 -90 $(w 02 17) $(w 03 17) > $O/fm_p1088w17g02.log 2>&1 &
$R prism 18 $O/fm_p1088w18g07 18.5 -100.0 0.0123 0.0013 -50 $(w 07 18) $(w 08 18) $(w 09 18) > $O/fm_p1088w18g07.log 2>&1 &
$R prism 18 $O/fm_p1088w18g10 18.5 -114.5 0.0118 0.0021 -50 $(w 10 18) $(w 11 18) $(w 12 18) > $O/fm_p1088w18g10.log 2>&1 &
$R prism 12 $O/fm_p1084w12g2 18.5 -25.3 0.0103 0.0005 -36 $(v 2 1 12) $(v 2 2 12) > $O/fm_p1084w12g2.log 2>&1 &
$R prism 12 $O/fm_p1084w12g3 18.5 -25.5 0.0103 0.0005 -36 $(v 3 1 12) $(v 3 2 12) > $O/fm_p1084w12g3.log 2>&1 &
wait
