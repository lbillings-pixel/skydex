# Third pass (S10): 1084 SCA12 joint with the blue-edge start drifting with v (--tbv=-28, from the per-star edges of the first pass);
# 1088 SCA12 g07 and SCA18 g07 without their first exposure 0007 (diagnostic: is 0007 smeared like 311's first-of-group exposures?).
L=pf/spec_l2; W=pf/g1088; V=pf/p1084w; O=pf/spec2
R="uv run --no-project --with pandas --with pyarrow --with numpy --with asdf --with gwcs --with roman_datamodels python -I tools/pf_spec_field.py"
w() { echo $L/r0108801001001012001_00$1_wfi$2_prism.npz:$W/w_prism00$1_wfi$2.asdf; }
v() { echo $L/r010841400200100100$1_000$2_wfi$3_prism.npz:$V/r010841400200100100$1_000$2_wfi$3_prism_wcs.asdf; }
$R prism 12 $O/fm_p1084w12t 18.5 -25.4 0.0103 0.0005 -37 $(v 2 1 12) $(v 2 2 12) $(v 3 1 12) $(v 3 2 12) --tbv=-28 > $O/fm_p1084w12t.log 2>&1 &
$R prism 12 $O/fm_p1088w12g07x 18.5 -10 0.0099 0.0000 -28 $(w 08 12) $(w 09 12) > $O/fm_p1088w12g07x.log 2>&1 &
$R prism 18 $O/fm_p1088w18g07x 18.5 -100.0 0.0123 0.0013 -48 $(w 08 18) $(w 09 18) > $O/fm_p1088w18g07x.log 2>&1 &
wait
