# Field models for 515 / 764 (amendment S10, S1 rules). a0/cx/cy from pf/spec2/a0.txt; t_blue0 = $TB (first pass -96).
L=pf/spec_l2; W=pf/g1088; V=pf/p1084w; O=pf/spec2
R="uv run --no-project --with pandas --with pyarrow --with numpy --with asdf --with gwcs --with roman_datamodels python -I tools/pf_spec_field.py"
w() { echo $L/r0108801001001012001_00$1_wfi$2_prism.npz:$W/w_prism00$1_wfi$2.asdf; }
v() { echo $L/r010841400200100100$1_000$2_wfi$3_prism.npz:$V/r010841400200100100$1_000$2_wfi$3_prism_wcs.asdf; }
TB12=${TB12:--96}; TB18=${TB18:--96}; TB17=${TB17:--96}; TB04=${TB04:--96}; TB02=${TB02:--96}; TBV12=${TBV12:--96}
$R prism 12 $O/fm_p1088w12 18.5 -19.5 0.0099 0.0000 $TB12 $(w 07 12) $(w 08 12) $(w 09 12) $(w 10 12) $(w 11 12) $(w 12 12) > $O/fm_p1088w12.log 2>&1 &
$R prism 18 $O/fm_p1088w18 18.5 -99.35 0.0124 0.0017 $TB18 $(w 07 18) $(w 08 18) $(w 09 18) $(w 10 18) $(w 11 18) $(w 12 18) > $O/fm_p1088w18.log 2>&1 &
$R prism 17 $O/fm_p1088w17 18.5 -101 0.0112 0.0018 $TB17 $(w 02 17) $(w 03 17) $(w 04 17) $(w 05 17) $(w 06 17) > $O/fm_p1088w17.log 2>&1 &
$R prism 4 $O/fm_p1084w04 18.5 55.33 0.0094 -0.0009 $TB04 $(v 1 1 04) $(v 1 2 04) > $O/fm_p1084w04.log 2>&1 &
#DONE (first pass) $R prism 2 $O/fm_p1084w02 18.5 18.4 0.0096 -0.0004 $TB02 $(v 3 1 02) $(v 3 2 02) $(v 4 1 02) $(v 4 2 02) > $O/fm_p1084w02.log 2>&1 &
$R prism 12 $O/fm_p1084w12 18.5 -25.4 0.0103 0.0005 $TBV12 $(v 2 1 12) $(v 2 2 12) $(v 3 1 12) $(v 3 2 12) > $O/fm_p1084w12.log 2>&1 &
wait
