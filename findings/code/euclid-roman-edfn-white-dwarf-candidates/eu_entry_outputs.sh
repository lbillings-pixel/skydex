#!/bin/sh
# Re-run every check quoted on the Skydex page and keep the printed output under eu/entry_out/ (from the roman-survey folder).
set -e
O=eu/entry_out; mkdir -p $O
P="uv run --no-project --with pandas --with numpy --with scipy --with pyarrow python -I"
for t in "eu/cal 268.05 64.62" "eu/cal273 269.163 64.612"; do set -- $t; n=$(basename $1)
  $P tools/eu_std2.py $1 2>/dev/null > $O/std2_$n.txt
  $P tools/eu_char.py $1 eu/gaia_1042.csv eu/known/catwise_irsa.csv $2 $3 60544.13 2>/dev/null > $O/char_$n.txt
  $P tools/eu_wd.py $1 2>/dev/null > $O/wd_$n.txt
done
$P tools/eu_blue.py $O/blue_movers.csv eu/cal eu/cal273 > $O/blue.txt
$P tools/eu_ned.py $O/blue_movers.csv 268.05 64.62 > $O/ned.txt
$P tools/eu_checks.py eu/cal eu/cal273 2>/dev/null > $O/checks.txt
$P tools/eu_plxtests.py eu/cal,eu/inj2 eu/cal273,eu/cal273_inj2 2>/dev/null > $O/plxtests.txt
$P tools/eu_floordiag.py eu/cal273 eu/cal 2>/dev/null > $O/floordiag.txt
$P tools/eu_dedupe.py eu/cal 268.05 64.62 eu/cal273 > $O/dedupe.txt
$P tools/eu_recall.py eu/inj eu/inj/hpm_inj.parquet eu/cal > $O/hpm_recall_cal.txt
$P tools/eu_recall.py eu/cal273_inj eu/cal273_inj/hpm_inj.parquet eu/cal273 > $O/hpm_recall_cal273.txt
$P tools/eu_recall.py eu/inj_drop eu/inj_drop/hpm_inj.parquet eu/cal > $O/hpm_recall_dropout_cal.txt
$P tools/eu_select.py eu/cal/hpm_real.parquet eu/cal/hpm_ctl_30_0.parquet eu/cal/hpm_ctl_0_30.parquet eu/cal/hpm_ctl_-30_0.parquet eu/cal/hpm_ctl_0_-30.parquet > $O/hpm_select_cal.txt
$P tools/eu_select.py eu/cal273/hpm_real.parquet eu/cal273/hpm_ctl_30_0.parquet eu/cal273/hpm_ctl_0_30.parquet eu/cal273/hpm_ctl_-30_0.parquet eu/cal273/hpm_ctl_0_-30.parquet > $O/hpm_select_cal273.txt
for t in cal cal273; do $P tools/eu_area.py eu/$t > $O/area_$t.txt; done
cp eu/pilot_run.log $O/chain_cal.log; cp eu/run273.log $O/chain_cal273.log
echo done
P="uv run --no-project --with pandas --with numpy --with scipy --with pyarrow python -I"; O=eu/entry_out
$P tools/eu_recall_std.py eu/cal eu/inj2 2>/dev/null > $O/std_recall_cal.txt
$P tools/eu_wdctl.py eu/cal eu/cal273 2>/dev/null > $O/wdctl.txt
$P tools/eu_brightout.py eu/cal eu/cal273 2>/dev/null > $O/brightout.txt
$P tools/eu_gaianull.py eu/cal eu/cal273 2>/dev/null > $O/gaianull.txt
$P tools/eu_plxscale.py eu/cal eu/cal273 2>/dev/null > $O/plxscale.txt
echo done2
$P tools/eu_gaia4.py eu/gaia4 eu/cal:268.05:64.62 eu/cal273:269.163:64.612 2>/dev/null > $O/gaia4.txt
$P tools/eu_nbr.py eu/cal eu/cal273 2>/dev/null > $O/nbr.txt
cp eu/cal.log $O/calib_cal.log
$P tools/eu_envelope.py eu/cal eu/cal273 2>/dev/null > $O/envelope.txt
$P tools/eu_split.py eu/cal 268.110524 64.695515 2>/dev/null > $O/split_c7.txt
$P tools/eu_ls.py eu/ls eu/cal:268.05:64.62 eu/cal273:269.163:64.612 2>/dev/null > $O/ls.txt
echo done3
$P tools/eu_plxsub.py eu/ls/ls_movers.csv eu/cal eu/cal273 2>/dev/null > $O/plxsub.txt
echo done4
$P tools/eu_spec.py $O/blue_movers.csv eu/spec 2>/dev/null > $O/spec.txt
echo done5
# Added 2026-12-11 (known-object checks; CfA VizieR mirror, coordinates only): the targeted cones again, with a positive
# control per object table (pf_ucd.py), and Kepler et al. 2021 matched whole (its VizieR positions come from rounded l, b).
$P -c "import pandas as pd; B = pd.read_csv('$O/blue_movers.csv'); pd.DataFrame({'name': ['RA%.5f' % r for r in B.ra], 'ra': B.ra, 'dec': B.dec}).to_csv('$O/blue_movers_pos.csv', index=False)"
$P tools/pf_ucd.py $O/blue_movers_pos.csv $O/cds_raw_v2 J/MNRAS/508/3877 J/MNRAS/482/4570 J/MNRAS/507/4646 J/MNRAS/455/3413 J/ApJS/204/5 J/ApJS/234/1 J/A+A/589/A49 J/MNRAS/489/5301 J/A+A/690/A166 > $O/cds_targeted_v2.txt
$P tools/eu_kepler21_full.py $O/blue_movers_pos.csv $O/cds_raw_v2 > $O/kepler21_full.txt
echo done6
