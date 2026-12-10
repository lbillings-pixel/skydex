#!/bin/sh
# Full chain for one Euclid tile (after eu_ecat.py). Usage (from the roman-survey folder):
#   sh tools/run_pilot.sh <ecat_dir> <caldir> <ra0> <dec0>       e.g. eu/ecat_273 eu/cal273 269.163 64.612
# Skips eu_cal.py if <caldir>/rom_det.parquet exists. Injection dirs: <caldir>_inj, <caldir>_inj2.
set -e
ED=$1; CD=$2; C="$3 $4"
P="uv run --no-project --with pandas --with numpy --with scipy --with pyarrow --with astropy python -I"
[ -f $CD/rom_det.parquet ] || { echo "== eu_cal"; $P tools/eu_cal.py $ED eu/r1042_cat.parquet $CD $C | tail -8; }
echo "== eu_pm"; $P tools/eu_pm.py $CD | tail -7
echo "== eu_plx"; $P tools/eu_plx.py $CD $C
echo "== eu_gaia"; $P tools/eu_gaia.py $CD eu/gaia_1042.csv $C 60544.13 2>/dev/null
echo "== eu_hpm real"; $P tools/eu_hpm.py $CD $CD/hpm_real.parquet 3 0.12 | tail -6
for s in "30 0" "0 30" "-30 0" "0 -30"; do n=$(echo $s | tr ' ' '_'); echo "== eu_hpm control $s"; $P tools/eu_hpm.py $CD $CD/hpm_ctl_$n.parquet 3 0.12 $s | tail -1; done
echo "== select"; $P tools/eu_select.py $CD/hpm_real.parquet $CD/hpm_ctl_30_0.parquet $CD/hpm_ctl_0_30.parquet $CD/hpm_ctl_-30_0.parquet $CD/hpm_ctl_0_-30.parquet
echo "== agn"; $P tools/eu_agn.py $CD eu/known/catwise_irsa.csv $C
echo "== area"; $P tools/eu_area.py $CD
echo "== hpm recall"; $P tools/eu_inject.py $CD ${CD}_inj 1500 7; $P tools/eu_hpm.py ${CD}_inj ${CD}_inj/hpm_inj.parquet 3 0.12 | tail -1; $P tools/eu_recall.py ${CD}_inj ${CD}_inj/hpm_inj.parquet
echo "== std injection"; $P tools/eu_inject.py $CD ${CD}_inj2 1500 11 0.01 0.4; mv ${CD}_inj2/euc_det.parquet ${CD}_inj2/euc_aligned.parquet; cp $CD/rom_det.parquet ${CD}_inj2/
$P tools/eu_pm.py ${CD}_inj2 > ${CD}_inj2/pm.log; $P tools/eu_plx.py ${CD}_inj2 $C
echo "== std recall"; $P tools/eu_recall_std.py $CD ${CD}_inj2
echo "== done"
