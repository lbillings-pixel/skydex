#!/bin/sh
# one lane of one tile. usage: run_tile.sh <gpu.sh> <cal_dir> <proc_dir> <stage: real|nulls|inj> <det> [det ...]      skips finished steps
G=$1; C=$2; P=$3; S=$4; shift 4; A=$(dirname "$0")
py() { uv run --no-project --with numpy --with scipy --with astropy python -I "$@"; }
# prep.py needs most memory: one at a time over all lanes (a lock older than 15 min is stale)
prep() { K=$P/prep.lock; while ! mkdir $K 2>/dev/null; do [ -n "$(find $K -maxdepth 0 -mmin +15 2>/dev/null)" ] && rmdir $K; sleep 5; done; py $A/prep.py "$@"; rmdir $K; }
gpu() { sh $G "$@" 2>&1 | grep -v nstalled; }
for D in "$@"; do
  F=$(ls $C/*_${D}_cal.fits | head -1)
  case $S in
  real) [ -f $P/${D}_meta.json ] || prep $C $P $D; [ -f $P/${D}_tracks.json ] || gpu $A/search.py $P $F $D "";;
  nulls) for f in shuffle flip; do [ -f $P/${D}_${f}_tracks.json ] || gpu $A/search.py $P $F $D "" $f; done;;
  inj) for b in 1 2; do [ -f $P/${D}_inj${b}_meta.json ] || prep $C $P $D $P/inject$b.json _inj$b; [ -f $P/${D}_inj${b}_tracks.json ] || gpu $A/search.py $P $F $D _inj$b; done;;
  esac
done
echo "lane done: $S $*"
