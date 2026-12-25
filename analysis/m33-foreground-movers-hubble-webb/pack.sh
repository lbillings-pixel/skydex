# Build the packet from the run branch and its public copy. usage: pack.sh  (in the loop clone's root, after public_branch.py build and check)
set -e
S=m33-foreground-movers-hubble-webb; W=../skydex-loop-run-$S/analysis/$S; P=_state/review/$S; TIP=$(git rev-parse pub/$S)
rm -rf $P/attachments $P/assets $P/entry.md; mkdir -p $P/attachments $P/assets
cp $W/results/page/t_star.webp $P/assets/
cp $W/results/page/{stars,t_star_positions,models}.csv $W/results/{t_star_colours.csv,tphot.json,tphot.txt,after.json,after.txt,typefit.txt,epochs_all.txt,astrom_T.txt,first_count.txt,gates_1_2_first.txt,gate_3_first.txt,gate_3_dwarfs_f090w_only.txt,gate_4_first.txt,gates_final.txt,judge_key.json,judge_verdicts.csv,judge_score.txt,quick_look.json,webb_date.json} $W/verify.py $W/make_page.py $P/attachments/
uv run --no-project python -I $W/make_page.py $W/results $W/results/page/prior.md 28328fc0b0b3486e67b310df55dc41cafe809251 e74ecd0e0a483b141aa29738d33caba95d8ed5f0 https://github.com/lbillings-pixel/skydex/tree/$TIP/analysis/$S $P/entry.md
uv run --no-project python -I loop/tools/public_branch.py rewrite $S $P
for f in prereg judge_rule; do git show pub/$S:analysis/$S/docs/$f.md > $P/attachments/$f.md; done
(cd $P && uv run --no-project python -I attachments/verify.py attachments entry.md | grep -v ^PASS)
uv run --no-project python -I loop/tools/privacy_scan.py $P | tail -3; grep -n -o 'commit [0-9a-f]\{40\}\|tree/[0-9a-f]\{40\}' $P/entry.md; du -sk $P; find $P -type f | wc -l
