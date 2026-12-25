# Lay out the review packet. usage: pack.sh <packet dir> <history url or -> <prereg commit,commit of the cuts used>   (run in this folder)
set -e
P=$1; mkdir -p $P/attachments $P/assets; R=star10632/results
cp $R/{webb_pairs,single_exposures,nearinfrared,spitzer,fluxes}.csv $R/{kconv,period,light,judge_r1_key,judge_r2_key}.json $R/{search,second_star,judge_r1_answers,judge_r2_answers,judge_scores}.txt docs/{gates_final,control_final}.txt docs/prereg.md docs/judge_rule.md $R/{red_stars.csv,kred.json,lowres.json,uhs_offset.json,untested.json,level15.json,spitzer_level.json,spitzer_single.csv,spitzer_field.csv} verify.py make_page.py $P/attachments/
cp $R/fade.webp $P/assets/; uv run --no-project python -I make_page.py $R $2 $3 $P/entry.md $P/attachments/details.md
