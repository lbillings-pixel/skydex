# Pseudo-target tile fits (S10) on a candidate's final exposures; all candidates blinded. usage: sh run_pseudo.sh <tdir> <specs_final>
export PF_WIDTHS="pf/spec2/fm_p*_widths.csv" PF_REFIT158=1
T=$1; mkdir -p $T/pseudo
tail -n +2 $T/pseudo.csv | while IFS=, read -r name ra dec F129 c1 c2 c3 r50 sep exps; do
  specs=""
  for e in $(echo $exps | tr ';' ' '); do specs="$specs $(grep "/$e.npz:" $2)"; done
  echo "$name $specs"
done | xargs -P 8 -L 1 sh -c 'uv run --no-project --with pandas --with pyarrow --with numpy --with scipy --with matplotlib --with asdf --with gwcs --with roman_datamodels python -I tools/pf_spec_fm.py "$0" '"$T"'/pseudo/"$0" "$@" --blind=ALL > '"$T"'/pseudo/"$0".log 2>&1'
