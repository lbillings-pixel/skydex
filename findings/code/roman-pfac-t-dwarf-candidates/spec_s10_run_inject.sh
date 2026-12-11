# Injection tile fits (S10 = S5/S7 per candidate). usage: sh run_inject.sh <candidate> <tdir> <specs_final> "<kinds>"
export PF_WIDTHS="pf/spec2/fm_p*_widths.csv" PF_REFIT158=1 PF_TARGET=$1 PF_TILEDIR=$2/tiles PF_INJOUT=$2/inject
for kind in $4; do for k in ${KS:-0 1 2 3 4 5}; do while read -r spec; do echo "$kind $k $spec"; done < $3; done; done |
  xargs -P 6 -L 1 sh -c 'uv run --no-project --with pandas --with pyarrow --with numpy --with scipy --with matplotlib --with asdf --with gwcs --with roman_datamodels --with astropy python -I tools/pf_spec_inject.py one "$0" "$1" "$2" '"$2"'/inject/positions.csv > '"$2"'/inject/log_"$0"_"$1"_$(basename "${2%%:*}" .npz).txt 2>&1'
