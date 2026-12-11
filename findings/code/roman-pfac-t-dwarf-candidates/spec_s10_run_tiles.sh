# Blinded tile fits (S10): all 26 candidates NaN-blinded at read time; sigma fixed from pf/spec2 widths; F158 refit rule.
# usage: sh pf/spec2/run_tiles.sh <candidate> <specs file> <outdir>
export PF_WIDTHS="pf/spec2/fm_p*_widths.csv" PF_REFIT158=1
cat $2 | xargs -P 8 -I{} sh -c 'uv run --no-project --with pandas --with pyarrow --with numpy --with scipy --with matplotlib --with asdf --with gwcs --with roman_datamodels python -I tools/pf_spec_fm.py '"$1 $3"' {} --blind=ALL > '"$3"'/log_$(basename $(echo {} | cut -d: -f1) .npz).txt 2>&1'
