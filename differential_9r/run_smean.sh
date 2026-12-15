#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
count=${1:-100}
if ! [[ "$count" =~ ^[1-9][0-9]{0,7}$ ]] || (( count > 16777216 )); then
    echo "Укажите число ключей от 1 до 16777216" >&2
    exit 2
fi
dir="results/pilot$count"
python_bin=${PYTHON:-python3}
if [[ -z "${PYTHON:-}" && -x ../differential/.venv/bin/python ]]; then
    python_bin=../differential/.venv/bin/python
fi
"$python_bin" -c 'import numpy'
bash tools/build_diff.sh
mkdir -p "$dir"
./build/diff_smean --count "$count" --seed 1 --threads 10 --resume \
    --output-dir "$dir" | tee -a "$dir/run.log"
"$python_bin" tools/summarize_smean.py "$dir"
