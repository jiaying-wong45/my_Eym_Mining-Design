#!/usr/bin/env bash
set -euo pipefail

table2_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export PYTHONPATH="$table2_dir/source${PYTHONPATH:+:$PYTHONPATH}"
export HF_HOME="$table2_dir/runs/gpu_preparation/hf_cache"
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
ezhit_python=${TABLE2_EZHIT_PYTHON:-"$table2_dir/envs/ezhit/bin/python"}
table2_python=${TABLE2_PYTHON:-"$table2_dir/envs/d01/bin/python"}

if [[ ${1:-} == --check ]]; then
    shift
    export CUDA_VISIBLE_DEVICES=''
    exec "$ezhit_python" -u "$table2_dir/tools/run_ezhit_benchmark.py" check "$@"
fi

"$ezhit_python" -u "$table2_dir/tools/run_ezhit_benchmark.py" score "$@"
"$table2_python" "$table2_dir/tools/sync_cpu_results.py"
"$table2_python" "$table2_dir/tools/run_r7_extensions.py" score
"$table2_python" "$table2_dir/tools/sync_cpu_results.py"
