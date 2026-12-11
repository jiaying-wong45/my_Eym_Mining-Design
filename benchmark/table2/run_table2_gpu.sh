#!/usr/bin/env bash
set -euo pipefail

table2_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export PYTHONPATH="$table2_dir/source${PYTHONPATH:+:$PYTHONPATH}"
export HF_HOME="$table2_dir/runs/gpu_preparation/hf_cache"
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1

cage_python=${TABLE2_CAGE_PYTHON:-"$table2_dir/envs/enzymecage/bin/python"}
table2_python=${TABLE2_PYTHON:-"$table2_dir/envs/d01/bin/python"}
cage_runner="$table2_dir/tools/run_cage_structure_subset.py"
cage_path="$table2_dir/models/EnzymeCAGE/code:$PYTHONPATH"

if [[ ${1:-} == --check && $# -eq 1 ]]; then
    export CUDA_VISIBLE_DEVICES=''
    bash "$table2_dir/run_ezhit_gpu.sh" --check D01 D02 D04
    for dataset in D01 D02 D03; do
        PYTHONPATH="$cage_path" "$cage_python" "$cage_runner" "$dataset" --check
    done
    exit
fi

if [[ $# -ne 0 ]]; then
    echo "Usage: bash $0 [--check]" >&2
    exit 2
fi

exec 9>"$table2_dir/runs/gpu_preparation/table2_gpu.lock"
flock -n 9
bash "$table2_dir/run_ezhit_gpu.sh" D01 --max-protein-length 1022
bash "$table2_dir/run_ezhit_gpu.sh" D02 D04
for dataset in D01 D02 D03; do
    PYTHONPATH="$cage_path" "$cage_python" -u "$cage_runner" "$dataset" --device cuda
    "$table2_python" "$table2_dir/tools/sync_cpu_results.py"
done
