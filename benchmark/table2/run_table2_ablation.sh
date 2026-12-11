#!/usr/bin/env bash
set -euo pipefail

table2_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
bash "$table2_dir/setup_table2_layout.sh"
fallback_python="$table2_dir/envs/d01/bin/python"
if [[ ! -x "$fallback_python" ]]; then
    fallback_python="$table2_dir/../../.venv-agent/bin/python"
fi
table2_python=${TABLE2_PYTHON:-"$fallback_python"}
export PYTHONPATH="$table2_dir/source:$table2_dir/tools${PYTHONPATH:+:$PYTHONPATH}"
exec "$table2_python" -u "$table2_dir/tools/ablate_retrieval_channels.py" "$@"
