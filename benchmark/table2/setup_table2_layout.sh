#!/usr/bin/env bash
set -euo pipefail

table2_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project_dir=$(cd -- "$table2_dir/../.." && pwd)
mkdir -p "$table2_dir/data"
if [[ ! -e "$table2_dir/source" && ! -L "$table2_dir/source" ]]; then
    ln -s ../.. "$table2_dir/source"
fi
for archive in D02-D03_EnzymeCAGE_dataset.zip D04_ESIBank_BRENDA_benchmark_tables.zip 测试集.zip; do
    if [[ -f "$project_dir/$archive" && ! -e "$table2_dir/data/$archive" && ! -L "$table2_dir/data/$archive" ]]; then
        ln -s "../../../$archive" "$table2_dir/data/$archive"
    fi
done
if [[ -f "$project_dir/TABLE2_DATA_INDEX.json" ]]; then
    "${TABLE2_PYTHON:-python3}" "$table2_dir/tools/restore_existing_table2_files.py" "$project_dir"
fi
if [[ -d "$table2_dir/models/EzHit/checkpoints" && -d "$table2_dir/models/EzHit/ProtT5" ]]; then
    ezhit_runtime="$table2_dir/models/EzHit/benchmark_runtime"
    mkdir -p "$ezhit_runtime"
    for link in checkpoints prott5 predict.py kan.py; do
        case $link in
            checkpoints) source=../checkpoints ;;
            prott5) source=../ProtT5 ;;
            *) source="../code/$link" ;;
        esac
        if [[ ! -e "$ezhit_runtime/$link" && ! -L "$ezhit_runtime/$link" ]]; then
            ln -s "$source" "$ezhit_runtime/$link"
        fi
    done
fi

if [[ ${1:-} == --unpack-tools ]]; then
    tools_dir="$table2_dir/tools"
    mkdir -p "$tools_dir/jre17" "$tools_dir/p2rank-2.5.1"
    tar -xzf "$tools_dir/jre17.tar.gz" -C "$tools_dir/jre17"
    tar -xzf "$tools_dir/p2rank-2.5.1.tar.gz" -C "$tools_dir/p2rank-2.5.1"
elif [[ $# -ne 0 ]]; then
    printf '%s\n' "Usage: bash $0 [--unpack-tools]" >&2
    exit 2
fi
