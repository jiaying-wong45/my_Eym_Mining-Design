#!/usr/bin/env bash
set -euo pipefail

runtime=$1
cache=$2
mkdir -p "$cache"
dependencies="$cache/pyhmmer-0.12.3-py312"
if ! PYTHONPATH="$dependencies" "$runtime" -c 'import pyhmmer; assert pyhmmer.__version__ == "0.12.3"' 2>/dev/null; then
    printf '%s\n' 'Installing the pinned PyHMMER CPU runtime'
    "$runtime" -m pip install --disable-pip-version-check --no-input --target "$dependencies" 'pyhmmer==0.12.3'
fi
shift 2
exec "$runtime" -u tools/scan_pfam_release.py --dependencies "$dependencies" --cache "$cache" "$@"
