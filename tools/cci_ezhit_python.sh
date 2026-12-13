#!/usr/bin/env bash
set -euo pipefail
umask 077

runtime=$(cd -- "$(dirname -- "$0")" && pwd -P)
fingerprint=$(printf '%s' "$runtime" | sha256sum)
cache="/tmp/cci-ezhit-${fingerprint%% *}"
mkdir -p -- "$cache"
exec 9>"$cache/activate.lock"
flock 9

read -r expected filename < "$runtime/environment.sha256"
if [[ ! "$expected" =~ ^[a-f0-9]{64}$ || "$filename" != environment.tar.gz ]]; then
    echo 'Invalid EzHit runtime archive receipt' >&2
    exit 1
fi
if [[ ! -x "$cache/env/bin/python" || ! -f "$cache/environment.sha256" ]] \
    || ! cmp -s -- "$cache/environment.sha256" "$runtime/environment.sha256"; then
    echo 'Hydrating the EzHit environment from CCI persistent storage' >&2
    (cd -- "$runtime" && sha256sum --quiet --check environment.sha256)
    stage=$(mktemp -d "$cache/unpack.XXXXXXXX")
    tar --no-same-owner --no-same-permissions -xzf "$runtime/environment.tar.gz" -C "$stage"
    test -x "$stage/env/bin/python"
    if [[ -e "$cache/env" ]]; then
        mv -- "$cache/env" "$cache/previous-env-$(date +%s%N)"
    fi
    mv -- "$stage/env" "$cache/env"
    rmdir -- "$stage"
    cp -- "$runtime/environment.sha256" "$cache/.environment.sha256.tmp"
    mv -- "$cache/.environment.sha256.tmp" "$cache/environment.sha256"
fi

flock -u 9
exec 9>&-
exec "$cache/env/bin/python" "$@"
