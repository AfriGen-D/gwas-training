#!/usr/bin/env bash
# Fail if any expected output file is missing or empty.
set -euo pipefail
dir="$1"; shift
for f in "$@"; do
    if [ ! -s "$dir/$f" ]; then
        echo "MISSING or empty: $dir/$f" >&2
        ls -R "$dir" >&2
        exit 1
    fi
done
