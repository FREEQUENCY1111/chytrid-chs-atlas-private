#!/bin/sh

SCRIPT_DIR="$(CDPATH= cd -- "$(dirname "$0")" && pwd)"

if command -v python >/dev/null 2>&1; then
    exec python "$SCRIPT_DIR/chs_atlas.py" "$@"
fi

exec python3 "$SCRIPT_DIR/chs_atlas.py" "$@"
