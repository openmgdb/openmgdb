#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export OPENMGDB_ROOT="${OPENMGDB_ROOT:-${OPEN_MGDB_ROOT:-$ROOT}}"
export PATH="$ROOT/bin:$ROOT/.nix-tools/bin:$PATH"
HOST="${OPENMGDB_HOST:-${OPEN_MGDB_HOST:-127.0.0.1}}"
PORT="${OPENMGDB_PORT:-${OPEN_MGDB_PORT:-8765}}"
if [ -x "$ROOT/.venv/bin/openmgdb" ]; then
  BIN="$ROOT/.venv/bin/openmgdb"
else
  BIN="$(command -v openmgdb)"
fi
exec "$BIN" serve --host "$HOST" --port "$PORT" "$@"
