#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export OPEN_MGDB_ROOT="${OPEN_MGDB_ROOT:-$ROOT}"
export PATH="$ROOT/bin:$ROOT/.nix-tools/bin:$PATH"
HOST="${OPEN_MGDB_HOST:-127.0.0.1}"
PORT="${OPEN_MGDB_PORT:-8765}"
if [ -x "$ROOT/.venv/bin/open-mgdb" ]; then
  BIN="$ROOT/.venv/bin/open-mgdb"
else
  BIN="$(command -v open-mgdb)"
fi
exec "$BIN" serve --host "$HOST" --port "$PORT" "$@"
