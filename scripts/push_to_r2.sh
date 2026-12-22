#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="${OPENMGDB_ROOT:-${OPEN_MGDB_ROOT:-$SCRIPT_DIR}}"
export PATH="$ROOT/bin:$ROOT/.nix-tools/bin:$PATH"
BUCKET="${1:-openmgdb}"
ENV_FILE="${OPENMGDB_R2_ENV:-$ROOT/.env}"

set -a
source "$ENV_FILE"
set +a

export RCLONE_CONFIG_R2_TYPE=s3
export RCLONE_CONFIG_R2_PROVIDER=Cloudflare
export RCLONE_CONFIG_R2_ACCESS_KEY_ID="$ACCESS_KEY_ID"
export RCLONE_CONFIG_R2_SECRET_ACCESS_KEY="$SECRET_ACCESS_KEY"
export RCLONE_CONFIG_R2_ENDPOINT="$S3_BASE_URL"
export RCLONE_CONFIG_R2_ACL=private
export RCLONE_CONFIG_R2_NO_CHECK_BUCKET=true

LATEST_JSON="$ROOT/dist/r2_core/LATEST.json"
DB_VERSION="$(jq -r .latest_version "$LATEST_JSON")"
MANIFEST="$ROOT/dist/r2_core/r2-core-manifest-${DB_VERSION}.json"
FILES_TXT="$ROOT/dist/r2_core/files-${DB_VERSION}.txt"

echo "=== Syncing openmgdb Core (${DB_VERSION}) -> r2:${BUCKET}/core/${DB_VERSION}/ ==="
rclone copy \
  --files-from "$FILES_TXT" \
  "$ROOT" "r2:${BUCKET}/core/${DB_VERSION}/" \
  --transfers 12 \
  --checkers 16 \
  --s3-upload-concurrency 8 \
  --s3-chunk-size 64M \
  --stats 15s \
  --stats-one-line \
  -v

echo "=== Uploading manifest.json, LICENSE, ATTRIBUTION.md, and LATEST.json ==="
rclone copyto "$MANIFEST" "r2:${BUCKET}/core/${DB_VERSION}/manifest.json"
rclone copyto "$ROOT/LICENSE" "r2:${BUCKET}/LICENSE"
rclone copyto "$ROOT/ATTRIBUTION.md" "r2:${BUCKET}/ATTRIBUTION.md"
rclone copyto "$ROOT/THIRD_PARTY_LICENSES.md" "r2:${BUCKET}/THIRD_PARTY_LICENSES.md"
rclone copyto "$LATEST_JSON" "r2:${BUCKET}/LATEST.json"

echo "=== R2 Upload Complete! ==="
rclone size "r2:${BUCKET}/core/${DB_VERSION}/"
