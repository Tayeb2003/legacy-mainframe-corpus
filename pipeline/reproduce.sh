#!/usr/bin/env bash
# Reproduce the measured package from the already-fetched raw corpus.
#
# This script does not download anything. Fetch evidence is verified against
# sources/evidence/*/fetch.json; run `make fetch WAVE=n` explicitly to acquire
# new sources within the policy limits.
set -euo pipefail

cd "$(dirname "$0")/.."
export PATH="$PWD/.tools/bin:$PATH"
export SOURCE_DATE_EPOCH=1704067200
export PYTHONHASHSEED=0
export TZ=UTC

echo "== toolchain =="
make doctor

echo "== tests =="
make test

echo "== registry and fetch evidence =="
make registry-check
make verify-fetch

echo "== deterministic rebuild =="
rm -rf data/normalized dist
rm -f data/work/files.jsonl data/work/errors.jsonl
make process WORKERS="${WORKERS:-8}"
make measure
make package
make report
make review
make verify
make trackb

echo "== reproduced =="
echo "Measured package is in dist/. See STATE.md and reports/."
