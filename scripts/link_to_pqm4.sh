#!/usr/bin/env bash
# Link all 18 SNOVA v3.1 schemes (or selected schemes) into a pqm4 checkout using relative symlinks.
# Usage: ./scripts/link_to_pqm4.sh <path-to-pqm4-root> [scheme1 scheme2 ...]
set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Usage: $0 <path-to-pqm4-root> [scheme1 ...]" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
PQM4_ROOT="$(cd "$1" && pwd)"
shift

if [ ! -d "$PQM4_ROOT/crypto_sign" ]; then
  echo "Error: '$PQM4_ROOT/crypto_sign' does not exist. Is '$PQM4_ROOT' a pqm4 root?" >&2
  exit 1
fi

if [ $# -eq 0 ]; then
  SCHEMES=()
  for d in "$REPO_ROOT"/crypto_sign/snova-*; do
    SCHEMES+=("$(basename "$d")")
  done
else
  SCHEMES=("$@")
fi

for scheme in "${SCHEMES[@]}"; do
  SRC="$REPO_ROOT/crypto_sign/$scheme"
  if [ ! -d "$SRC" ]; then
    echo "Error: unknown scheme '$scheme'" >&2
    exit 1
  fi
  DST="$PQM4_ROOT/crypto_sign/$scheme"
  REL="$(python3 -c 'import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))' "$SRC" "$PQM4_ROOT/crypto_sign")"
  rm -rf "$DST"
  ln -s "$REL" "$DST"
  echo "Linked $DST -> $REL"
done
