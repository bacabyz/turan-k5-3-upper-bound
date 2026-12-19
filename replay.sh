#!/usr/bin/env bash
# Full replay in a new directory. Requires a Linux x86-64 host with BMI2 and POPCNT.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd -P)
cd "$root"
export PYTHONOPTIMIZE=0
python -c 'import sys,numpy; assert sys.version_info >= (3,10) and __debug__'
(cd cert && sha256sum -c SHA256SUMS)
(cd audit && sha256sum -c SHA256SUMS)
if (( $# > 1 )); then echo 'Usage: bash replay.sh [new-output-directory]' >&2; exit 2; fi
if (( $# == 1 )); then
  mkdir -- "$1"
  out=$(cd "$1" && pwd -P)
else
  out=$(mktemp -d "$root/replay-XXXXXXXX")
fi
printf 'Saving replay outputs under %s\n' "$out"
cert="$root/cert"
stage="$out/stage"
JOBS="${JOBS:-2}" bash "$cert/cold.sh" "$stage" | tee "$out/cold.log"
grep -Fxq 'COLD PASS' "$out/cold.log"
(
  cd "$root/audit"
  bash run4.sh "$cert" | tee "$out/keys.log"
  python -B independent.py "$cert" "$stage/near.bin" | tee "$out/independent.log"
  python -B verify5.py "$cert" "$stage/replay.log" "$stage/near.bin" | tee "$out/transfer.log"
)
grep -q '^ALL NEAR EXACT MATCH 4530 ' "$out/independent.log"
cmp "$root/audit/transfer.log" "$out/transfer.log"
grep -Fq 'exact upper 755308486127/1000000000000 0.755308486127' "$out/transfer.log"
echo 'Full replay PASS'
