#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ROOT=$(cd "$(dirname "$0")" && pwd)
mkdir "${1:?Give a fresh stage path}"
cd "$1"; mkdir scores
CXX=${CXX:-g++}; JOBS=${JOBS:-2}; [[ $JOBS =~ ^[1-4]$ ]]
for f in score7 idx audit_orbits; do
 "$CXX" -std=c++20 -O3 -mpopcnt -mbmi2 "$ROOT/ref/$f.cpp" -o "$f"
done
"$CXX" -std=c++20 -O3 -mpopcnt -mbmi2 -fopenmp "$ROOT/verify.cpp" -o verify
cp "$ROOT/coef.txt" coef.txt
python -B "$ROOT/ref/prepare7.py" --out gram > gram.log
seq 0 60 2101 | xargs -P "$JOBS" -n1 sh -c 'i=$0; j=$((i+60>2102?2102:i+60)); ./score7 gram "$i" "$j" "scores/$i.bin" >"scores/$i.log"'
./audit_orbits scores/*.bin > orbits.txt
python -B "$ROOT/ref/audit-inc-exc.py" orbits.txt
./idx scores index.u32 |tee idx.log
OMP_NUM_THREADS="$JOBS" ./verify coef.txt 23000000 scores gram near.bin |tee replay.log
grep -q '^EXACT max -.* violations 0 ' replay.log
python -B "$ROOT/direct.py" . 71985574398263229 53970931486816124 8900339394673660 17942103973658575 50462359943362430 |tee direct.log
echo 'COLD PASS'
