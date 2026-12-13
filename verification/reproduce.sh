#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p rerun
jobs=${JOBS:-1}
flags=(-std=c++17 -O3 -march=native)
if [[ "$(uname -m)" == x86_64 ]] && g++ -mprefer-vector-width=512 -x c++ -E /dev/null >/dev/null 2>&1; then
  flags+=(-mprefer-vector-width=512)
fi
for prog in unified classes boxes; do
    g++ "${flags[@]}" "$prog.cpp" -o "rerun/$prog"
done
./rerun/unified >rerun/unified.log
cmp unified.log rerun/unified.log
./rerun/classes >rerun/class_sizes.log 2>rerun/class_intervals.csv
cmp class_intervals.csv rerun/class_intervals.csv
python3 verify_intervals.py >rerun/verify_intervals.log
cmp verify_intervals.log rerun/verify_intervals.log
cmp class_sizes.log rerun/class_sizes.log
python3 principal.py >rerun/principal.log
cmp principal.log rerun/principal.log
python3 verifyclasses.py >rerun/classes.log
cmp classes.log rerun/classes.log
python3 star.py >rerun/star.log
cmp star.log rerun/star.log
python3 example391.py >rerun/example391.log
cmp example391.log rerun/example391.log
python3 check_constants.py >rerun/constants.log
cmp constants.log rerun/constants.log
cat rerun/constants.log
python3 replay.py -j "$jobs" --exe ./rerun/boxes --output rerun/checked
echo "Full recomputation passed."
