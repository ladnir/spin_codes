set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
source guard.sh >"$1.host"
label=$1
reps=$2
shift 2
for geo in "$@";do
    o=${geo%_*}
    w=${geo#*_}
    prefix="$label.$geo"
    python3 -B emit16.py "$o" "$w" >"$prefix.S"
    timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DREGIONS="$o" -DWIDTH="$w" measure.cpp "$prefix.S" -o "$prefix.exe"
    sha256sum emit16.py packed16.h dense.h measure.cpp field.h oracle.h "$prefix.S" "$prefix.exe" >"$prefix.build"
    timeout 220 "./$prefix.exe" "$reps" dense >"$prefix.log"
    echo "$prefix"
    grep checked "$prefix.log"
    if (( reps ));then python3 -B push/stats.py "$prefix.log" | tee "$prefix.stats";fi
done
