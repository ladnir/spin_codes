#!/bin/bash
set -euo pipefail
ulimit -v 4194304
ulimit -f 16384
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark spin-char2-benchmark; do
    exec {fd}>"/tmp/$lock.lock"
    flock -w 20 "$fd"
done
if [ "$(df -B1 --output=avail . | tail -1)" -lt 21491613696 ]; then
    echo "Not enough free space" >&2
    exit 1
fi
cpu=${CPU:-2}
hostname; date -u; uptime; g++-15 --version | head -1
lscpu | grep -E 'Model name|Thread|boost|L3 cache'
echo "cpu $cpu"; sha256sum "$1" base.inc
cmd=(taskset -c "$cpu" "./$1")
shift
while read -r line; do
    [ -n "$line" ] || continue
    echo "args $line"
    "${cmd[@]}" $line
done < "$A/$1"
date -u
