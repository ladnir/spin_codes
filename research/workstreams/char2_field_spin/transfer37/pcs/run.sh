#!/bin/bash
source env.sh
source shared/guard.sh >"machine-$1.txt"
exec {lock}>/tmp/hypercat-spin-brakedown-benchmark.lock
flock -w 10 "$lock"
shift
while (( $# )); do
    timeout 90 taskset -c 2 hc/target/release/pcs37 "$1" "$2" "$3" "$4"
    shift 4
done
