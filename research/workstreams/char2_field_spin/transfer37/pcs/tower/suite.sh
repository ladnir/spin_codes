#!/bin/bash
set -euo pipefail
ulimit -c 0
for pass in 1 2 3; do
    case $pass in
      1) lengths="16 18 20"; arms="gf t10 fastspin t1 spin";;
      2) lengths="20 16 18"; arms="spin t1 fastspin t10 gf";;
      3) lengths="18 20 16"; arms="fastspin gf spin t10 t1";;
    esac
    args=()
    for k in $lengths; do
        for arm in $arms; do args+=("$arm" "$k" 4 "$pass"); done
    done
    timeout 180 bash run.sh "pass$pass" "${args[@]}" >"pass$pass.log" 2>&1 || { tail -10 "pass$pass.log"; exit 1; }
    echo "Finished $pass"; grep -c '^row,' "pass$pass.log"
done
