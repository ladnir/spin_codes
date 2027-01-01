#!/bin/bash
set -euo pipefail
ulimit -c 0
# Three independently launched, counterbalanced process passes. Each process
# first validates an untimed warmup, then makes five full verified openings.
for pass in 1 2 3; do
    case $pass in
      1) lengths="16 18 20"; arms="gf spin bits";;
      2) lengths="20 16 18"; arms="spin bits gf";;
      3) lengths="18 20 16"; arms="bits gf spin";;
    esac
    args=()
    for k in $lengths; do
        for arm in $arms; do args+=("$arm" "$k" 5 "$pass"); done
    done
    timeout 155 bash run.sh "pass$pass" "${args[@]}" >"pass$pass.log" 2>&1 || { tail -12 "pass$pass.log"; exit 1; }
    echo "Finished $pass"; grep -c '^row,' "pass$pass.log"
done
