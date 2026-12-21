#!/usr/bin/env bash
# Run from an empty results directory. Supply absolute paths to the stock
# libOTe executable, patched libOTe executable and patched spin_pipeline.
set -euo pipefail
stock=${1:?stock frontend_libOTe}
fixed=${2:?patched frontend_libOTe}
pcs=${3:?patched spin_pipeline}
for exe in "$stock" "$fixed" "$pcs"; do test -x "$exe"; done
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark;do
 exec {fd}>"/tmp/$lock.lock"
 flock -n "$fd"
done
export RAYON_NUM_THREADS=1 FLOCK_VERIFY_THREADS=1 FLOCK_ALLCORE=0

mkdir ot controls
sha256sum "$stock" "$fixed" "$pcs" >executables.sha256
for prefix in reg sta;do
 args=()
 if [[ $prefix == reg ]];then args+=(-regular);fi
 for e in 18 20;do
  for tag in stock fixed;do
   taskset -c 15 "${!tag}" -spinOtBench "${args[@]}" -logN "$e" -check >"ot/$tag-$prefix-$e.check" 2>&1
   grep -q 'correctness: passed' "ot/$tag-$prefix-$e.check"
  done
  cmp "ot/stock-$prefix-$e.check" "ot/fixed-$prefix-$e.check"
 done
done
run() {
 local policy=$1 shape=$2 pass=$3
 local out=controls/$shape-1-$policy-$pass.log
 taskset -c 15 "$pcs" --case "$shape" --profile turbo --lanes 1 --method baseline \
   --operation pcs-profile --fold-schedule 12 --gather-schedule 6 --hash-schedule 5 \
   --huge-pages 1 --output-stores "$policy" --iterations 1 --samples 7 >"$out" 2>&1
 python3 - "$out" <<'PY'
import json, statistics, sys
rows = [json.loads(line) for line in open(sys.argv[1]) if line.startswith('{"kind":"measurement"')]
assert len(rows) == 7 and all(r['verified'] for r in rows)
print(sys.argv[1], statistics.median(r['elapsed_ns'] for r in rows) / 1e6)
PY
}
for p in 1 2 3;do
 order=(stock fixed)
 if ((p==2));then order=(fixed stock);fi
 for e in 18 20;do
  for prefix in reg sta;do
   for type in nt nt_paired;do
    args=(-nt)
    if [[ $prefix == reg ]];then args+=(-regular);fi
    if [[ $type == nt_paired ]];then args+=(-paired);fi
    for tag in "${order[@]}";do
     ot=$stock
     if test "$tag" = fixed;then ot=$fixed;fi
     f=ot/${tag}_${prefix}_${type}_$e-$p.jsonl
     taskset -c 15 "$ot" -spinOtBench -trials 101 -logN "$e" "${args[@]}" >"$f" 2>&1
     grep -q '"initial_hashed_ots_verified":true' "$f"
     if [[ $type == nt_paired ]];then grep -q '"all_batches_verified":true' "$f";fi
    done
   done
  done
  echo ot pass=$p log=$e $(date -u)
 done
done
for c in square rect;do
 for s in streaming fresh staged;do run "$s" "$c" 1;done
done
for c in rect square;do
 for s in staged fresh streaming;do run "$s" "$c" 2;done
done
sha256sum -c --quiet executables.sha256
