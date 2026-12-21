#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
R=$PWD
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark;do
 exec {fd}>"/tmp/$lock.lock"
 flock -n "$fd"
done
test "$(cat hc.exit)" = 0
test "$(cat cpp2.exit)" = 0
test "$(grep -c reference_ok encoder-check.log)" = 5
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
test "$(cat /sys/devices/system/cpu/cpu15/cpufreq/scaling_max_freq)" = 4500000
export RAYON_NUM_THREADS=1 FLOCK_VERIFY_THREADS=1 FLOCK_ALLCORE=0
PCS=$R/hypercat/exploration/haraka-commit-bench/target/release/spin_pipeline
FL=$R/flock-target/release/hypercat-flock
OT=$R/libote/out/build/linux/frontend/frontend_libOTe
mkdir -p results
sha256sum "$PCS" "$FL" "$OT" forward cmp_bench turbo_transpose_bench build/libspin.a spin.tar >results/bin.sha256
for exe in "$PCS" "$FL" "$OT" ./forward;do
 nm "$exe" >"results/$(basename "$exe").nm"
 grep -m 1 -E 'spin_(reverse|inner|outer)|spin.*(Avx512|PacketFast)' "results/$(basename "$exe").nm" |cut -c1-120 || true
done
date -u
quiet() {
 local since=$SECONDS
 while (( SECONDS - since < 60 ));do
  if top -bn2 -d2 -w 250 | awk '/^top -/{f++} f==2 && $1~/^[0-9]+$/ && $9+0>25 && $12!~/^(top|kworker)/ {print $12,$9; found=1} END{exit !found}';then since=$SECONDS;fi
  sleep 1
 done
}
apps() {
 quiet
 : >results/noise
 (while true;do top -bn2 -d1 -w 250 | awk '/^top -/{f++} f==2 && $1 ~ /^[0-9]+$/ && $9+0>25 && $12 !~ /^(spin_pipeline|hypercat-floc|top|kworker)/ {print $12, $9}' >>results/noise; done) &
 monitor=$!
 trap 'kill "$monitor" 2>/dev/null || true' EXIT
 for pass in 1 2; do
  for C in square rect;do
   echo "pcs pass=$pass case=$C $(date -u)" >&2
   taskset -c 15 "$PCS" --case "$C" --profile turbo --lanes 1 --method baseline --operation pcs-profile --fold-schedule 12 --gather-schedule 6 --hash-schedule 5 --huge-pages 1 --output-stores streaming --iterations 1 --samples 7 >"results/pcs-$C-p$pass.log" 2>&1
   grep -E '"kind":"(measurement|validation)"' "results/pcs-$C-p$pass.log"
  done
  for L in 14 16;do
   echo "flock pass=$pass log=$L $(date -u)" >&2
   taskset -c 15 "$FL" spin "$L" 9 "$R/results/flock-$L-p$pass.csv" >"results/flock-$L-p$pass.log" 2>&1
  done
 done
 kill "$monitor" 2>/dev/null || true
 wait "$monitor" || true
 trap - EXIT
 test ! -s results/noise
 echo HCDONE
}
ots() {
 for prefix in reg sta;do
  args=()
  if [[ $prefix == reg ]];then args+=(-regular);fi
  for e in 18 20;do
   taskset -c 15 "$OT" -spinOtBench "${args[@]}" -logN "$e" -check >"results/$prefix-$e.check" 2>&1
   grep 'correctness: passed' "results/$prefix-$e.check"
  done
 done
 for p in 1 2 3;do
  for e in 13 14 15 16 17 18 20;do
   cases=(nt)
   if ((e>=18));then cases+=(cached nt_consume cached_consume nt_paired);fi
   for type in "${cases[@]}";do
    for prefix in reg sta;do
     args=()
     if [[ $prefix == reg ]];then args+=(-regular);fi
     if [[ $type == nt* ]];then args+=(-nt);fi
     if [[ $type == *consume ]];then args+=(-consume);fi
     if [[ $type == *paired ]];then args+=(-paired);fi
     f=results/${prefix}_${type}_$e-$p.jsonl
     taskset -c 15 "$OT" -spinOtBench -trials 101 -logN "$e" "${args[@]}" >"$f" 2>&1
     grep -q '"initial_hashed_ots_verified":true' "$f"
    done
   done
   echo "ot pass=$p log=$e $(date -u)"
  done
 done
}
encoders(){
 for k in 65536 262144 1048576 4194304;do
  for p in 1 2 3;do
   for mode in info tout tin fwd;do
    taskset -c 15 ./forward "$k" "$mode" 101 >"results/forward-$k-$mode-$p"
   done
   if ((k<=1048576));then
    for mode in tout tin fwd;do
     taskset -c 15 ./cmp_bench "$k" "$mode" 101 >"results/cmp-$k-$mode-$p"
    done
   fi
  done
  echo "forward $k $(date -u)"
 done
 echo pass,mode,K,seed,calls,median_us,p10_us,p90_us,checksum >results/transpose.csv
 calls=(2001 2001 1001 301 101 31 11)
 for i in {0..6};do
  k=$((1<<(14+i*2)))
  for p in 1 2;do
   seeds=(113 211 2027 7919)
   if ((p==2));then seeds=(7919 2027 211 113);fi
   for s in "${seeds[@]}";do
    printf '%s,' "$p" >>results/transpose.csv
    taskset -c 15 ./turbo_transpose_bench "$k" "$s" "${calls[i]}" >>results/transpose.csv
   done
  done
  echo "transpose $k $(date -u)"
 done
}
for part in "$@";do
 case "$part" in
  apps) apps >results/final.out;;
  ot) ots;;
  encoders) encoders;;
  *) exit 2;;
 esac
 echo "completed $part $(date -u)"
done
sha256sum -c --quiet results/bin.sha256
echo COMPLETE
