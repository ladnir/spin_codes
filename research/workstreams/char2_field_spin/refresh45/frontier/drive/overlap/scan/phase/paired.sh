set -euo pipefail
export TMPDIR=$PWD
source guard.sh >paired.host
for m in full both; do
    python3 -B isolate.py "$m" >paired.S
    g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 trial.cpp base.S drive.S final.S paired.S -o "test$m"
    objdump -Mintel -d "test$m"|grep -E '^[0-9a-f]+ <scan_[0-9]+>:' >"$m.loc"
    cmp full.loc "$m.loc"
done
for i in 1 2 3 4; do
    order="full both"
    if ((i%2==0));then order="both full";fi
    for m in $order;do
        timeout 45 "./test$m" 10 10 113 |sed 's/pair_b3_d1_v4_r3_p130_s11_e2_g24_o4_tern_l56_t2_u0_//g' >"p$i$m.log"
    done
done
python3 -B slow.py p[1-4]*.log
