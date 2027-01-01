set -euo pipefail
export TMPDIR=$PWD
source guard.sh >diag.host
sed '/^int main(/,$d' measure.cpp >trial.inc
python3 -B emit16.py 512 128 >base.S
python3 -B emit438.py >drive.S
python3 -B emit_mix.py >final.S
python3 -B gen.py release >scan.S 2>scan.model
v=pair_b3_d1_v4_r3_p130_s11_e2_g24_o4_tern_l56_t2_u0
args=()
for i in 0 16 24 32 48 52 56 57 58 59 60 61 62 63;do args+=("${v}_pad$i");done
args+=("${v}_ahead1")
python3 -B gen.py ref "${args[@]}" >diag.S 2>diag.model
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 trial.cpp base.S drive.S final.S diag.S -o diag
sha256sum trial.inc base.S drive.S final.S scan.S diag.S diag variants.h cases.inc >diag.build
for id in 3 4 6 1 0 5 7 8 9 2; do
  timeout 60 ./diag 16 $((id+3)) 113 |sed "s/${v}_//g" >diag$id.log
done
