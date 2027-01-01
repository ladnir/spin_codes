set -euo pipefail
export TMPDIR=$PWD
source guard.sh >setup.host
sed '/^int main(/,$d' measure.cpp >trial.inc
python3 -B emit16.py 512 128 >base.S
python3 -B emit438.py >drive.S
python3 -B emit_mix.py >final.S
python3 -B gen.py release >scan.S 2>scan.model
python3 -B tune.py release keep_perm_w4_s15 >phase.S
python3 -B spread.py release 0_20_3_2_0_8 >spread.S
sha256sum trial.inc base.S drive.S final.S scan.S phase.S spread.S >setup.build
timeout 120 g++-15 -c base.S drive.S final.S scan.S phase.S spread.S
