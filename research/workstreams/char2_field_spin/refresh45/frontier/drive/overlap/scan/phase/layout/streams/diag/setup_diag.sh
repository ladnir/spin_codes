set -euo pipefail
bash setup.sh
python3 -B emit_layout.py release >rotated.S
python3 -B streams.py release t1_b2_f12_batch >output.S
g++-15 -c rotated.S output.S
