set -euo pipefail
bash init.sh
python3 -B bf.py release m123_p3_l24_g20_z9 >refresh.S 2>refresh.model
g++-15 -c refresh.S
