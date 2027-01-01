set -euo pipefail
bash setup_diag.sh
python3 -B diag.py release d_h5_a8_b2_split1_s3_x3_end1_q22_splitq1_y1_z1_g3 >candidate.S 2>diag.model
g++-15 -c candidate.S
