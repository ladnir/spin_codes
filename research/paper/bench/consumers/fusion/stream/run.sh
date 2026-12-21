#!/usr/bin/env bash
set -euo pipefail
test ! -e low
bash prepare.sh
python3 inject.py
python3 build.py
bash audit.sh
echo 0 >audit.exit
bash measure.sh
echo 0 >timed.exit
bash wall.sh
echo 0 >concurrent.exit
bash pcheck.sh
echo 0 >pcheck.exit
bash confirm.sh
