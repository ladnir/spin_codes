#!/bin/bash
source ../shared/guard.sh > ring.info
export A=$PWD SRC=$PWD/../source
python3 -B pipe.py
sed 's/pair.S -o pair/ring.S -o ring/' pair-flags.sh > ring-flags.sh
bash ring-flags.sh wide
sha256sum ring ring.S > ring.sha256
timeout 150 ./ring > ring.log
tail -1 ring.log
wc -l ring.log
