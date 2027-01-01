#!/bin/bash
source ../shared/guard.sh > "$1.info"
ulimit -c 0
sha256sum --quiet -c build.sha256
while read -r args;do
    echo "args $args"
    timeout 180 ./wide $args
done < "$1.in" > "$1.log"
python3 -B verify.py "$1" > "$1.txt"
tail -1 "$1.txt"
