#!/bin/bash
source ../shared/guard.sh > "$1.info"
sha256sum --quiet -c build.sha256
while read -r args;do
    echo "args $args"
    timeout 160 ./wide $args
done < "$1.in" > "$1.log"
python3 -B verify.py "$1" > "$1.txt"
tail -1 "$1.txt"
awk '$7==2' "$1.txt"|sort -k9,9n |head -6 || true
