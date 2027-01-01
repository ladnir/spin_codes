#!/bin/bash
source ../shared/guard.sh > "$1.info"
ulimit -c 0
sha256sum --quiet -c build.sha256
while read -r args;do
    echo "args $args"
    timeout 180 ./wide $args
done < "$1.in" > "$1.log"
tail -2 "$1.log"
