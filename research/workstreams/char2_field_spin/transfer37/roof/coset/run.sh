#!/bin/bash
source ../shared/guard.sh > "$1.info"
sha256sum -c --quiet generated.sha256
while read -r args;do
    if [[ -n "$args" ]];then
        echo "args $args"
        timeout 120 ./wide $args
    fi
done < "$1.in" > "$1.log"
