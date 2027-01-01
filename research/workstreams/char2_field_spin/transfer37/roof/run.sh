#!/bin/bash
source guard.sh > "$1.info"
while read -r args;do
    if [[ -n "$args" ]];then
        echo "args $args"
        timeout 120 ./wide $args
    fi
done < "$1.in" > "$1.log"
