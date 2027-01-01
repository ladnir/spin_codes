#!/bin/bash
source ../shared/guard.sh > after.info
export A=$PWD SRC=$PWD/../source
sha256sum --quiet -c build.sha256
# Use the exact eight 4-row arms, and the continuous descriptor control.
# Repeat the actual producer for every scan. Extend warmup to 12 encodes.
sed -e 's/n:{4,16}/n:{4}/' -e 's/if(n==-1)/if(kind==2)/' -e 's/rep=-3/rep=-12/' probe.cpp > after.cpp
sed -e 's/probe.cpp/after.cpp/' -e 's/-o "$1"/-o after/' flags.sh > after-flags.sh
bash after-flags.sh wide
sha256sum after after.cpp after-flags.sh > after.sha256
while read -r args;do
    echo "args $args"
    timeout 120 ./after $args
done < after.in > after.log
tail -1 after.log
