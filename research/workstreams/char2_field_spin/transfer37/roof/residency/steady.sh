#!/bin/bash
source ../shared/guard.sh > steady.info
export A=$PWD SRC=$PWD/../source
sha256sum --quiet -c build.sha256
sed -e 's/probe.cpp/steady.cpp/' -e 's/ probe.S / /' -e 's/-o "$1"/-o steady/' flags.sh > steady-flags.sh
bash steady-flags.sh wide
sha256sum steady steady.cpp steady-flags.sh > steady.sha256
while read -r args;do
    echo "args $args"
    timeout 120 ./steady $args
done < steady.in > steady.log
tail -1 steady.log
