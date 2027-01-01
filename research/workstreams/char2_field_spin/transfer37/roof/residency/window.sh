#!/bin/bash
source ../shared/guard.sh > window.info
export A=$PWD SRC=$PWD/../source
sha256sum --quiet -c build.sha256
sed -e 's/n:{4,16}/n:{2,4,8}/' -e 's/for(int m=0;m<8;++m)/for(int m:{0,1,2,3,7})/' \
    -e 's/if(n==-1)/if(kind==2)/' -e 's/rep=-3/rep=-24/' probe.cpp > window.cpp
sed -e 's/probe.cpp/window.cpp/' -e 's/-o "$1"/-o window/' flags.sh > window-flags.sh
bash window-flags.sh wide
sha256sum window window.cpp window-flags.sh > window.sha256
while read -r args;do
    echo "args $args"
    timeout 150 ./window $args
done < window.in > window.log
tail -1 window.log
