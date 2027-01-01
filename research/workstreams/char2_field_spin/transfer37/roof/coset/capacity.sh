#!/bin/bash
source ../shared/guard.sh > capacity.info
export A=$PWD SRC=$PWD/../source
sed -e 's|bench.cpp|limited.cpp|' -e 's|-o "\$1"|-o limited|' flags.sh > limited-build.sh
# Restrict the trial list before reducing the allocation, including for future input files.
sed -e 's/tmp(p.scratch())/tmp(p.scratch()\/2)/' -e '/std::string order(argv\[7\]);/a\    require(order.find_first_not_of("49bd")==std::string::npos,"requires half scratch");' bench.cpp > limited.cpp
grep -q 'requires half scratch' limited.cpp
grep -q 'tmp(p.scratch()/2)' limited.cpp
bash limited-build.sh wide
sha256sum limited limited.cpp > limited.sha256
while read -r args; do echo "args $args"; ./limited $args; done < capacity.in > capacity.log
