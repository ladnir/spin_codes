#!/bin/bash
source ../shared/guard.sh > cached.info
export A=$PWD SRC=$PWD/../source
# Change only scratch stores and their tile/fence. The final matrix remains streamed.
for f in gen_m*.S;do sed 's/vmovntdq/vmovdqa64/g' "$f" > "cached_$f"; done
sed -e 's/i+=32)/i+=4)/g' -e 's/g<i+32/g<i+4/g' -e 's/    _mm_sfence();//' bench.cpp > cached.cpp
sed -e 's|bench.cpp|cached.cpp|' -e 's|gen_\*.S|gen_p*.S gen_s*.S cached_gen_m*.S|' -e 's|-o "\$1"|-o cached|' flags.sh > cached-build.sh
bash cached-build.sh wide
sha256sum cached cached.cpp cached_gen_m*.S > cached.sha256
while read -r args; do echo "args $args"; timeout 90 ./cached $args; done < cached.in > cached.log
