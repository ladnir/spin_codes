#!/bin/bash
source ../shared/guard.sh > replay.info
export A=$PWD SRC=$PWD/../source
sed '/^struct Profile/,$d;s/"counters.h"/"measure.h"/' ../tune/bench.cpp > prelude.h
echo 'template<int n>struct ScanPrefix;' >> prelude.h
for n in 0 2 4 6 7 8;do
    r=$((1<<n))
    sed -e "s/shl r11, 8/shl r11, $n/" -e "s/scanPad38/scanCount$r/g" ../tune/outer_scanPad38.S > "count$r.S"
    echo "extern \"C\" Inner scanCount$r;template<>struct ScanPrefix<$r>{static constexpr auto fn=&scanCount$r;};" >> prelude.h
done
sed -e 's|"$A/bench.cpp".* -o |"$A/replay.cpp" -I../shared -I../tune ../tune/gen_p3.S ../tune/outer_mix_input1_1_128.S ../tune/outer_mix_nt_1_128.S ../tune/outer_scanPad38.S count*.S -o |' ../tune/flags.sh > flags.sh
bash flags.sh wide
sha256sum wide prelude.h count*.S > replay.sha256
timeout 140 ./wide > replay.log
grep '^#' replay.log
wc -l replay.log
