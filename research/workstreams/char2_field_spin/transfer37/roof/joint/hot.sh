#!/bin/bash
source ../shared/guard.sh > hot.info
export A=$PWD SRC=$PWD/../source
sed '/^struct Profile/,$d' ../final/bench.cpp > prelude.h
echo 'template<int id,int n>struct Piece;' > short.h
for bits in 2 6 8;do
    n=$((1<<bits))
    for i in 0 2 3 4;do
        tag=piece_${n}_${i}
        sed -e "s/shl r11, 8/shl r11, $bits/" -e "s/joint$i/$tag/g" "../final/gen_j$i.S" > "$tag.S"
        echo "extern \"C\" Inner $tag;template<>struct Piece<$i,$n>{static constexpr auto fn=&$tag;};" >> short.h
    done
done
sed -e 's|"$A/bench.cpp".* -o |"$A/hot.cpp" -I../shared -I../final ../final/gen_p3.S ../final/outer_mix_input1_1_128.S ../final/outer_mix_nt_1_128.S piece_*.S -o |' ../tune/flags.sh > flags.sh
bash flags.sh wide
sha256sum wide *.h *.S > hot.sha256
timeout 100 ./wide > hot.log
tail -1 hot.log
