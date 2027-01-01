set -euo pipefail
export TMPDIR=$PWD
prefix=${1:-base}
mkdir "$prefix"
source guard.sh >"$prefix/iso.host"
# Reuse a single driver and exactly the same instruction offsets for all arms.
sed -e 's/!diagnostic\[id\]/false/g;s/!diagnostic\[k\]/false/g' -e '/Trial(4096,s).test/c\        Trial t(4096,s);if(argc==5)memset(t.indices.p,0,t.N*2);t.test(s,atoi(argv[1]),atoi(argv[2]));break;' trial.cpp >iso.cpp
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 -c iso.cpp
for m in full d r x r6 k6 both l1 again;do
  python3 -B isolate.py "$m" >iso.S
  if test "$prefix" = shifted; then sed -i '0,/^\.text$/{/^\.text$/a .balign 64\n.space 2304
}' iso.S;fi
  g++-15 iso.o drive.S base.S final.S iso.S -o iso
  objdump -Mintel -d iso|grep -E '^[0-9a-f]+ <scan_[0-9]+>:' >"$prefix/$m.addr"
  cmp "$prefix/full.addr" "$prefix/$m.addr"
  extra=""
  if test "$m" = x;then extra=1;fi
  timeout 50 ./iso 12 10 113 $extra |sed 's/pair_b3_d1_v4_r3_p130_s11_e2_g24_o4_tern_l56_t2_u0_//g' >"$prefix/$m.txt"
  python3 -B stats.py "$prefix/$m.txt" cy dram_demand |awk -v m=$m 'NR>1&&$1!="ref"{printf "%s=%s ",$1,$7}END{print m}'
done
