#!/bin/bash
# Call on Peach with two Git clones followed by the three prior Peach records.
set -euo pipefail
umask 077
here=$(realpath "$(dirname "$0")")
repo=$(realpath "$1")
hypercat=$(realpath "$2")
outer=$(realpath "$3")
cosets=$(realpath "$4")
spacing=$(realpath "$5")
test "$(df -B1 --output=avail /tmp |tail -1)" -gt 21600000000
echo "8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c  $outer" | sha256sum -c -
echo "b7562f5fe534f06469f6fd617902df3c1b04bfdde9dcd044133ed17264a1e70e  $cosets" | sha256sum -c -
echo "2b88fda2f55ad3baacb32119121a3e49e53e540d892a8e7fed4bad5367daef88  $spacing" | sha256sum -c -
root=$(mktemp -d /tmp/tower37.XXXXXXXX)
echo "Preserve and verify the run off-host before clearing $root"
cd "$root"
mkdir hc source
hc_rev=dc4574185526051c95eec86b7fd07c3c8f5f7b12
git -C "$hypercat" archive "$hc_rev" Cargo.lock Cargo.toml hypercat/Cargo.toml hypercat/build.rs hypercat/native hypercat/src | tar -xf - -C hc
git -C "$hypercat" show "$hc_rev:exploration/haraka-commit-bench/src/bin/spin_pipeline.rs" >spin_pipeline.rs
git -C "$repo" archive 885e4bce24e04a95757ad311d25818642b5bacff spin | tar -xf -
git -C "$repo" archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C source
tar -xzf "$outer" tune/gen_p3.S tune/outer_mix_cache1_1_128.S tune/outer_mix_wb_1_128.S tune/outer_scanPad1.S tune/map.inc shared/split.h shared/table.h shared/guard.sh
tar -xzf "$cosets" check/pipe.S
tar -xzf "$spacing" confirmrun/lanes.S confirmrun/outer.h confirmrun/flags.sh confirmrun/map.inc confirmrun/wrap.h confirmrun/decl.h sources.sha256
sha256sum tune/* shared/* confirmrun/* check/* sources.sha256 >inherited.sha256
find hc spin source -type f -print0|LC_ALL=C sort -z|xargs -0 sha256sum >original.sha256
sha256sum spin_pipeline.rs >>original.sha256
(cd source; sha256sum --quiet -c ../sources.sha256)
cp "$here"/../{Cargo.pcs.lock,build.sh,env.sh,gf37.cpp,native.sh,pcs37.rs,prepare.py,run.sh} .
sha256sum Cargo.pcs.lock build.sh env.sh gf37.cpp native.sh pcs37.rs prepare.py run.sh >parent.sha256
cp "$here"/{tower.py,fold.h,compile.sh,emit.py,suite.sh,report.py} .
python3 -B prepare.py
cp Cargo.pcs.lock hc/Cargo.lock
python3 -B tower.py
bash compile.sh
timeout 550 bash suite.sh
python3 -B report.py | tee results.txt
