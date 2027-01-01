#!/bin/bash
# REPO contains the pinned commit. $1 is the earlier outer archive.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
echo "8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c  $1" | sha256sum -c -
record=$(realpath "$1")
root=$(mktemp -d /tmp/joint37.XXXXXXXX)
echo "Verify and preserve results off-host before clearing $root"
mkdir "$root"/{source,hot}
git -C "$REPO" archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
cd "$root"
tar -xzf "$record" tune shared pressure epoch sources.sha256 SHA256SUMS
(cd source; sha256sum -c --quiet ../sources.sha256)
grep -E '  (tune|shared|epoch|pressure)/' SHA256SUMS | sha256sum --quiet -c -
for s in lead phase lanes pins indexed timing combo carry final cache; do
    mkdir "$s"
    cp "$a"/{build.sh,joint.py,search.py,model.py,"$s.in"} "$s/"
    (cd "$s"
     timeout 120 bash build.sh "$s"
     timeout 250 bash run.sh "$s"
     python3 -B verify.py "$s" > summary.txt)
done
cp "$a"/{planes.in,repeat.in} final/
cp "$a"/{hot.sh,hot.cpp} hot/
(cd final; timeout 180 bash run.sh planes)
(cd hot; timeout 140 bash hot.sh)
(cd final; timeout 150 bash run.sh repeat; python3 -B verify.py final planes repeat > all.txt)
python3 -B "$a/report.py" > result.txt
cat result.txt
