#!/bin/bash
# Run from this directory on a quiet Peach host. Argument is the verified
# previous outer benchmark record, REPO names the clone with the pinned commit.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
echo "8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c  $1" | sha256sum -c -
record=$(realpath "$1")
root=$(mktemp -d /tmp/hier37.XXXXXXXX)
echo "Verify and preserve your results off-host before clearing $root"
mkdir "$root"/{source,tests}
cp "$a"/{*.sh,*.cpp,*.py,*.in,*.h} "$root/tests/"
git -C "$REPO" archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
cd "$root"
tar -xzf "$record" tune shared pressure epoch sources.sha256 SHA256SUMS
(cd source; sha256sum -c --quiet ../sources.sha256)
grep -E '  (tune|shared|epoch|pressure)/' SHA256SUMS | sha256sum --quiet -c -
cd tests
for job in encode band replay layout service;do bash "$job.sh";done
cp confirm.in ../tune/
(cd ../tune; timeout 100 bash run.sh confirm; python3 -B verify.py sweep planes confirm > final.txt)
bash pair.sh
bash ring.sh
python3 -B summarize.py > summary.txt
