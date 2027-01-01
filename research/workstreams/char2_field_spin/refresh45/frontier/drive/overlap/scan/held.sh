set -euo pipefail
source guard.sh >held.host
sha256sum --quiet -c c3/build
sha256sum --quiet -c profile.build
timeout 150 ./compare 2017 3301 4099 >held.log
python3 -B confirm.py held.log |tee held.stats
