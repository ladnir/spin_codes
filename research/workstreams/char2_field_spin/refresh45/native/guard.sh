set -euo pipefail
umask 077
ulimit -v 5200000
ulimit -f 49152
export LC_ALL=C
test "$(df -B1 --output=avail .|tail -1)" -gt 21491613696
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark spin-char2-benchmark; do
    exec {fd}>"/tmp/$lock.lock"
    flock -w 15 "$fd"
done
date -u; hostname; uptime; ps -eo comm,pcpu --sort=-pcpu|head -10
lscpu | head -25
cat /sys/devices/system/cpu/cpu2/cpufreq/{scaling_governor,scaling_max_freq,scaling_cur_freq}
g++-15 --version
taskset -pc 2 $$
