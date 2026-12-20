#!/bin/bash
# Usage: ./safe_run.sh <workers> "<matlab command>" <logname> [cpu list]
# Runs MATLAB with a memory cap, logs temperature and free memory, and stops
# only this job when the CPU stays above 95 C or free memory falls below 4 GB.
cd "$(dirname "$0")"; export ISAC_WORKERS=$1; U=isac_$$; LOG=../results/$3
CPUS=${4:-0-$(( $(nproc)-1 ))}
systemd-run --user --scope --quiet --unit=$U -p MemoryMax=22G -p MemorySwapMax=0 taskset -c $CPUS nice -n 10 \
    "${MATLAB:-$HOME/matlab/bin/matlab}" -batch "$2" > "$LOG.log" 2>&1 & P=$!
Z=$(for h in /sys/class/hwmon/hwmon*; do [ "$(cat $h/name)" = coretemp ] && echo $h/temp1_input; done | head -1)
hot=0; echo "time,temp_C,avail_MB" > "$LOG.mon.csv"
while kill -0 $P 2>/dev/null; do
    T=$(( $(cat $Z) / 1000 )); M=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
    echo "$(date +%T),$T,$M" >> "$LOG.mon.csv"; sync "$LOG.mon.csv"
    [ $T -ge 95 ] && hot=$((hot+1)) || hot=0
    if [ $hot -ge 3 ] || [ $M -lt 4000 ]; then
        echo "STOPPED BY GUARD: $T C, $M MB free" | tee -a "$LOG.log"; systemctl --user stop $U.scope; break
    fi
    sleep 2
done
wait $P; echo "exit $?"; awk -F, 'NR>1{if($2>t)t=$2; if(m==""||$3<m)m=$3} END{print "max temp",t,"C, min free",m,"MB"}' "$LOG.mon.csv"
