#!/bin/bash
# Restart Boreas curl download with given parallelism (default 12); kills old curl workers first.
cd /home/lbb/container_home/lio/work/download-tools
for p in $(pgrep -u lbb -x curl); do grep -q boreas /proc/$p/cmdline 2>/dev/null && kill $p; done
sleep 2
n=1; while [ -e get_boreas.run$n.log ]; do n=$((n+1)); done; mv get_boreas.log get_boreas.run$n.log
BOREAS_PAR=${1:-12} nohup bash get_boreas_curl.sh > get_boreas.log 2>&1 < /dev/null &
