#!/usr/bin/env bash
# 全局 LIO 并发闸门（宿主机与 lio-lab 容器内均可用，槽位文件放在仓库内以便共享）。
# 用法: scripts/common/slot.sh <命令> [参数...]
#   取得一个空闲槽位，并等到 MemAvailable >= SLOT_MIN_MEM_MIB 且全机 LIO 进程数 < SLOT_MAX_PROCS，
#   再运行命令；命令结束（含失败）时自动释放槽位，返回命令的退出码。
# 环境变量: SLOT_MAX (默认 6 个槽), SLOT_MIN_MEM_MIB (默认 6144), SLOT_MAX_PROCS (默认 8)
set -u
here=$(cd "$(dirname "$0")/../.." && pwd)
dir="$here/.slots"; mkdir -p "$dir"
max=${SLOT_MAX:-6}; minmem=${SLOT_MIN_MEM_MIB:-6144}; maxp=${SLOT_MAX_PROCS:-8}
[ $# -ge 1 ] || { echo "usage: $0 <cmd...>" >&2; exit 2; }
memavail() { awk "/MemAvailable/{print int(\$2/1024)}" /proc/meminfo; }
nlio() { local n; n=$(pgrep -x -c "fastlio_mapping|dlio_odom_node|rko_lio_node|lio_sam_mapOpt" 2>/dev/null); echo ${n:-0}; }
while true; do
  exec 8>"$dir/admit.lock"; flock 8
  for i in $(seq 0 $((max-1))); do
    exec 9>"$dir/slot$i.lock"
    if flock -n 9; then
      if [ "$(memavail)" -ge "$minmem" ] && [ "$(nlio)" -lt "$maxp" ]; then
        echo "[slot] got slot$i mem=$(memavail)MiB lio=$(nlio)" >&2
        "$@" &
        pid=$!; sleep 15; flock -u 8; exec 8>&-
        wait $pid; rc=$?; flock -u 9; exit $rc
      fi
      flock -u 9; break
    fi
    exec 9>&-
  done
  flock -u 8; exec 8>&-
  sleep 10
done
