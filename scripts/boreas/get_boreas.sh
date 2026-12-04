#!/bin/bash
# Boreas-RT selective download (lidar, imu, applanix, calib only) via local proxy, aria2 -j 12 (proxy unstable at 20).
# Order: tunnel -> skyway -> freeway. Resumable: rerun to continue. Verifies byte counts vs S3 listing.
set -u
T=${ARIA2_TOOLS:-/home/lbb/container_home/lio/work/download-tools}
A=$T/aria2root; export LD_LIBRARY_PATH=$A/usr/lib/x86_64-linux-gnu
PX=${BOREAS_PROXY:-http://127.0.0.1:7890}
D=${BOREAS_DIR:-/mnt/sata/datasets/boreas-rt}
B=https://boreas.s3.amazonaws.com
mkdir -p $D/_lists
for SEQ in boreas-2024-12-04-14-28 boreas-2024-12-04-11-45 boreas-2025-07-18-16-24; do
  echo "=== $SEQ start $(date)"
  L=$D/_lists/$SEQ.tsv
  if [ ! -s $L ]; then
    : > $L.tmp
    for SUB in lidar imu applanix calib; do
      tok=""
      while :; do
        q="list-type=2&prefix=$SEQ/$SUB/&max-keys=1000"; [ -n "$tok" ] && q="$q&continuation-token=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1],safe=''))" "$tok")"
        x=$(curl -s --retry 5 -x $PX "$B/?$q")
        echo "$x" | python3 -c "import re,sys;x=sys.stdin.read();[print(k+'\t'+s) for k,s in re.findall(r'<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>',x,re.S)]" >> $L.tmp
        tok=$(echo "$x" | grep -o "<NextContinuationToken>[^<]*" | sed "s/<NextContinuationToken>//")
        [ -z "$tok" ] && break
      done
    done
    mv $L.tmp $L
  fi
  echo "  objects=$(wc -l < $L) bytes=$(awk -F'\t' '{s+=$2} END{printf "%.2f GiB", s/2^30}' $L)"
  awk -F'\t' -v B=$B -v D=$D '{k=$1; n=split(k,a,"/"); dir=D; for(i=1;i<n;i++) dir=dir"/"a[i]; print B"/"k"\n  dir="dir"\n  out="a[n]}' $L > $D/_lists/$SEQ.aria2
  for i in $(seq 1 40); do
    $A/usr/bin/aria2c -i $D/_lists/$SEQ.aria2 -j 12 -x 1 --all-proxy=$PX --continue=true --auto-file-renaming=false \
      --allow-overwrite=false --max-tries=10 --retry-wait=10 --timeout=60 --connect-timeout=30 \
      --file-allocation=none --summary-interval=300 --console-log-level=warn --log-level=warn && break
    echo "  aria2 pass $i incomplete, retrying $(date)"; sleep 20
  done
  bad=$(awk -F'\t' -v D=$D '{f=D"/"$1; cmd="stat -c %s \""f"\" 2>/dev/null"; s=""; cmd | getline s; close(cmd); if (s!=$2 || system("test -e \""f".aria2\"")==0) print $1}' $L | wc -l)
  if [ "$bad" = 0 ]; then touch $D/$SEQ/.download_ok; echo "=== $SEQ VERIFIED OK $(du -sh $D/$SEQ | cut -f1) $(date)"; else echo "=== $SEQ INCOMPLETE: $bad files mismatch $(date)"; fi
done
echo ALL_DONE $(date); df -h /mnt/sata
