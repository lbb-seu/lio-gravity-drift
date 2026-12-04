#!/bin/bash
# Boreas-RT selective download (lidar, imu, applanix, calib) with parallel curl via proxy.
# aria2 fails TLS through some proxy nodes, curl does not. Resumable: skips files whose size matches the S3 listing.
# Env: BOREAS_PROXY (default http://127.0.0.1:7890; set empty for direct), BOREAS_DIR, BOREAS_PAR (default 8).
set -u
PX=${BOREAS_PROXY-http://127.0.0.1:7890}
D=${BOREAS_DIR:-/mnt/sata/datasets/boreas-rt}
PAR=${BOREAS_PAR:-8}
B=https://boreas.s3.amazonaws.com
PXARG=""; [ -n "$PX" ] && PXARG="-x $PX"
mkdir -p $D/_lists
export D B PXARG
fetch() {  # $1=key $2=size
  f="$D/$1"; s=$(stat -c %s "$f" 2>/dev/null || echo -1)
  [ "$s" = "$2" ] && [ ! -e "$f.aria2" ] && return 0
  mkdir -p "$(dirname "$f")"
  for t in 1 2 3 4 5 6; do
    curl -s -f $PXARG --connect-timeout 20 --max-time 300 -o "$f.part" "$B/$1" && \
      [ "$(stat -c %s "$f.part")" = "$2" ] && mv -f "$f.part" "$f" && rm -f "$f.aria2" && return 0
    sleep $((t*5))
  done
  echo "FAIL $1"; return 1
}
export -f fetch
for SEQ in boreas-2024-12-04-14-28 boreas-2024-12-04-11-45 boreas-2025-07-18-16-24; do
  echo "=== $SEQ start $(date)"
  L=$D/_lists/$SEQ.tsv
  if [ ! -s $L ]; then
    : > $L.tmp
    for SUB in lidar imu applanix calib; do
      tok=""
      while :; do
        q="list-type=2&prefix=$SEQ/$SUB/&max-keys=1000"; [ -n "$tok" ] && q="$q&continuation-token=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1],safe=''))" "$tok")"
        x=$(curl -s --retry 5 $PXARG "$B/?$q")
        echo "$x" | python3 -c "import re,sys;x=sys.stdin.read();[print(k+'\t'+s) for k,s in re.findall(r'<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>',x,re.S)]" >> $L.tmp
        tok=$(echo "$x" | grep -o "<NextContinuationToken>[^<]*" | sed "s/<NextContinuationToken>//")
        [ -z "$tok" ] && break
      done
    done
    mv $L.tmp $L
  fi
  echo "  objects=$(wc -l < $L) bytes=$(awk -F'\t' '{s+=$2} END{printf "%.2f GiB", s/2^30}' $L)"
  for pass in 1 2 3 4 5 6 7 8 9 10; do
    tr '\t' ' ' < $L | xargs -P $PAR -n 2 bash -c 'fetch "$0" "$1"' > $D/_lists/$SEQ.fail.txt 2>&1
    nf=$(grep -c "^FAIL" $D/_lists/$SEQ.fail.txt)
    echo "  pass $pass done $(date) failed=$nf"
    [ "$nf" = 0 ] && break; sleep 30
  done
  bad=$(awk -F'\t' -v D=$D '{f=D"/"$1; cmd="stat -c %s \""f"\" 2>/dev/null"; s=""; cmd | getline s; close(cmd); if (s!=$2) print $1}' $L | wc -l)
  if [ "$bad" = 0 ]; then find $D/$SEQ -name "*.aria2" -delete; touch $D/$SEQ/.download_ok; echo "=== $SEQ VERIFIED OK $(du -sh $D/$SEQ | cut -f1) $(date)"; else echo "=== $SEQ INCOMPLETE: $bad files mismatch $(date)"; fi
done
echo ALL_DONE $(date); df -h $D
