#!/bin/bash
# Sequential download+extract of Odyssey Highway sequences, direct (no proxy). Deletes each tarball only after tar exits 0.
set -u
D=/mnt/sata/datasets/odyssey
cd $D
dl() { name=$1; url=$2
  if [ -d "$D/$name/ouster" ] && [ -f "$D/$name/.extract_ok" ]; then echo "[$name] already done"; return 0; fi
  for i in 1 2 3 4 5; do
    LD_LIBRARY_PATH=/home/lbb/container_home/lio/work/download-tools/aria2root/usr/lib/x86_64-linux-gnu /home/lbb/container_home/lio/work/download-tools/aria2root/usr/bin/aria2c -x 8 -s 8 -k 1M --continue=true --file-allocation=none --summary-interval=600 -d $D -o $name.tar.gz "$url" && break
    echo "[$name] aria2c retry $i"; sleep 30
  done
  [ -f $D/$name.tar.gz ] && [ ! -f $D/$name.tar.gz.aria2 ] || { echo "[$name] DOWNLOAD FAILED"; return 1; }
  echo "[$name] downloaded $(du -h $D/$name.tar.gz | cut -f1) at $(date)"
  if tar -xzf $D/$name.tar.gz -C $D; then touch $D/$name/.extract_ok; rm -f $D/$name.tar.gz; echo "[$name] EXTRACT_OK $(du -sh $D/$name | cut -f1) at $(date)"
  else echo "[$name] EXTRACT FAILED (tarball kept)"; return 1; fi
}
dl Highway1 https://owncloud.gwdg.de/index.php/s/RUgqpV0r0M2Bt0l/download
dl HighwayTunnel2 https://owncloud.gwdg.de/index.php/s/vOKd3207Rs5Na1u/download
echo ALL_DONE $(date); df -h /mnt/sata
