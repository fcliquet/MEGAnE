#!/bin/bash
# fetch_cram.sh <url> <dest> <md5>
# Downloads a large public file in 256 MB byte ranges, 8 at a time, retrying each range until its size is
# right, then checks the MD5 and fetches <url>.crai next to it. Written for the 1000G S3 bucket, which is
# fast and reliable from Maestro (the EBI FTP over the cluster proxy silently corrupted files).
set -uo pipefail
u=$1; dest=$2; md5=$3
size=$(curl -sIL -m 60 "$u" | grep -i '^content-length' | tail -1 | tr -dc 0-9)
[ -n "$size" ] || { echo "no size for $u"; exit 1; }
P=$dest.parts; mkdir -p "$P"
C=$((256*1024*1024)); n=$(( (size + C - 1) / C ))
export u P C size
seq 0 $((n-1)) | xargs -P 8 -I{} bash -c '
  i={}; a=$((i*C)); b=$((a+C-1)); [ $b -ge $size ] && b=$((size-1)); want=$((b-a+1)); f=$P/$(printf %05d $i)
  for t in $(seq 1 50); do
    [ -f $f ] && [ $(stat -c %s $f) -eq $want ] && exit 0
    curl -sS -m 3600 -r $a-$b -o $f.tmp "$u" && [ $(stat -c %s $f.tmp) -eq $want ] && mv $f.tmp $f && exit 0
    sleep 10
  done; echo "part $i failed"; exit 1'
[ $? -eq 0 ] || { echo FAILED; exit 1; }
cat "$P"/0* > "$dest.tmp"
[ "$(stat -c %s "$dest.tmp")" -eq "$size" ] || { echo "size mismatch"; exit 1; }
got=$(md5sum "$dest.tmp" | cut -d" " -f1)
[ "$got" = "$md5" ] || { echo "MD5 MISMATCH $got != $md5"; exit 1; }
mv "$dest.tmp" "$dest" && rm -rf "$P"
curl -sSf -m 600 -o "$dest.crai" "$u.crai" || { echo "no .crai"; exit 1; }
echo "OK md5 $dest $size"
