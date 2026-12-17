#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
source "$CONDA_SH" && conda activate "$CONDA_ENV"

# One sample: records at the score positions, and record counts per surrounding bin.
W=$WORK; S=$W/sensitivity
D=$VCF_DIR_PLAIN
s=$1; f=$D/$s.vcf; out=$S/scan/$s.tsv
[ -f "$out.done" ] && exit 0
[ -f "$f" ] || { echo "MISSING $f" >&2; exit 1; }
awk -v OFS='\t' '
  FILENAME==ARGV[1] { exact[$1":"$2]=1; next }
  FILENAME==ARGV[2] { bins[$1]=1; next }
  /^#/ { next }
  {
    c=$1; sub(/^chr/,"",c)
    # a target record is the thing being evidenced, so it never counts as local evidence,
    # for its own bin or any other; only PASS records at other positions do.
    if ((c":"$2) in exact) { print "E", c, $2, $7, $9, $10; next }
    if ($7 != "PASS") next
    bk = c":" int($2/10000)
    if (bk in bins) cnt[bk]++
  }
  END { for (b in cnt) print "B", b, cnt[b] }
' "$S/target_pos.tsv" "$S/target_bins.txt" "$f" > "$out.part"
mv "$out.part" "$out"; touch "$out.done"
