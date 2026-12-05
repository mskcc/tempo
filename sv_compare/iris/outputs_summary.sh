#!/bin/bash
# File-name patterns per SV caller folder with pair names replaced by <pair>, plus the
# columns after NORMAL_ID in one unfiltered.bedpe (the iAnnotateSV columns).
# Usage: outputs_summary.sh <results/<run>/<assay> dir>
set -euo pipefail
cd "$1/somatic"
for c in delly manta svaba brass combined_svs; do
  echo "== $c"
  find . -path "./*/$c/*" \( -name '*.vcf.gz' -o -name '*.bedpe' \) | while read -r f; do
    pair=$(echo "$f" | cut -d/ -f2)
    echo "${f#./$pair/}" | sed "s#${pair}#<pair>#g"
  done | sort | uniq -c
done
echo "== unfiltered.bedpe columns after NORMAL_ID"
f=$(find . -name '*.unfiltered.bedpe' | head -1)
grep -v '^##' "$f" | head -1 | tr '\t' '\n' | awk 'seen{print} $0=="NORMAL_ID"{seen=1}'
