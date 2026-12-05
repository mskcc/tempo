#!/bin/bash
# File-name suffixes per SV caller folder, plus the columns after NORMAL_ID in one
# unfiltered.bedpe (the iAnnotateSV columns). Only the caller folder and the part of each
# basename after its first '.' are printed; the part before it (sample-derived: pair name,
# or <tumor>_vs_<normal> for BRASS) becomes <name>, or <name>_<TYPE> for Delly's per-type files.
# Usage: outputs_summary.sh <results/<run>/<assay> dir>
set -euo pipefail
cd "$1/somatic"
for c in delly manta svaba brass combined_svs; do
  echo "== $c"
  find . -path "./*/$c/*" \( -name '*.vcf.gz' -o -name '*.bedpe' \) | while read -r f; do
    base=${f##*/}
    stem=${base%%.*}
    name="<name>"
    if [[ $stem =~ _(DEL|DUP|INV|BND|INS)$ ]]; then name="<name>_${BASH_REMATCH[1]}"; fi
    echo "$c/$name${base#"$stem"}"
  done | sort | uniq -c
done
echo "== unfiltered.bedpe columns after NORMAL_ID"
# -print -quit and awk 'exit' instead of `| head -1`, which can SIGPIPE the writer under pipefail
f=$(find . -name '*.unfiltered.bedpe' -print -quit)
if [ -z "$f" ]; then echo "no unfiltered.bedpe found"; exit 0; fi
awk '!/^##/{print; exit}' "$f" | tr '\t' '\n' | awk 'seen{print} $0=="NORMAL_ID"{seen=1}'
