#!/bin/bash
# File names per SV caller folder, plus the columns after NORMAL_ID in one unfiltered.bedpe
# (the iAnnotateSV columns). Each pair directory is <tumor>__<normal>; in the path relative to
# it, those exact strings are replaced literally (no regex, longer first) by <tumor> and <normal>,
# e.g. delly/<tumor>__<normal>_DEL.delly.vcf.gz or brass/<tumor>_vs_<normal>.annot.vcf.gz.
# The pair directory itself is never printed.
# Usage: outputs_summary.sh <results/<run>/<assay> dir>
set -euo pipefail
cd "$1/somatic"
for c in delly manta svaba brass combined_svs; do
  echo "== $c"
  find . -path "./*/$c/*" \( -name '*.vcf.gz' -o -name '*.bedpe' \) | awk '
    # replace every literal occurrence of old in s by new
    function lit(s, old, new,   out, i) {
      if (old == "") return s
      out = ""
      while ((i = index(s, old)) > 0) { out = out substr(s, 1, i - 1) new; s = substr(s, i + length(old)) }
      return out s
    }
    {
      p = substr($0, 3)                                    # drop leading ./
      pair = substr(p, 1, index(p, "/") - 1); rel = substr(p, length(pair) + 2)
      k = index(pair, "__")
      if (k > 0) { t = substr(pair, 1, k - 1); n = substr(pair, k + 2) } else { t = pair; n = "" }
      # \001/\002 placeholders so the shorter ID cannot match inside an inserted token
      if (length(n) > length(t)) { rel = lit(rel, n, "\002"); rel = lit(rel, t, "\001") }
      else { rel = lit(rel, t, "\001"); rel = lit(rel, n, "\002") }
      rel = lit(lit(rel, "\001", "<tumor>"), "\002", "<normal>")
      print rel
    }' | sort | uniq -c
done
echo "== unfiltered.bedpe columns after NORMAL_ID"
# -print -quit and awk 'exit' instead of `| head -1`, which can SIGPIPE the writer under pipefail
f=$(find . -name '*.unfiltered.bedpe' -print -quit)
if [ -z "$f" ]; then echo "no unfiltered.bedpe found"; exit 0; fi
awk '!/^##/{print; exit}' "$f" | tr '\t' '\n' | awk 'seen{print} $0=="NORMAL_ID"{seen=1}'
