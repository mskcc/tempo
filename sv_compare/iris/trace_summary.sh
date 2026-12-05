#!/bin/bash
# Per-run counts of (process, status) from trace-<run>.txt files. No sample IDs are printed.
# Usage: trace_summary.sh <launch dir>
set -euo pipefail
cd "$1"
for r in r0 r1 r2; do
  f=trace-$r.txt
  if [ ! -f "$f" ]; then echo "== $r: no $f"; continue; fi
  echo "== $r"
  # a header without process/status columns fails the pipeline (pipefail) instead of printing blanks
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i
                    if(!("process" in h) || !("status" in h)){print FILENAME ": no process/status column in header" > "/dev/stderr"; exit 1}
                    next}
              {p=$h["process"]; sub(/.*:/, "", p); print p, $h["status"]}' "$f" | sort | uniq -c
done
