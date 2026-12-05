"""Print total Manta/BRASS calls per run from summary_deid.json (should be equal across runs).

Usage: python3 stable_callers.py <summary_deid.json>
"""
import json
import sys
from collections import Counter

summary = json.load(open(sys.argv[1]))
totals = Counter()
for row in summary["counts"]:
    if row["level"] == "raw" and row["caller"] in ("manta", "brass"):
        totals[(row["caller"], row["run"])] += row["n"]
for (caller, run), n in sorted(totals.items()):
    print(caller, run, n)
print("gene summary rows:", len(summary["genes"]))
