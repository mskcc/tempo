"""Load a caller's raw VCF as deduplicated breakpoints; count and index them."""
from collections import Counter

from .svtype import normalize_raw
from .vcf import read_vcf


def load_raw(path):
    """One normalized call per SV event (breakend mates collapsed)."""
    calls, seen = [], set()
    for rec in read_vcf(path):
        call = normalize_raw(rec)
        if call["event"] in seen:
            continue
        seen.add(call["event"])
        calls.append(call)
    return calls


def count_by_type(calls):
    """Counter keyed by (svtype, passed)."""
    return Counter((c["svtype"], c["passed"]) for c in calls)


def build_index(calls):
    """Bucket calls by chromosome pair for nearest-breakpoint lookups."""
    index = {}
    for c in calls:
        index.setdefault((c["chrom_a"], c["chrom_b"]), []).append(c)
    return index


def compatible(a, b):
    """Same svtype, and same strands when both calls have strand info."""
    if a["svtype"] != b["svtype"]:
        return False
    return not (a["strands"] and b["strands"]) or a["strands"] == b["strands"]


def nearest(index, call, window):
    """Closest compatible indexed call with both breakpoints within window: (distance, call) or None."""
    best = None
    for other in index.get((call["chrom_a"], call["chrom_b"]), []):
        if not compatible(other, call):
            continue
        d = max(abs(other["pos_a"] - call["pos_a"]), abs(other["pos_b"] - call["pos_b"]))
        if d <= window and (best is None or d < best[0]):
            best = (d, other)
    return best
