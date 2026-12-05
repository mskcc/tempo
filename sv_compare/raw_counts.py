"""Load a caller's raw VCF as deduplicated breakpoints; count and index them."""
from bisect import bisect_left, bisect_right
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


def chrom_pair(call):
    return (call["chrom_a"], call["chrom_b"])


def build_index(calls, key=chrom_pair):
    """Bucket calls by key(call) for nearest-breakpoint lookups.

    {key: (sorted pos_a list, [(input order, call)] in the same order)}; the input order
    breaks distance ties in favour of the call listed first.
    """
    index = {}
    for i, c in enumerate(calls):
        index.setdefault(key(c), []).append((c["pos_a"], i, c))
    for k, entries in index.items():
        entries.sort(key=lambda e: (e[0], e[1]))
        index[k] = ([e[0] for e in entries], [(i, c) for _, i, c in entries])
    return index


def within(index, call, window, key=chrom_pair):
    """Yield (distance, input order, other) for indexed calls with both breakpoints within window."""
    positions, entries = index.get(key(call), ([], []))
    lo = bisect_left(positions, call["pos_a"] - window)
    hi = bisect_right(positions, call["pos_a"] + window)
    for i, other in entries[lo:hi]:
        d = max(abs(other["pos_a"] - call["pos_a"]), abs(other["pos_b"] - call["pos_b"]))
        if d <= window:
            yield d, i, other


def compatible(a, b):
    """Same svtype, and same strands when both calls have strand info."""
    if a["svtype"] != b["svtype"]:
        return False
    return not (a["strands"] and b["strands"]) or a["strands"] == b["strands"]


def nearest(index, call, window, key=chrom_pair):
    """Closest compatible indexed call with both breakpoints within window: (distance, call) or None."""
    hits = [(d, i, other) for d, i, other in within(index, call, window, key) if compatible(other, call)]
    if not hits:
        return None
    d, _, other = min(hits, key=lambda h: (h[0], h[1]))
    return d, other
