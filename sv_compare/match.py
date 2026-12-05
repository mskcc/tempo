"""One-to-one matching of merged calls between a baseline run and a new run."""
from .raw_counts import build_index, nearest, within


def _bucket(call):
    return (call["svtype"], call["chrom_a"], call["chrom_b"], call["strands"])


def _changes(base, new, shift):
    changes = []
    if shift > 0:
        changes.append("breakpoint_shift")
    if base["callers"] != new["callers"] or base["num_callers_pass"] != new["num_callers_pass"]:
        changes.append("callers")
    if base["passed"] != new["passed"]:
        changes.append("pass_status")
    elif base["filter"] != new["filter"]:
        changes.append("filter")
    return changes


def match_calls(base, new, window):
    """Nearest-first, one-to-one matching.

    Two calls can match when svtype, chromosomes and strands agree and both
    breakpoints are within `window` bp. Returns one result dict per call:
    category is shared_unchanged, shared_changed, lost (base only) or gained (new only).
    """
    index = build_index(new, _bucket)
    candidates = []
    for i, a in enumerate(base):
        for d, j, _ in within(index, a, window, _bucket):
            candidates.append((d, i, j))
    candidates.sort()
    used_base, used_new, results = set(), set(), []
    for d, i, j in candidates:
        if i in used_base or j in used_new:
            continue
        used_base.add(i)
        used_new.add(j)
        changes = _changes(base[i], new[j], d)
        results.append({
            "category": "shared_changed" if changes else "shared_unchanged",
            "base": base[i], "new": new[j], "shift": d, "changes": changes,
        })
    for i, a in enumerate(base):
        if i not in used_base:
            results.append({"category": "lost", "base": a, "new": None, "shift": None, "changes": []})
    for j, b in enumerate(new):
        if j not in used_new:
            results.append({"category": "gained", "base": None, "new": b, "shift": None, "changes": []})
    return results


def find_best(call, pool_index, window):
    """Closest compatible call within window, or None. pool_index: build_index(pool, _bucket)."""
    hit = nearest(pool_index, call, window, _bucket)
    return hit[1] if hit else None


def _flip_note(other, run):
    if other is None:
        return "absent from {} merged calls".format(run)
    if other["passed"]:  # it is in the PASS set, so it was matched one-to-one to a different call
        return "matched to another PASS call"
    return "{} FILTER={}".format(run, other["filter"])


def explain_filter_flips(results, base_all, new_all, window):
    """For PASS-level results, note why a lost/gained call is absent from the other run's PASS set."""
    base_index, new_index = build_index(base_all, _bucket), build_index(new_all, _bucket)
    for r in results:
        if r["category"] == "lost":
            r["filter_note"] = _flip_note(find_best(r["base"], new_index, window), "new")
        elif r["category"] == "gained":
            r["filter_note"] = _flip_note(find_best(r["new"], base_index, window), "baseline")
        else:
            r["filter_note"] = ""
    return results
