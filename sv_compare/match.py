"""One-to-one matching of merged calls between a baseline run and a new run."""


def _bucket(call):
    return (call["svtype"], call["chrom_a"], call["chrom_b"], call["strands"])


def _distance(a, b):
    return max(abs(a["pos_a"] - b["pos_a"]), abs(a["pos_b"] - b["pos_b"]))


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
    buckets = {}
    for j, b in enumerate(new):
        buckets.setdefault(_bucket(b), []).append(j)
    candidates = []
    for i, a in enumerate(base):
        for j in buckets.get(_bucket(a), []):
            d = _distance(a, new[j])
            if d <= window:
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


def find_best(call, pool, window):
    """Closest compatible call in pool within window, or None."""
    best = None
    for other in pool:
        if _bucket(other) != _bucket(call):
            continue
        d = _distance(call, other)
        if d <= window and (best is None or d < best[0]):
            best = (d, other)
    return best[1] if best else None


def explain_filter_flips(results, base_all, new_all, window):
    """For PASS-level results, note why a lost/gained call is absent from the other run's PASS set."""
    for r in results:
        if r["category"] == "lost":
            other = find_best(r["base"], new_all, window)
            r["filter_note"] = "new FILTER=" + other["filter"] if other else "absent from new merged calls"
        elif r["category"] == "gained":
            other = find_best(r["new"], base_all, window)
            r["filter_note"] = "baseline FILTER=" + other["filter"] if other else "absent from baseline merged calls"
        else:
            r["filter_note"] = ""
    return results
