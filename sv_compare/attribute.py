"""Attribute a changed/lost/gained merged call to the callers whose raw calls changed."""
from .raw_counts import nearest


def attribute(call_base, call_new, raw_base, raw_new, window):
    """Return labels like 'svaba: lost support'.

    raw_base / raw_new: {caller: index from raw_counts.build_index} for each run.
    A caller with no raw call near the locus in either run is omitted, and so is a caller
    whose raw VCF exists in only one run (its absence says nothing about support).
    """
    labels = []
    for caller in sorted(set(raw_base) & set(raw_new)):
        hit_base = nearest(raw_base[caller], call_base or call_new, window)
        hit_new = nearest(raw_new[caller], call_new or call_base, window)
        if hit_base is None and hit_new is None:
            continue
        if hit_new is None:
            labels.append(caller + ": lost support")
        elif hit_base is None:
            labels.append(caller + ": gained support")
        else:
            b, n = hit_base[1], hit_new[1]
            shift = max(abs(b["pos_a"] - n["pos_a"]), abs(b["pos_b"] - n["pos_b"]))
            if b["passed"] != n["passed"]:
                labels.append("{}: {}".format(caller, "FILTER->PASS" if n["passed"] else "PASS->FILTER"))
            elif shift:
                labels.append("{}: breakpoint shifted {}bp".format(caller, shift))
            else:
                labels.append(caller + ": unchanged")
    return labels
