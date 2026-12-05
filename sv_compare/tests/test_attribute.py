from sv_compare.attribute import attribute
from sv_compare.raw_counts import build_index


def bp(pos_a, pos_b, passed=True):
    return {"chrom_a": "1", "pos_a": pos_a, "chrom_b": "1", "pos_b": pos_b, "passed": passed}


def test_labels_per_caller():
    merged = bp(1000, 5000)
    raw_base = {
        "delly": build_index([bp(1000, 5000)]),
        "manta": build_index([bp(1000, 5000)]),
        "svaba": build_index([bp(1005, 5000)]),
    }
    raw_new = {
        "delly": build_index([bp(1240, 5000)]),
        "manta": build_index([bp(1000, 5000)]),
        "svaba": build_index([]),
    }
    labels = attribute(merged, None, raw_base, raw_new, 500)
    assert labels == ["delly: breakpoint shifted 240bp", "manta: unchanged", "svaba: lost support"]


def test_gained_and_pass_flip():
    merged = bp(1000, 5000)
    raw_base = {"delly": build_index([bp(1000, 5000, passed=False)]), "svaba": build_index([])}
    raw_new = {"delly": build_index([bp(1000, 5000)]), "svaba": build_index([bp(1000, 5000)])}
    assert attribute(None, merged, raw_base, raw_new, 500) == ["delly: FILTER->PASS", "svaba: gained support"]


def test_caller_without_evidence_is_omitted():
    merged = bp(1000, 5000)
    raw = {"brass": build_index([bp(90000, 95000)])}
    assert attribute(merged, merged, raw, raw, 500) == []
