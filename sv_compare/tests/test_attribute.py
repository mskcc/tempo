from sv_compare.attribute import attribute
from sv_compare.bedpe import read_bedpe
from sv_compare.raw_counts import build_index, load_raw, nearest
from sv_compare.tests.helpers import bedpe_row, write_bedpe, write_vcf


def bp(pos_a, pos_b, passed=True):
    return {"chrom_a": "1", "pos_a": pos_a, "chrom_b": "1", "pos_b": pos_b, "passed": passed,
            "svtype": "DEL", "strands": "+-"}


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


def test_caller_missing_from_one_run_is_skipped():
    merged = bp(1000, 5000)
    raw_base = {"delly": build_index([bp(1000, 5000)]), "brass": build_index([bp(1000, 5000)])}
    raw_new = {"delly": build_index([bp(1000, 5000)])}
    assert attribute(merged, merged, raw_base, raw_new, 500) == ["delly: unchanged"]


def test_translocation_2_to_10_found_in_raw_calls(tmp_path):
    vcf = write_vcf(tmp_path, "svaba.vcf.gz", [
        ("2", 1000, "4:1", "N[10:5000[", "PASS", "SVTYPE=BND"),
        ("10", 5000, "4:2", "]2:1000]N", "PASS", "SVTYPE=BND"),
    ])
    bedpe = write_bedpe(tmp_path, "x.bedpe", [bedpe_row("2", 1000, "10", 5000, "+-", "BND", callers="svaba")])
    index = build_index(load_raw(vcf))
    merged = read_bedpe(bedpe)[0]
    assert nearest(index, merged, 500) is not None
    assert attribute(merged, None, {"svaba": index}, {"svaba": build_index([])}, 500) == ["svaba: lost support"]
