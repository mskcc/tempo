from sv_compare.raw_counts import build_index, count_by_type, load_raw, nearest
from sv_compare.tests.helpers import write_vcf


def test_mates_collapse_to_one_event(tmp_path):
    path = write_vcf(tmp_path, "svaba.vcf.gz", [
        ("1", 1000, "5:1", "N[2:500[", "PASS", "SVTYPE=BND"),
        ("2", 500, "5:2", "]1:1000]N", "PASS", "SVTYPE=BND"),
        ("1", 100, "6:1", "N[1:900[", "LOWQ", "SVTYPE=BND"),
        ("1", 900, "6:2", "]1:100]N", "LOWQ", "SVTYPE=BND"),
    ])
    calls = load_raw(path)
    assert len(calls) == 2
    counts = count_by_type(calls)
    assert counts[("TRA", True)] == 1
    assert counts[("DEL", False)] == 1


def test_nearest_respects_window():
    a = {"chrom_a": "1", "pos_a": 100, "chrom_b": "1", "pos_b": 900}
    b = {"chrom_a": "1", "pos_a": 150, "chrom_b": "1", "pos_b": 880}
    index = build_index([b])
    assert nearest(index, a, 50) == (50, b)
    assert nearest(index, a, 49) is None
