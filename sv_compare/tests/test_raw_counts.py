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
    a = {"chrom_a": "1", "pos_a": 100, "chrom_b": "1", "pos_b": 900, "svtype": "DEL", "strands": "+-"}
    b = {"chrom_a": "1", "pos_a": 150, "chrom_b": "1", "pos_b": 880, "svtype": "DEL", "strands": "+-"}
    index = build_index([b])
    assert nearest(index, a, 50) == (50, b)
    assert nearest(index, a, 49) is None


def bp(pos_a, pos_b, svtype="DEL", strands="+-", chrom_a="1", chrom_b="1"):
    return {"chrom_a": chrom_a, "pos_a": pos_a, "chrom_b": chrom_b, "pos_b": pos_b,
            "svtype": svtype, "strands": strands}


def test_nearest_requires_same_strands():
    index = build_index([bp(100, 900, "INV", "--")])
    assert nearest(index, bp(100, 900, "INV", "++"), 50) is None
    assert nearest(index, bp(100, 900, "INV", ""), 50) is not None   # no strand info: type only


def test_nearest_requires_same_type():
    index = build_index([bp(100, 900, "DUP", "-+")])
    assert nearest(index, bp(100, 900, "DEL", "+-"), 50) is None


def test_manta_junctions_sharing_event_stay_separate(tmp_path):
    path = write_vcf(tmp_path, "manta.vcf.gz", [
        ("1", 1000, "MantaBND:5:0:1:0:0:0:0", "N]1:5000]", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:1:0:0:0:1;EVENT=MantaBND:5:0:1:0:0:0"),
        ("1", 5000, "MantaBND:5:0:1:0:0:0:1", "N]1:1000]", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:1:0:0:0:0;EVENT=MantaBND:5:0:1:0:0:0"),
        ("1", 1010, "MantaBND:5:0:2:0:0:0:0", "[1:5010[N", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:2:0:0:0:1;EVENT=MantaBND:5:0:1:0:0:0"),
        ("1", 5010, "MantaBND:5:0:2:0:0:0:1", "[1:1010[N", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:2:0:0:0:0;EVENT=MantaBND:5:0:1:0:0:0"),
    ])
    assert sorted(c["strands"] for c in load_raw(path)) == ["++", "--"]


def test_distinct_ids_are_not_collapsed(tmp_path):
    path = write_vcf(tmp_path, "x.vcf.gz", [
        ("1", 1000, "MantaDEL:1:0:1:0:0:0", "<DEL>", "PASS", "SVTYPE=DEL;END=2000"),
        ("1", 3000, "MantaDEL:1:0:1:0:0:1", "<DEL>", "PASS", "SVTYPE=DEL;END=4000"),
        ("2", 1000, ".", "<DEL>", "PASS", "SVTYPE=DEL;END=2000"),
        ("2", 3000, ".", "<DEL>", "PASS", "SVTYPE=DEL;END=4000"),
    ])
    assert len(load_raw(path)) == 4


def test_nearest_ties_go_to_first_listed_call():
    first, second = bp(140, 900), bp(60, 900)        # both 40bp away; second sorts first by pos_a
    index = build_index([first, second, bp(5000, 9000)])
    assert nearest(index, bp(100, 900), 50) == (40, first)
