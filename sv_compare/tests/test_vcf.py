from sv_compare.vcf import parse_info, read_vcf
from sv_compare.tests.helpers import write_vcf


def test_parse_info_flags_and_values():
    assert parse_info("SVTYPE=DEL;IMPRECISE;END=500") == {"SVTYPE": "DEL", "IMPRECISE": True, "END": "500"}
    assert parse_info(".") == {}


def test_read_vcf_skips_headers(tmp_path):
    path = write_vcf(tmp_path, "a.vcf.gz", [("1", 100, "x1", "<DEL>", "PASS", "SVTYPE=DEL;END=500")])
    recs = list(read_vcf(path))
    assert len(recs) == 1
    assert recs[0]["chrom"] == "1" and recs[0]["pos"] == 100
    assert recs[0]["info"]["END"] == "500"
