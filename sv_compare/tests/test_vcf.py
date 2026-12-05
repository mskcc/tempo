import gzip

from sv_compare.bedpe import read_bedpe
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


def test_utf8_text_is_read(tmp_path):
    vcf = tmp_path / "u.vcf.gz"
    with gzip.open(str(vcf), "wb") as fh:
        fh.write("#h\n1\t100\tx1\tN\t<DEL>\t.\tPASS\tNOTE=caf\u00e9;END=500\n".encode("utf-8"))
    assert list(read_vcf(str(vcf)))[0]["info"]["NOTE"] == "caf\u00e9"
    bedpe = tmp_path / "u.bedpe"
    bedpe.write_bytes(("#CHROM_A\tSTART_A\tEND_A\tCHROM_B\tSTART_B\tEND_B\tID\tSTRAND_A\tSTRAND_B\tTYPE\tFILTER\tgene1\n"
                       "1\t99\t101\t1\t499\t501\tsv1\t+\t-\tDEL\tPASS\tG\u00e9NE\n").encode("utf-8"))
    assert read_bedpe(str(bedpe))[0]["gene1"] == "G\u00e9NE"
