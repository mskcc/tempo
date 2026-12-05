from sv_compare.bedpe import read_bedpe
from sv_compare.tests.helpers import bedpe_row, write_bedpe


def test_read_bedpe_fields(tmp_path):
    path = write_bedpe(tmp_path, "x.bedpe", [
        bedpe_row("1", 1000, "1", 5000, "+-", "DEL", callers="manta,delly", gene1="TP53", site1="Exon 3 of TP53(-)"),
        bedpe_row("1", 1000, "4", 300, "+-", "BND", filt="minPassFilter", sv_id="sv2"),
        bedpe_row("2", 10, "2", 90, "-+", "BND", sv_id="sv3"),
    ])
    calls = read_bedpe(path)
    assert [c["svtype"] for c in calls] == ["DEL", "TRA", "DUP"]
    assert calls[0]["pos_a"] == 1000 and calls[0]["pos_b"] == 5000
    assert calls[0]["callers"] == ("delly", "manta")
    assert calls[0]["gene1"] == "TP53"
    assert calls[1]["passed"] is False and calls[1]["filter"] == "minPassFilter"


def test_read_bedpe_orders_breakpoints_naturally(tmp_path):
    path = write_bedpe(tmp_path, "x.bedpe", [
        bedpe_row("10", 5000, "2", 1000, "+-", "BND", gene1="GENEA", site1="Intron of GENEA(+)",
                  gene2="GENEB", site2="Exon 1 of GENEB(-)"),
    ])
    c = read_bedpe(path)[0]
    assert (c["chrom_a"], c["pos_a"], c["chrom_b"], c["pos_b"], c["strands"]) == ("2", 1000, "10", 5000, "-+")
    assert (c["gene1"], c["site1"], c["gene2"], c["site2"]) == ("GENEB", "Exon 1 of GENEB(-)", "GENEA", "Intron of GENEA(+)")


def test_read_bedpe_utf8(tmp_path):
    bedpe = tmp_path / "u.bedpe"
    bedpe.write_bytes(("#CHROM_A\tSTART_A\tEND_A\tCHROM_B\tSTART_B\tEND_B\tID\tSTRAND_A\tSTRAND_B\tTYPE\tFILTER\tgene1\n"
                       "1\t99\t101\t1\t499\t501\tsv1\t+\t-\tDEL\tPASS\tG\u00e9NE\n").encode("utf-8"))
    assert read_bedpe(str(bedpe))[0]["gene1"] == "G\u00e9NE"


def test_read_bedpe_classifies_after_ordering(tmp_path):
    path = write_bedpe(tmp_path, "x.bedpe", [bedpe_row("1", 5000, "1", 1000, "-+", "BND")])
    c = read_bedpe(path)[0]
    assert (c["pos_a"], c["pos_b"], c["strands"], c["svtype"]) == (1000, 5000, "+-", "DEL")
