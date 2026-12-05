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
