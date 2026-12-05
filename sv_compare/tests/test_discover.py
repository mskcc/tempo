from sv_compare.discover import pair_paths, read_pairs
from sv_compare.tests.helpers import write_vcf


def test_read_pairs(tmp_path):
    p = tmp_path / "pairing.tsv"
    p.write_text("NORMAL_ID\tTUMOR_ID\nN1\tT1\n")
    assert read_pairs(str(p)) == ["T1__N1"]


def test_pair_paths_finds_callers(tmp_path):
    base = tmp_path / "somatic" / "T1__N1"
    write_vcf(base, "delly/T1__N1.delly.vcf.gz", [])
    write_vcf(base, "delly/T1__N1_DEL.delly.vcf.gz", [])
    write_vcf(base, "svaba/T1__N1.reheader.svaba.somatic.sv.vcf.gz", [])
    paths = pair_paths(str(tmp_path), "T1__N1")
    assert paths["raw"]["delly"].endswith("delly/T1__N1.delly.vcf.gz")
    assert "svaba" in paths["raw"] and "manta" not in paths["raw"]
    assert paths["bedpe"].endswith("combined_svs/T1__N1.unfiltered.bedpe")
