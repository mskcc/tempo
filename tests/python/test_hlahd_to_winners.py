import importlib.util
import os

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "..", "bin", "hlahd_to_winners.py")
spec = importlib.util.spec_from_file_location("hlahd_to_winners", SCRIPT)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def run(tmp_path, text):
    src = tmp_path / "x_final.result.txt"
    src.write_text(text)
    out = tmp_path / "x.hla.txt"
    rc = mod.main([str(src), str(out)])
    return rc, out


HET = (
    "A\tHLA-A*02:01:01\tHLA-A*03:01:01\n"
    "B\tHLA-B*07:02:01\tHLA-B*08:01:01\n"
    "C\tHLA-C*07:02:01\tHLA-C*04:09N\n"
    "DRB1\tHLA-DRB1*15:01:01\t-\n"
)


def test_heterozygous_polysolver_layout(tmp_path):
    rc, out = run(tmp_path, HET)
    assert rc == 0
    assert out.read_text().splitlines() == [
        "HLA-A\thla_a_02_01_01\thla_a_03_01_01",
        "HLA-B\thla_b_07_02_01\thla_b_08_01_01",
        "HLA-C\thla_c_07_02_01\thla_c_04_09n",
    ]


def test_rows_are_ordered_a_b_c(tmp_path):
    text = "C\tHLA-C*07:02\tHLA-C*07:01\nA\tHLA-A*02:01\tHLA-A*01:01\nB\tHLA-B*07:02\tHLA-B*08:01\n"
    rc, out = run(tmp_path, text)
    assert [l.split("\t")[0] for l in out.read_text().splitlines()] == ["HLA-A", "HLA-B", "HLA-C"]


def test_homozygous_dash_copies_first_allele(tmp_path, capsys):
    text = HET.replace("HLA-B*08:01:01", "-")
    rc, out = run(tmp_path, text)
    assert rc == 0
    assert out.read_text().splitlines()[1] == "HLA-B\thla_b_07_02_01\thla_b_07_02_01"
    assert "homozygous=1" in capsys.readouterr().err


def test_extra_best_pairs_use_first_pair(tmp_path):
    text = HET.replace("HLA-A*03:01:01\n", "HLA-A*03:01:01\tHLA-A*02:06\tHLA-A*03:02\n")
    rc, out = run(tmp_path, text)
    assert out.read_text().splitlines()[0] == "HLA-A\thla_a_02_01_01\thla_a_03_01_01"


def test_neoantigen_parse_roundtrip(tmp_path):
    # neoantigen-dev 0.3.3: levels = allele.split('_'); 'HLA-' + levels[1].upper() + levels[2] + ':' + levels[3]
    rc, out = run(tmp_path, HET)
    for line in out.read_text().splitlines():
        for allele in line.split("\t")[1:]:
            levels = allele.split("_")
            assert len(levels) >= 4


@pytest.mark.parametrize("bad", [
    HET.replace("HLA-A*02:01:01\tHLA-A*03:01:01", "Not typed\tNot typed"),  # untyped gene
    HET.replace("B\tHLA-B*07:02:01\tHLA-B*08:01:01\n", ""),                 # missing gene
    HET.replace("HLA-C*07:02:01", "HLA-C*07"),                              # 1-field call
    HET.replace("HLA-A*03:01:01", "HLA-B*03:01:01"),                        # wrong locus
    HET.replace("HLA-A*02:01:01", "-"),                                     # dash in first slot
    "",                                                                     # empty file
])
def test_unusable_calls_fail(tmp_path, bad):
    rc, out = run(tmp_path, bad)
    assert rc != 0
    assert not out.exists()
