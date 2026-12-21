import json
import os

import pytest

import sv_compare.cli
from sv_compare.cli import main, sample_labels
from sv_compare.tests.helpers import bedpe_row, write_bedpe, write_vcf

PAIR = "TUMORSECRET1__NORMALSECRET1"


def make_run(root, label, svaba_has_del, delly_tra_pos, with_svaba=True):
    out = os.path.join(str(root), label)
    base = os.path.join(out, "somatic", PAIR)
    write_vcf(base, "delly/{}.delly.vcf.gz".format(PAIR), [
        ("1", 1000, "d1", "<DEL>", "PASS", "SVTYPE=DEL;CHR2=1;END=5000;CT=3to5"),
        ("2", delly_tra_pos, "d2", "<BND>", "PASS", "SVTYPE=BND;CHR2=17;END=7570000;CT=3to5"),
    ])
    write_vcf(base, "manta/{}.manta.vcf.gz".format(PAIR), [
        ("1", 1000, "m1", "<DEL>", "PASS", "SVTYPE=DEL;END=5000"),
    ])
    svaba = [("2", delly_tra_pos, "9:1", "N[17:7570000[", "PASS", "SVTYPE=BND"),
             ("17", 7570000, "9:2", "]2:{}]N".format(delly_tra_pos), "PASS", "SVTYPE=BND")]
    if svaba_has_del:
        svaba.append(("1", 1000, "8:1", "N[1:5000[", "PASS", "SVTYPE=BND"))
    if with_svaba:
        write_vcf(base, "svaba/{}.reheader.svaba.somatic.sv.vcf.gz".format(PAIR), svaba)
    rows = [bedpe_row("2", delly_tra_pos, "17", 7570000, "+-", "BND", callers="delly,svaba",
                      gene2="TP53", site2="Intron of TP53(-)", tumor="TUMORSECRET1", normal="NORMALSECRET1", sv_id="t1")]
    if svaba_has_del:
        rows.append(bedpe_row("1", 1000, "1", 5000, "+-", "DEL", callers="delly,manta,svaba",
                              gene1="ALK", site1="Exon 2 of ALK(-)", tumor="TUMORSECRET1",
                              normal="NORMALSECRET1", sv_id="x1"))
    else:
        rows.append(bedpe_row("1", 1000, "1", 5000, "+-", "DEL", filt="minPassFilter", callers="delly,manta",
                              gene1="ALK", site1="Exon 2 of ALK(-)", tumor="TUMORSECRET1",
                              normal="NORMALSECRET1", sv_id="x1"))
    write_bedpe(base, "combined_svs/{}.unfiltered.bedpe".format(PAIR), rows)
    return out


def test_end_to_end(tmp_path):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    r1 = make_run(tmp_path, "R1", svaba_has_del=False, delly_tra_pos=20030)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, r1, pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\nTP53\tYes\n")
    outdir = tmp_path / "out"

    assert main(["--runs", str(runs), "--oncokb", str(oncokb), "--label", "wgs", "--outdir", str(outdir)]) == 0

    genes = (outdir / "genes.tsv").read_text()
    assert "ALK" in genes and "lost" in genes          # ALK DEL lost PASS at filtered level
    matches = (outdir / "matches.tsv").read_text()
    assert "svaba: lost support" in matches
    assert "new FILTER=minPassFilter" in matches
    assert "breakpoint_shift" in matches               # TRA shifted 30bp

    summary_text = (outdir / "summary_deid.json").read_text()
    for secret in ("TUMORSECRET1", "NORMALSECRET1", PAIR, "7570000"):
        assert secret not in summary_text
    summary = json.loads(summary_text)
    assert summary["meta"]["n_pairs_compared"] == 1
    assert (summary["meta"]["oncokb_file"], summary["meta"]["n_genes"], summary["meta"]["n_impact"]) == ("oncokb.tsv", 2, 2)
    assert summary["meta"]["callers_missing"] == []
    assert {r["sample"] for r in summary["counts"]} == {"S1"}
    assert any(g["gene"] == "ALK" and g["category"] == "lost" for g in summary["genes"])


def test_incomplete_pair_is_skipped(tmp_path):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, tmp_path / "missing", pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\n")
    main(["--runs", str(runs), "--oncokb", str(oncokb), "--outdir", str(tmp_path / "out")])
    assert json.loads((tmp_path / "out" / "summary_deid.json").read_text())["meta"]["n_pairs_skipped"] == 1


def test_sample_labels_are_a_random_permutation(monkeypatch):
    pairs = ["A__N", "B__N", "C__N", "D__N"]
    labels = sample_labels(pairs)
    assert set(labels) == set(pairs) and sorted(labels.values()) == ["S1", "S2", "S3", "S4"]

    class Reverse(object):  # stands in for random.SystemRandom: order comes from the shuffle only
        def shuffle(self, items):
            items.reverse()
    monkeypatch.setattr(sv_compare.cli.random, "SystemRandom", Reverse)
    assert sample_labels(pairs) == {"D__N": "S1", "C__N": "S2", "B__N": "S3", "A__N": "S4"}
    assert pairs == ["A__N", "B__N", "C__N", "D__N"]   # caller's list untouched


def test_caller_missing_in_one_run_is_reported_and_not_attributed(tmp_path, capsys):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    r1 = make_run(tmp_path, "R1", svaba_has_del=False, delly_tra_pos=20030, with_svaba=False)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, r1, pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\n")
    outdir = tmp_path / "out"
    main(["--runs", str(runs), "--oncokb", str(oncokb), "--outdir", str(outdir)])
    out = capsys.readouterr().out
    assert "callers missing in some runs: svaba(R1)" in out
    for secret in ("TUMORSECRET1", "NORMALSECRET1"):
        assert secret not in out
    assert "svaba:" not in (outdir / "matches.tsv").read_text()
    summary = json.loads((outdir / "summary_deid.json").read_text())
    assert summary["meta"]["callers_missing"] == ["svaba(R1)"]


def test_attribution_computed_once_per_call_pair(tmp_path, monkeypatch):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    r1 = make_run(tmp_path, "R1", svaba_has_del=False, delly_tra_pos=20030)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, r1, pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\n")
    calls = []
    real = sv_compare.cli.attribute
    monkeypatch.setattr(sv_compare.cli, "attribute", lambda *a: calls.append(a) or real(*a))
    main(["--runs", str(runs), "--oncokb", str(oncokb), "--outdir", str(tmp_path / "out")])
    # merged: TRA and DEL shared_changed; filtered: TRA reused, DEL lost (new pair) -> 3, not 4
    assert len(calls) == 3


def test_unknown_baseline_is_an_argument_error(tmp_path):
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\tx\ty\n")
    with pytest.raises(SystemExit):
        main(["--runs", str(runs), "--baseline", "R9", "--oncokb", "o.tsv", "--outdir", str(tmp_path / "out")])


def test_gene_rows_show_what_changed():
    from sv_compare.cli import GENE_FIELDS
    for f in ("changes", "shift", "base_callers", "new_callers", "base_filter", "new_filter"):
        assert f in GENE_FIELDS
