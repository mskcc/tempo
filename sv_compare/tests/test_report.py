from sv_compare.report import deid_summary, gene_summary, summarize


def test_summarize_counts_and_sums():
    rows = [{"a": "x", "n": 2}, {"a": "x", "n": 3}, {"a": "y", "n": 1}]
    assert summarize(rows, ["a"], "n") == [{"a": "x", "n": 5}, {"a": "y", "n": 1}]
    assert summarize(rows, ["a"]) == [{"a": "x", "n": 2}, {"a": "y", "n": 1}]


def test_gene_summary_counts_distinct_samples():
    rows = [{"comparison": "c", "level": "filtered", "gene": "ALK", "impact": "yes", "category": "lost", "sample": s}
            for s in ("A", "A", "B")]
    assert gene_summary(rows)[0]["n_events"] == 3
    assert gene_summary(rows)[0]["n_samples"] == 2


def test_deid_summary_drops_coordinates():
    match = {"sample": "T__N", "comparison": "c", "level": "merged", "category": "lost",
             "base_call": "1:100-1:900 +-", "attribution": "svaba: lost support"}
    out = deid_summary({}, [], [match], [], {"T__N": "S1"})
    assert "1:100" not in str(out)
    assert out["attribution_summary"] == [
        {"comparison": "c", "level": "merged", "category": "lost", "label": "svaba: lost support", "n": 1}]
