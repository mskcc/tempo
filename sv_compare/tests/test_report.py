from sv_compare.report import deid_summary, gene_summary, summarize, write_html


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


def test_deid_summary_buckets_breakpoint_shifts():
    labels = ["delly: breakpoint shifted 5bp", "manta: breakpoint shifted 100bp",
              "svaba: breakpoint shifted 240bp", "brass: lost support"]
    match = {"sample": "T__N", "comparison": "c", "level": "merged", "category": "shared_changed",
             "attribution": "; ".join(labels)}
    out = deid_summary({}, [], [match], [], {"T__N": "S1"})
    assert [r["label"] for r in out["attribution_summary"]] == [
        "brass: lost support", "delly: breakpoint shifted <=10bp",
        "manta: breakpoint shifted <=100bp", "svaba: breakpoint shifted >100bp"]


def test_html_tables_are_sortable_and_filterable(tmp_path):
    path = str(tmp_path / "r.html")
    write_html(path, "t", [("A", [{"x": 10}, {"x": 9}], ["x"]), ("B", [{"y": "a"}], ["y"])])
    page = open(path).read()
    assert page.count("<table class='sv'") == 2
    assert page.count("class='filter'") == 2
    assert "localeCompare" in page and "addEventListener" in page
    assert "<td data-v='10'>10</td>" in page
