from sv_compare.match import explain_filter_flips, match_calls


def call(pos_a, pos_b, svtype="DEL", strands="+-", chrom_a="1", chrom_b="1",
         callers=("delly", "manta"), filt="PASS", ncp="2"):
    return {"chrom_a": chrom_a, "pos_a": pos_a, "chrom_b": chrom_b, "pos_b": pos_b,
            "svtype": svtype, "strands": strands, "callers": callers,
            "num_callers_pass": ncp, "filter": filt, "passed": filt == "PASS"}


def cats(results):
    return sorted(r["category"] for r in results)


def test_identical_calls_are_shared_unchanged():
    r = match_calls([call(100, 900)], [call(100, 900)], 100)
    assert cats(r) == ["shared_unchanged"]


def test_shift_at_window_boundary():
    assert cats(match_calls([call(100, 900)], [call(200, 900)], 100)) == ["shared_changed"]
    assert cats(match_calls([call(100, 900)], [call(201, 900)], 100)) == ["gained", "lost"]


def test_type_or_strand_mismatch_does_not_match():
    assert cats(match_calls([call(100, 900)], [call(100, 900, svtype="DUP", strands="-+")], 100)) == ["gained", "lost"]


def test_one_to_one_picks_nearest():
    base = [call(100, 900)]
    new = [call(150, 900), call(110, 900)]
    r = match_calls(base, new, 100)
    shared = [x for x in r if x["category"].startswith("shared")]
    assert len(shared) == 1 and shared[0]["new"]["pos_a"] == 110
    assert cats(r) == ["gained", "shared_changed"]


def test_changes_recorded():
    r = match_calls([call(100, 900)], [call(100, 900, callers=("delly", "manta", "svaba"), ncp="3")], 100)
    assert r[0]["changes"] == ["callers"]


def test_filter_flip_explained():
    base_pass = [call(100, 900)]
    new_all = [call(100, 900, filt="minPassFilter")]
    r = explain_filter_flips(match_calls(base_pass, [], 100), base_pass, new_all, 100)
    assert r[0]["filter_note"] == "new FILTER=minPassFilter"


def test_filter_flip_when_other_run_call_already_matched():
    base_pass = [call(100, 900), call(105, 900)]
    new_all = [call(100, 900)]
    r = explain_filter_flips(match_calls(base_pass, new_all, 100), base_pass, new_all, 100)
    lost = [x for x in r if x["category"] == "lost"]
    assert len(lost) == 1 and lost[0]["filter_note"] == "matched to another PASS call"
