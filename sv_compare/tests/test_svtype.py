from sv_compare.svtype import base_type, bnd_partner, chrom_key, classify, event_key, normalize_raw, order_breakpoints


def rec(chrom, pos, alt, info, vid="r1", filt="PASS"):
    return {"chrom": chrom, "pos": pos, "id": vid, "alt": alt, "filter": filt, "info": info}


def test_base_type_strips_tandem_repeat_suffix():
    assert base_type("DEL:TR") == "DEL"
    assert base_type("ins") == "INS"


def test_bnd_partner_all_four_orientations():
    assert bnd_partner("N[2:500[") == ("2", 500, "+-")
    assert bnd_partner("N]2:500]") == ("2", 500, "++")
    assert bnd_partner("]2:500]N") == ("2", 500, "-+")
    assert bnd_partner("[2:500[N") == ("2", 500, "--")
    assert bnd_partner("<DEL>") is None


def test_classify_by_strands():
    assert classify("1", "2", "+-") == "TRA"
    assert classify("1", "1", "+-") == "DEL"
    assert classify("1", "1", "-+") == "DUP"
    assert classify("1", "1", "++") == "INV"
    assert classify("1", "1", "--") == "INV"
    assert classify("1", "1", "") == "BND"


def test_svaba_style_bnd_is_typed_from_alt():
    call = normalize_raw(rec("1", 1000, "N[1:5000[", {"SVTYPE": "BND"}, vid="77:1"))
    assert call["svtype"] == "DEL"
    assert call["event"] == "svaba:77"


def test_interchromosomal_bnd_is_tra_and_ordered():
    call = normalize_raw(rec("3", 200, "N[1:900[", {"SVTYPE": "BND", "MATEID": "m2"}, vid="m1"))
    assert call["svtype"] == "TRA"
    assert (call["chrom_a"], call["pos_a"], call["chrom_b"], call["pos_b"]) == ("1", 900, "3", 200)
    assert call["strands"] == "-+"


def test_delly_symbolic_with_ct_and_tandem_repeat():
    call = normalize_raw(rec("1", 100, "<DEL>", {"SVTYPE": "DEL:TR", "CHR2": "1", "END": "900", "CT": "3to5"}))
    assert call["svtype"] == "DEL" and call["tr"] is True
    assert call["strands"] == "+-" and call["pos_b"] == 900


def test_delly_old_bnd_with_chr2():
    call = normalize_raw(rec("1", 100, "<BND>", {"SVTYPE": "BND", "CHR2": "5", "END": "300", "CT": "5to3"}))
    assert call["svtype"] == "TRA"


def test_filtered_record_not_passed():
    call = normalize_raw(rec("1", 100, "<DUP>", {"SVTYPE": "DUP", "END": "400"}, filt="LowQual"))
    assert call["passed"] is False and call["svtype"] == "DUP"


def test_chromosomes_in_natural_order():
    chroms = ["chrX", "chr10", "GL000220.1", "chrM", "chr2", "chrY", "chr1"]
    assert sorted(chroms, key=chrom_key) == ["chr1", "chr2", "chr10", "chrX", "chrY", "chrM", "GL000220.1"]
    assert chrom_key("chr10") > chrom_key("chr2") and chrom_key("10") > chrom_key("2")
    call = order_breakpoints({"chrom_a": "chr10", "pos_a": 5, "chrom_b": "chr2", "pos_b": 9, "strands": "+-"})
    assert (call["chrom_a"], call["pos_a"], call["chrom_b"], call["strands"]) == ("chr2", 9, "chr10", "-+")


def test_del_dup_get_default_strands():
    assert normalize_raw(rec("1", 100, "<DEL>", {"SVTYPE": "DEL", "END": "900"}))["strands"] == "+-"
    assert normalize_raw(rec("1", 100, "<DUP>", {"SVTYPE": "DUP", "END": "900"}))["strands"] == "-+"
    assert normalize_raw(rec("1", 100, "<INS>", {"SVTYPE": "INS", "END": "101"}))["strands"] == ""


def test_event_key_prefers_mateid_over_event():
    a = rec("1", 100, "N]1:900]", {"SVTYPE": "BND", "MATEID": "b", "EVENT": "e1"}, vid="a")
    c = rec("1", 110, "[1:910[N", {"SVTYPE": "BND", "MATEID": "d", "EVENT": "e1"}, vid="c")
    assert event_key(a) != event_key(c)


def test_event_key_svaba_fallback_only_for_svaba_ids():
    assert event_key(rec("1", 100, "N[1:900[", {}, vid="12:1")) == event_key(rec("1", 900, "]1:100]N", {}, vid="12:2"))
    assert event_key(rec("1", 100, "<DEL>", {}, vid="MantaDEL:1:0:1:0:0:0")) != \
        event_key(rec("1", 100, "<DEL>", {}, vid="MantaDEL:1:0:1:0:0:1"))
    assert event_key(rec("1", 100, "<DEL>", {}, vid=".")) != event_key(rec("1", 200, "<DEL>", {}, vid="."))
    assert "id:." not in event_key(rec("1", 100, "<DEL>", {}, vid="."))


def test_type_classified_after_ordering():
    call = normalize_raw(rec("1", 5000, "]1:1000]N", {"SVTYPE": "BND"}, vid="r2"))
    assert (call["pos_a"], call["pos_b"], call["strands"], call["svtype"]) == (1000, 5000, "+-", "DEL")
