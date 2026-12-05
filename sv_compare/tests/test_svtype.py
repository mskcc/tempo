from sv_compare.svtype import base_type, bnd_partner, classify, normalize_raw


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
