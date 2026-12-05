from sv_compare.genes import call_effect, frame_class, gene_rows, load_gene_list, site_class


def test_load_gene_list_impact_column(tmp_path):
    p = tmp_path / "oncokb.tsv"
    p.write_text("Hugo Symbol\tEntrez Gene ID\tMSK-IMPACT\nTP53\t7157\tYes\nFOO1\t1\tNo\n")
    assert load_gene_list(str(p)) == {"TP53": True, "FOO1": False}


def test_load_gene_list_impact_override(tmp_path):
    p = tmp_path / "oncokb.tsv"
    p.write_text("Hugo Symbol\nTP53\nFOO1\n")
    i = tmp_path / "impact.txt"
    i.write_text("FOO1\n")
    assert load_gene_list(str(p), str(i)) == {"TP53": False, "FOO1": True}


def test_site_and_frame_classes():
    assert site_class("Exon 3 of TP53(-)") == "exonic"
    assert site_class("Intron of ALK(-):1Kb after exon 19") == "intronic"
    assert site_class("IGR: 20Kb before MYC(+)") == "intergenic"
    assert site_class(".") == "none"
    assert frame_class("Protein Fusion: in frame  {EML4:ALK}") == "in_frame"
    assert frame_class("Protein Fusion: out of frame  {EML4:ALK}") == "out_of_frame"
    assert frame_class("-") == "none"


def sv(gene1=".", site1=".", gene2=".", site2=".", fusion="."):
    return {"gene1": gene1, "site1": site1, "gene2": gene2, "site2": site2, "fusion": fusion}


def test_call_effect():
    c = sv("EML4", "Intron of EML4(+)", "ALK", "Intron of ALK(-)", "Protein Fusion: in frame {EML4:ALK}")
    assert call_effect(c, "ALK") == "intronic|in_frame"


def test_gene_rows_categories():
    genes = {"ALK": True, "TP53": False}
    results = [
        {"category": "shared_unchanged",
         "base": sv("ALK", "Intron of ALK(-)", fusion="Protein Fusion: in frame {EML4:ALK}"),
         "new": sv("ALK", "Intron of ALK(-)", fusion="Protein Fusion: out of frame {EML4:ALK}")},
        {"category": "lost", "base": sv("TP53", "Exon 5 of TP53(-)"), "new": None},
        {"category": "gained", "base": None, "new": sv("NOTCANCER", "Exon 1 of NOTCANCER(+)")},
    ]
    rows = gene_rows(results, genes)
    assert [(r["gene"], r["category"], r["impact"]) for r in rows] == [
        ("ALK", "effect_changed", "yes"), ("TP53", "lost", "no")]
