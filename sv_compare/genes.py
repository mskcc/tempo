"""Cancer-gene view of match results using iAnnotateSV columns."""

_EMPTY = ("", ".", "-", "nan")


def load_gene_list(oncokb_path, impact_path=None):
    """Return {gene: is_impact}.

    oncokb_path: OncoKB cancerGeneList TSV with a 'Hugo Symbol' column and,
    unless impact_path is given, an 'MSK-IMPACT' column (Yes/No).
    impact_path: optional one-gene-per-line file overriding the IMPACT flag.
    """
    genes = {}
    with open(oncokb_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        gene_col = header.index("Hugo Symbol")
        impact_col = header.index("MSK-IMPACT") if "MSK-IMPACT" in header else None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= gene_col or not f[gene_col]:
                continue
            flag = impact_col is not None and len(f) > impact_col and f[impact_col].strip().lower() == "yes"
            genes[f[gene_col]] = flag
    if impact_path:
        with open(impact_path) as fh:
            impact = {line.strip() for line in fh if line.strip()}
        genes = {g: g in impact for g in genes}
    return genes


def site_class(site):
    s = str(site).strip().lower()
    if s in _EMPTY:
        return "none"
    if s.startswith("igr"):
        return "intergenic"
    if s.startswith("exon"):
        return "exonic"
    if s.startswith("intron"):
        return "intronic"
    if "promoter" in s:
        return "promoter"
    if "utr" in s:
        return "utr"
    return "other"


def frame_class(fusion):
    s = str(fusion).strip().lower()
    if s in _EMPTY:
        return "none"
    if "out of frame" in s:
        return "out_of_frame"
    if "in frame" in s:
        return "in_frame"
    return "other"


def call_genes(call):
    return {g for g in (call["gene1"], call["gene2"]) if g not in _EMPTY}


def call_effect(call, gene):
    """e.g. 'exonic|in_frame'; both sides listed if both breakpoints hit the gene."""
    sites = sorted(site_class(call["site" + side]) for side in ("1", "2") if call["gene" + side] == gene)
    return "+".join(sites) + "|" + frame_class(call["fusion"])


def gene_rows(results, gene_list):
    """One row per (match result, cancer gene it touches)."""
    rows = []
    for r in results:
        genes = set()
        for c in (r["base"], r["new"]):
            if c is not None:
                genes |= call_genes(c)
        for gene in sorted(g for g in genes if g in gene_list):
            eff_base = call_effect(r["base"], gene) if r["base"] is not None else ""
            eff_new = call_effect(r["new"], gene) if r["new"] is not None else ""
            category = r["category"]
            if category.startswith("shared") and eff_base != eff_new:
                category = "effect_changed"
            rows.append({
                "gene": gene,
                "impact": "yes" if gene_list[gene] else "no",
                "category": category,
                "effect_base": eff_base,
                "effect_new": eff_new,
                "result": r,
            })
    return rows
