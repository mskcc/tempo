"""Read Tempo's combined_svs/*.unfiltered.bedpe (svtools bedpe + merge INFO + iAnnotateSV)."""
from .svtype import base_type, classify, order_breakpoints
from .vcf import parse_info

ANNOTATION_COLUMNS = ("gene1", "site1", "gene2", "site2", "fusion")
# Swapped with the breakpoints so each side keeps its own annotation
PAIRED_COLUMNS = (("gene1", "gene2"), ("site1", "site2"))


def _mid(start, end):
    return (int(start) + int(end)) // 2


def read_bedpe(path):
    """Return a list of merged-call dicts. Missing annotation columns become '.'.

    Breakpoints are put in natural chromosome order (svtools writes karyotypic order) so
    merged calls line up with raw calls.
    """
    calls, header = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            row = dict(zip(header, fields))
            info = parse_info(row.get("INFO_A", "."))
            chrom_a, chrom_b = row["#CHROM_A"], row["CHROM_B"]
            strands = row["STRAND_A"] + row["STRAND_B"]
            declared = base_type(row["TYPE"])
            known = declared if declared in ("DEL", "DUP", "INV", "INS") and chrom_a == chrom_b else ""
            call = {
                "id": row["ID"],
                "chrom_a": chrom_a,
                "pos_a": _mid(row["START_A"], row["END_A"]),
                "chrom_b": chrom_b,
                "pos_b": _mid(row["START_B"], row["END_B"]),
                "strands": strands,
                "svtype": known,
                "filter": row["FILTER"],
                "passed": row["FILTER"] == "PASS",
                "callers": tuple(sorted(c for c in str(info.get("Callers", "")).split(",") if c)),
                "num_callers_pass": info.get("NumCallersPass", "."),
            }
            for col in ANNOTATION_COLUMNS:
                call[col] = row.get(col, ".") or "."
            order_breakpoints(call, PAIRED_COLUMNS)
            if not known:  # classify after ordering so type and strands agree
                call["svtype"] = classify(call["chrom_a"], call["chrom_b"], call["strands"])
            calls.append(call)
    return calls
