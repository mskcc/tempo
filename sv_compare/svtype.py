"""Normalize SV records from any caller to TRA, INS, INV, DEL, DUP (or BND if unresolved)."""
import re

TYPES = ("TRA", "INS", "INV", "DEL", "DUP", "BND")

_BND_ALT = re.compile(r"([\[\]])([^\[\]:]+):(\d+)([\[\]])")
_CT_STRANDS = {"3to5": "+-", "5to3": "-+", "3to3": "++", "5to5": "--"}
_STRAND_TYPES = {"+-": "DEL", "-+": "DUP", "++": "INV", "--": "INV"}


def base_type(svtype):
    """'DEL:TR' -> 'DEL'; also upper-cases."""
    return str(svtype).split(":")[0].upper() if svtype else ""


def bnd_partner(alt):
    """Parse a VCF breakend ALT. Return (chrom, pos, strands) or None.

    t[p[ -> '+-'   t]p] -> '++'   ]p]t -> '-+'   [p[t -> '--'
    """
    m = _BND_ALT.search(alt)
    if not m:
        return None
    strand_a = "+" if alt.index(m.group(0)) > 0 else "-"
    strand_b = "-" if m.group(1) == "[" else "+"
    return m.group(2), int(m.group(3)), strand_a + strand_b


def strands_from_info(info):
    if "STRANDS" in info:
        return str(info["STRANDS"])[:2]
    if "CT" in info:
        return _CT_STRANDS.get(info["CT"], "")
    if "INV3" in info:
        return "++"
    if "INV5" in info:
        return "--"
    return ""


def classify(chrom_a, chrom_b, strands):
    if chrom_a != chrom_b:
        return "TRA"
    return _STRAND_TYPES.get(strands, "BND")


def _flip(strands):
    return strands[::-1] if len(strands) == 2 else strands


def order_breakpoints(call):
    """Put the lexically smaller (chrom, pos) first so mates and runs line up."""
    if (call["chrom_b"], call["pos_b"]) < (call["chrom_a"], call["pos_a"]):
        call["chrom_a"], call["chrom_b"] = call["chrom_b"], call["chrom_a"]
        call["pos_a"], call["pos_b"] = call["pos_b"], call["pos_a"]
        call["strands"] = _flip(call["strands"])
    return call


def normalize_raw(rec):
    """Turn a read_vcf() record into a breakpoint dict with a normalized svtype."""
    info = rec["info"]
    declared_raw = info.get("SVTYPE", "")
    declared = base_type(declared_raw)
    tandem_repeat = ":TR" in str(declared_raw) or ":TR" in rec["alt"]
    partner = bnd_partner(rec["alt"])
    if declared in ("BND", "TRA", "") and partner:
        chrom_b, pos_b, strands = partner
        svtype = classify(rec["chrom"], chrom_b, strands)
    else:
        chrom_b = info.get("CHR2", rec["chrom"])
        pos_b = int(info.get("POS2", info.get("END", rec["pos"])))
        strands = strands_from_info(info)
        if declared in ("DEL", "DUP", "INV", "INS") and chrom_b == rec["chrom"]:
            svtype = declared
        else:
            svtype = classify(rec["chrom"], chrom_b, strands)
    call = {
        "id": rec["id"],
        "chrom_a": rec["chrom"],
        "pos_a": rec["pos"],
        "chrom_b": chrom_b,
        "pos_b": pos_b,
        "strands": strands,
        "svtype": svtype,
        "tr": tandem_repeat,
        "passed": rec["filter"] in ("PASS", "."),
        "event": event_key(rec),
    }
    return order_breakpoints(call)


def event_key(rec):
    """Key shared by the two mate records of one breakend event."""
    info = rec["info"]
    if "EVENT" in info:
        return "event:" + str(info["EVENT"])
    if "MATEID" in info:
        return "mate:" + "|".join(sorted([rec["id"], str(info["MATEID"])]))
    if ":" in rec["id"]:  # SvABA ids look like 1234:1 / 1234:2
        return "svaba:" + rec["id"].rsplit(":", 1)[0]
    return "id:" + rec["id"]
