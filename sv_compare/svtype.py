"""Normalize SV records from any caller to TRA, INS, INV, DEL, DUP (or BND if unresolved)."""
import re

TYPES = ("TRA", "INS", "INV", "DEL", "DUP", "BND")

_BND_ALT = re.compile(r"([\[\]])([^\[\]:]+):(\d+)([\[\]])")
_CT_STRANDS = {"3to5": "+-", "5to3": "-+", "3to3": "++", "5to5": "--"}
_STRAND_TYPES = {"+-": "DEL", "-+": "DUP", "++": "INV", "--": "INV"}
_DEFAULT_STRANDS = {"DEL": "+-", "DUP": "-+"}
_SEX_MITO_RANK = {"X": 1, "Y": 2, "M": 3, "MT": 3}
_SVABA_ID = re.compile(r"\d+:[12]$")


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


def chrom_key(chrom):
    """Natural chromosome order (leading 'chr' ignored): 1..22, X, Y, M/MT, then others lexically."""
    c = str(chrom)
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.isdigit():
        return (0, int(c), "")
    if c.upper() in _SEX_MITO_RANK:
        return (_SEX_MITO_RANK[c.upper()], 0, "")
    return (4, 0, c)


def order_breakpoints(call, paired_fields=()):
    """Put the breakpoint that comes first in natural (chrom, pos) order on side a.

    Raw calls and merged bedpe calls both go through here so they line up.
    Swapping sides also flips the strands and swaps each (field_a, field_b) in paired_fields.
    """
    if (chrom_key(call["chrom_b"]), call["pos_b"]) < (chrom_key(call["chrom_a"]), call["pos_a"]):
        call["chrom_a"], call["chrom_b"] = call["chrom_b"], call["chrom_a"]
        call["pos_a"], call["pos_b"] = call["pos_b"], call["pos_a"]
        call["strands"] = _flip(call["strands"])
        for field_a, field_b in paired_fields:
            call[field_a], call[field_b] = call[field_b], call[field_a]
    return call


def normalize_raw(rec):
    """Turn a read_vcf() record into a breakpoint dict with a normalized svtype."""
    info = rec["info"]
    declared_raw = info.get("SVTYPE", "")
    declared = base_type(declared_raw)
    tandem_repeat = ":TR" in str(declared_raw) or ":TR" in rec["alt"]
    partner = bnd_partner(rec["alt"])
    known = ""  # declared type we keep as is; otherwise classified from the ordered breakpoints
    if declared in ("BND", "TRA", "") and partner:
        chrom_b, pos_b, strands = partner
    else:
        chrom_b = info.get("CHR2", rec["chrom"])
        pos_b = int(info.get("POS2", info.get("END", rec["pos"])))
        strands = strands_from_info(info)
        if declared in ("DEL", "DUP", "INV", "INS") and chrom_b == rec["chrom"]:
            known = declared
    call = order_breakpoints({
        "id": rec["id"],
        "chrom_a": rec["chrom"],
        "pos_a": rec["pos"],
        "chrom_b": chrom_b,
        "pos_b": pos_b,
        "strands": strands,
        "svtype": known,
        "tr": tandem_repeat,
        "passed": rec["filter"] in ("PASS", "."),
        "event": event_key(rec),
    })
    # classify after ordering: a second mate (e.g. 1:5000 ]1:1000]N) has its strands flipped there
    if not known:
        call["svtype"] = classify(call["chrom_a"], call["chrom_b"], call["strands"])
    if not call["strands"]:  # e.g. Manta <DEL>/<DUP> carry no strand info
        call["strands"] = _DEFAULT_STRANDS.get(call["svtype"], "")
    return call


def event_key(rec):
    """Key shared by the two mate records of one breakend event."""
    info = rec["info"]
    # MATEID first: Manta gives both junctions of an inversion the same EVENT
    if "MATEID" in info:
        return "mate:" + "|".join(sorted([rec["id"], str(info["MATEID"])]))
    if "EVENT" in info:
        return "event:" + str(info["EVENT"])
    if _SVABA_ID.match(rec["id"]):  # SvABA mates: 1234:1 / 1234:2
        return "svaba:" + rec["id"].rsplit(":", 1)[0]
    if rec["id"] == ".":  # no id: one event per record
        return "pos:{}:{}:{}".format(rec["chrom"], rec["pos"], rec["alt"])
    return "id:" + rec["id"]
