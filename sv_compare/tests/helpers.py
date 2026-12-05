"""Writers for small synthetic VCF and bedpe files used in tests."""
import gzip
import os

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"
)


def write_vcf(dirpath, name, records):
    """records: list of (chrom, pos, id, alt, filter, info) tuples."""
    path = os.path.join(str(dirpath), name)
    parent = os.path.dirname(path)
    if not os.path.isdir(parent):
        os.makedirs(parent)
    with gzip.open(path, "wt") as fh:
        fh.write(VCF_HEADER)
        for chrom, pos, vid, alt, filt, info in records:
            fields = [chrom, str(pos), vid, "N", alt, ".", filt, info, "GT", "0/1", "0/0"]
            fh.write("\t".join(fields) + "\n")
    return path


BEDPE_COLS = [
    "#CHROM_A", "START_A", "END_A", "CHROM_B", "START_B", "END_B", "ID", "QUAL",
    "STRAND_A", "STRAND_B", "TYPE", "FILTER", "NAME_A", "REF_A", "ALT_A", "NAME_B",
    "REF_B", "ALT_B", "INFO_A", "INFO_B", "FORMAT", "TUMOR", "NORMAL",
    "TUMOR_ID", "NORMAL_ID", "gene1", "site1", "gene2", "site2", "fusion",
]


def bedpe_row(chrom_a, pos_a, chrom_b, pos_b, strands, svtype, filt="PASS",
              callers="delly,manta", gene1=".", site1=".", gene2=".", site2=".",
              fusion=".", tumor="T1", normal="N1", sv_id="sv1"):
    n = len(callers.split(","))
    info = "SVTYPE={};Callers={};NumCallers={};NumCallersPass={}".format(svtype, callers, n, n)
    return {
        "#CHROM_A": chrom_a, "START_A": str(pos_a - 1), "END_A": str(pos_a + 1),
        "CHROM_B": chrom_b, "START_B": str(pos_b - 1), "END_B": str(pos_b + 1),
        "ID": sv_id, "QUAL": ".", "STRAND_A": strands[0], "STRAND_B": strands[1],
        "TYPE": svtype, "FILTER": filt, "NAME_A": sv_id, "REF_A": "N", "ALT_A": "<{}>".format(svtype),
        "NAME_B": ".", "REF_B": ".", "ALT_B": ".", "INFO_A": info, "INFO_B": ".",
        "FORMAT": "GT", "TUMOR": "0/1", "NORMAL": "0/0", "TUMOR_ID": tumor, "NORMAL_ID": normal,
        "gene1": gene1, "site1": site1, "gene2": gene2, "site2": site2, "fusion": fusion,
    }


def write_bedpe(dirpath, name, rows):
    path = os.path.join(str(dirpath), name)
    parent = os.path.dirname(path)
    if not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w") as fh:
        fh.write("##fileformat=BEDPE\n")
        fh.write("\t".join(BEDPE_COLS) + "\n")
        for row in rows:
            fh.write("\t".join(row[c] for c in BEDPE_COLS) + "\n")
    return path
