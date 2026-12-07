#!/usr/bin/env python3
"""Convert an HLA-HD *_final.result.txt to POLYSOLVER's winners.hla.txt layout.

    hlahd_to_winners.py <sample>_final.result.txt <sample>.hla.txt

Output: exactly three rows, HLA-A, HLA-B, HLA-C, each with two alleles in POLYSOLVER naming
(HLA-A*02:01:01 -> hla_a_02_01_01). RunNeoantigen (neoantigen-dev 0.3.3) and MetaDataParser
read this layout. RunLOHHLA reads the HLA-HD file directly.

- Only the first best pair is used; HLA-HD may list more pairs in later columns.
- A '-' in the second slot is HLA-HD's homozygous call: the first allele is copied into it,
  and the number of such genes is logged.
- An untyped or missing gene, a 1-field call, a wrong-locus allele or a '-' in the first slot
  exits non-zero and writes nothing. The usual cause of all genes being untyped is an HLA
  region with no reads (wrong contig name for the genome build).
Stdlib only.
"""
import re
import sys

GENES = ("A", "B", "C")
ALLELE_RE = re.compile(r"^HLA-([A-Z]+)\*([0-9]{2,3}(?::[0-9]{2,4}[A-Z]?)+|[0-9]{2,3}[A-Z]?)$")


def fail(msg):
    sys.stderr.write("hlahd_to_winners: ERROR: %s\n" % msg)
    return 1


def to_polysolver(allele, gene):
    m = ALLELE_RE.match(allele.strip())
    if not m or m.group(1) != gene:
        raise ValueError("malformed or wrong-locus allele for HLA-%s: %r" % (gene, allele))
    fields = m.group(2).split(":")
    if len(fields) < 2:
        raise ValueError("1-field call for HLA-%s: %r (need at least 2 fields)" % (gene, allele))
    return "hla_%s_%s" % (gene.lower(), "_".join(fields).lower())


def main(argv):
    if len(argv) != 2:
        return fail("usage: hlahd_to_winners.py <final.result.txt> <out.hla.txt>")
    src, dst = argv
    calls = {}
    with open(src) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if cols and cols[0] in GENES and len(cols) >= 3:
                calls[cols[0]] = (cols[1].strip(), cols[2].strip())
    rows, n_hom = [], 0
    for gene in GENES:
        if gene not in calls:
            return fail("HLA-%s missing from %s (check reads in the HLA region)" % (gene, src))
        a1, a2 = calls[gene]
        if a1 in ("", "-", "Not typed"):
            return fail("HLA-%s not typed in %s (check reads in the HLA region)" % (gene, src))
        if a2 == "-":
            a2, n_hom = a1, n_hom + 1
        try:
            rows.append("HLA-%s\t%s\t%s" % (gene, to_polysolver(a1, gene), to_polysolver(a2, gene)))
        except ValueError as e:
            return fail(str(e))
    with open(dst, "w") as out:
        out.write("\n".join(rows) + "\n")
    sys.stderr.write("hlahd_to_winners: genes=3 homozygous=%d\n" % n_hom)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
