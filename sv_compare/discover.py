"""Locate Tempo SV outputs for each run and tumor/normal pair."""
import csv
import glob
import os

# Raw per-caller VCFs relative to <outDir>/somatic/<pair>/. '{pair}' is filled in.
# First existing match wins. Confirm against real outputs before running (plan Task 17).
RAW_PATTERNS = {
    "delly": ["delly/{pair}.delly.vcf.gz"],
    "manta": ["manta/{pair}.manta.vcf.gz"],
    "svaba": ["svaba/*.svaba.somatic.sv.vcf.gz"],
    "brass": ["brass/*.annot.vcf.gz", "brass/*.vcf.gz"],
}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_runs(path):
    """runs.tsv columns: run, outDir, pairing."""
    return read_tsv(path)


def read_pairs(pairing_path):
    """Tempo pairing TSV -> list of 'TUMOR__NORMAL' pair names."""
    return ["{}__{}".format(r["TUMOR_ID"], r["NORMAL_ID"]) for r in read_tsv(pairing_path)]


def pair_paths(out_dir, pair):
    base = os.path.join(out_dir, "somatic", pair)
    raw = {}
    for caller, patterns in RAW_PATTERNS.items():
        for pattern in patterns:
            hits = sorted(glob.glob(os.path.join(base, pattern.format(pair=pair))))
            if hits:
                raw[caller] = hits[0]
                break
    return {
        "bedpe": os.path.join(base, "combined_svs", pair + ".unfiltered.bedpe"),
        "raw": raw,
    }
