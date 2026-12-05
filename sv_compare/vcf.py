"""Minimal VCF reader (standard library only)."""
import gzip


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def parse_info(text):
    info = {}
    if text in (".", ""):
        return info
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True
    return info


def read_vcf(path):
    """Yield one dict per record: chrom, pos, id, alt, filter, info."""
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            yield {
                "chrom": f[0],
                "pos": int(f[1]),
                "id": f[2],
                "alt": f[4],
                "filter": f[6],
                "info": parse_info(f[7]),
            }
