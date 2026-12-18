#!/usr/bin/env bash
#
# Regenerate Tempo's per-assembly coding regions BED (the `codingRegions`
# reference in conf/references.config), used together with each bait set's
# targets to calculate TMB.
#
# Method: exons of transcripts with an annotated CDS (cdsStart < cdsEnd),
# intersected with the coding span (cdsStart..cdsEnd) of every transcript,
# then sorted and merged. Note that because the spans include introns, this
# also keeps untranslated exon sequence that lies within another transcript's
# coding span. For GRCh37 this reproduces ensGene.all_CODING_exons.reference.bed
# exactly (tested with bedtools v2.31.1).
#
#   GRCh37: UCSC hg19 Ensembl Genes table (ensGene); "chr" prefix removed (b37 naming)
#   GRCh38: UCSC hg38 GENCODE comprehensive table (wgEncodeGencodeCompV<N>); "chr" prefix kept
#
# Requires: bash, curl or wget, gzip, awk, sort, bedtools

set -euo pipefail

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  -g, --genome GRCh37|GRCh38   Assembly to build for (default: GRCh37)
  -v, --gencode-version N      GENCODE version for GRCh38 (default: 49)
  -i, --input FILE             Use a local copy of the UCSC table (.txt.gz) instead of downloading it
  -o, --output FILE            Output BED (default: ensGene.all_CODING_exons.reference.bed for GRCh37,
                               gencodeV<N>.all_CODING_exons.reference.bed for GRCh38)
  -h, --help                   Show this help
EOF
}

genome="GRCh37"
gencode_version="49"
input=""
output=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -g|--genome)          genome="$2"; shift 2 ;;
    -v|--gencode-version) gencode_version="$2"; shift 2 ;;
    -i|--input)           input="$2"; shift 2 ;;
    -o|--output)          output="$2"; shift 2 ;;
    -h|--help)            usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

case "$genome" in
  GRCh37)
    table="ensGene"
    url="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ensGene.txt.gz"
    # sha256 of the hg19 ensGene.txt.gz used to build Tempo's GRCh37 file
    expected_sha256="4b9a0893c41e1f5186f3f58ad52a977eaac3c70e86dc86f7e94ab00de679ac42"
    strip_chr=true
    output="${output:-ensGene.all_CODING_exons.reference.bed}"
    ;;
  GRCh38)
    table="wgEncodeGencodeCompV${gencode_version}"
    url="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/${table}.txt.gz"
    expected_sha256=""
    strip_chr=false
    output="${output:-gencodeV${gencode_version}.all_CODING_exons.reference.bed}"
    ;;
  *)
    echo "Unsupported --genome '$genome' (use GRCh37 or GRCh38)" >&2
    exit 1
    ;;
esac

command -v bedtools >/dev/null || { echo "bedtools not found in PATH" >&2; exit 1; }

workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT

# Get the UCSC table
if [[ -n "$input" ]]; then
  table_gz="$input"
else
  table_gz="$workdir/${table}.txt.gz"
  echo "Downloading $url"
  if command -v curl >/dev/null; then
    curl -fsSL -o "$table_gz" "$url"
  else
    wget -q -O "$table_gz" "$url"
  fi
fi
gzip -t "$table_gz" || { echo "$table_gz is not a valid gzip file" >&2; exit 1; }

if [[ -n "$expected_sha256" ]]; then
  if command -v sha256sum >/dev/null; then
    actual_sha256=$(sha256sum "$table_gz" | cut -d' ' -f1)
  else
    actual_sha256=$(shasum -a 256 "$table_gz" | cut -d' ' -f1)
  fi
  if [[ "$actual_sha256" != "$expected_sha256" ]]; then
    echo "WARNING: $table table checksum differs from the one used for Tempo's $genome file;" >&2
    echo "         the output may not match the distributed file." >&2
  fi
fi

# Columns (genePred): 3 chrom, 7 cdsStart, 8 cdsEnd, 10 exonStarts, 11 exonEnds

# Exons of transcripts with an annotated CDS
gzip -dc "$table_gz" \
  | awk -F'\t' -v OFS='\t' '$7 < $8 {
      n = split($10, s, ","); split($11, e, ",")
      for (i = 1; i < n; i++) print $3, s[i], e[i]
    }' > "$workdir/coding_tx_exons.bed"

# Coding span of every transcript. Non-coding transcripts have a zero-length
# span (cdsStart == cdsEnd); pad it by 1 bp on each side, as bedtools does
# internally for zero-length intervals, clamping at 0.
gzip -dc "$table_gz" \
  | awk -F'\t' -v OFS='\t' '{
      if ($7 == $8) print $3, ($7 > 0 ? $7 - 1 : 0), $8 + 1
      else          print $3, $7, $8
    }' > "$workdir/cds_spans.bed"

bedtools intersect -a "$workdir/coding_tx_exons.bed" -b "$workdir/cds_spans.bed" \
  | LC_ALL=C sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  | if $strip_chr; then sed 's/^chr//'; else cat; fi \
  > "$output"

echo "Wrote $output ($(wc -l < "$output" | tr -d ' ') regions)"
