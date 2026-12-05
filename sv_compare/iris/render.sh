#!/bin/bash
# Render an Iris job script from a template.
# Usage: render.sh <template> <out> <WORKROOT> <ASSAY wgs|wes> [RUN r0|r1|r2] [NXF_SETUP]
# Each value must be a single line: write a multi-command NXF_SETUP with ';' or '&&'
# (e.g. "module load java && module load nextflow"); newlines break the sed substitution.
set -euo pipefail
template=$1; out=$2; workroot=$3; assay=$4; run=${5:-}; nxf_setup=${6:-true}
case "$assay" in wgs) assaytype=genome ;; wes) assaytype=exome ;; *) echo "assay must be wgs or wes" >&2; exit 1 ;; esac
# escape characters special in a sed replacement with '#' delimiter (e.g. '&&' in NXF_SETUP)
esc() { printf '%s' "$1" | sed 's/[&#\\]/\\&/g'; }
sed -e "s#__WORKROOT__#$(esc "$workroot")#g" \
    -e "s#__ASSAYTYPE__#$(esc "$assaytype")#g" \
    -e "s#__ASSAY__#$(esc "$assay")#g" \
    -e "s#__RUN__#$(esc "$run")#g" \
    -e "s#__NXF_SETUP__#$(esc "$nxf_setup")#g" \
    "$template" > "$out"
echo "wrote $out"
