process RunLOHHLA {
  tag "${idTumor + "__" + idNormal}"

  publishDir "${params.outDir}/somatic/${outputPrefix}/lohhla", mode: params.publishDirMode

  input:
    tuple val(idNormal), val(target), val(idTumor), path(bamTumor), path(baiTumor), path(bamNormal), path(baiNormal), path(purityOut), val(placeHolder), path(hlahdResult)
    tuple path(hlaFasta), path(hlaDat)

  output:
    tuple path("*.DNA.HLAlossPrediction_CI.txt"), path("*DNA.IntegerCPN_CI.txt"), path("*.pdf"), path("*.RData"), optional: true, emit: lohhlaOutput
    tuple val(placeHolder), val(idTumor), val(idNormal), file("*.DNA.HLAlossPrediction_CI.txt"), file("*DNA.IntegerCPN_CI.txt"), emit: lohhla4Aggregate

  script:
  outputPrefix = "${idTumor}__${idNormal}"
  minCov = params.lohhla.minCoverageFilter
  """
  # HLA-HD *_final.result.txt -> LOHHLA names (HLA-A*02:01:01 -> hla_a_02_01_01), first best pair only.
  # A '-' (homozygous) or 'Not typed' slot is dropped: LOHHLA skips a gene with fewer than two alleles.
  grep -E "^(A|B|C)\t" ${hlahdResult} \\
    | awk -F'\\t' '{print \$2; print \$3}' \\
    | grep -vE '^(-|Not typed)?\$' \\
    | sed 's/^HLA-/hla_/; s/\\*/_/; s/:/_/g' \\
    | tr '[:upper:]' '[:lower:]' > hlahd.alleles.txt

  # Resolve each allele to an exact FASTA record: the record itself, else the first record that
  # extends it by whole fields (hla_a_02_01_01 -> hla_a_02_01_01_01). LOHHLA's own fallback is an
  # unanchored substring match (hla_a_02_01_1 can hit hla_a_02_01_10_01), so it is not relied on.
  grep '^>' ${hlaFasta} | sed 's/^>//; s/[[:space:]].*//' > hla_reference.names
  awk 'NR==FNR { n[++k] = \$1; has[\$1] = 1; next }
       { a = \$1
         if (a in has) { print a; ex++; next }
         r = ""; for (i = 1; i <= k; i++) if (index(n[i], a "_") == 1) { r = n[i]; break }
         if (r != "") { print r; pf++ } else { print a; miss++; print "RunLOHHLA: WARNING: " a " not in HLA reference" > "/dev/stderr" } }
       END { printf "RunLOHHLA: alleles exact=%d extended=%d missing=%d\\n", ex, pf, miss > "/dev/stderr" }' \\
    hla_reference.names hlahd.alleles.txt > massaged.winners.hla.txt

  # LOHHLAscript.R uses the purity row only if its name equals the region name, which it derives from
  # the tumor BAM name as unlist(strsplit(x, split = '.bam'))[1]; otherwise every copy number is NA.
  REGION=\$(Rscript --no-init-file -e 'cat(unlist(strsplit("${bamTumor.name}", split = ".bam"))[1])')
  PURITY=\$(grep Purity *_purity.out | grep -oP "[0-9\\.]+|NA+")
  PLOIDY=\$(grep Ploidy *_purity.out | grep -oP "[0-9\\.]+|NA+")
  if [[ "\$PURITY" == "NA" || "\$PLOIDY" == "NA" ]]; then
    echo "RunLOHHLA: WARNING: FACETS purity/ploidy is NA (purity=\$PURITY ploidy=\$PLOIDY); copy numbers will be NA" >&2
  fi
  cat <(echo -e "tumorPurity\\ttumorPloidy") <(echo -e "\${REGION}\\t\$PURITY\\t\$PLOIDY") > tumor_purity_ploidy.txt

  Rscript --no-init-file /lohhla/LOHHLAscript.R \\
    --patientId ${outputPrefix} \\
    --normalBAMfile ${bamNormal} \\
    --tumorBAMfile ${bamTumor} \\
    --HLAfastaLoc ${hlaFasta} \\
    --HLAexonLoc ${hlaDat} \\
    --CopyNumLoc tumor_purity_ploidy.txt \\
    --minCoverageFilter ${minCov} \\
    --hlaPath massaged.winners.hla.txt \\
    --gatkDir /picard-tools \\
    --novoDir /opt/conda/bin

  if [[ -f ${outputPrefix}.${minCov}.DNA.HLAlossPrediction_CI.txt ]]
  then
    sed -i "s/^\${REGION}/${outputPrefix}/g" ${outputPrefix}.${minCov}.DNA.HLAlossPrediction_CI.txt
  else
    rm -rf *.DNA.HLAlossPrediction_CI.txt
  fi

  if [[ -f ${outputPrefix}.${minCov}.DNA.IntegerCPN_CI.txt ]]
  then
    sed -i "s/^/${outputPrefix}\\t/g" ${outputPrefix}.${minCov}.DNA.IntegerCPN_CI.txt
    sed -i "0,/^${outputPrefix}\\t/s//sample\\t/" ${outputPrefix}.${minCov}.DNA.IntegerCPN_CI.txt
  else
    rm -rf *.DNA.IntegerCPN_CI.txt
  fi

  touch ${outputPrefix}.${minCov}.DNA.HLAlossPrediction_CI.txt
  touch ${outputPrefix}.${minCov}.DNA.IntegerCPN_CI.txt

  mv ${outputPrefix}.${minCov}.DNA.HLAlossPrediction_CI.txt ${outputPrefix}.DNA.HLAlossPrediction_CI.txt
  mv ${outputPrefix}.${minCov}.DNA.IntegerCPN_CI.txt ${outputPrefix}.DNA.IntegerCPN_CI.txt

  if find Figures -mindepth 1 | read
  then
    mv Figures/* .
    mv \${REGION}.minCoverage_${minCov}.HLA.pdf ${outputPrefix}.HLA.pdf
  fi
  """

  stub:
  outputPrefix = "${idTumor}__${idNormal}"
  """
  touch ${outputPrefix}.DNA.HLAlossPrediction_CI.txt ${outputPrefix}.DNA.IntegerCPN_CI.txt ${outputPrefix}.HLA.pdf ${outputPrefix}.hla_a.RData
  """
}
