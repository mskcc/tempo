process SomaticMergeSVs {
  tag "${idTumor}__${idNormal}"

  publishDir "${params.outDir}/somatic/${outputPrefix}/combined_svs/intermediate_files", mode: params.publishDirMode, pattern: "*.merged.vcf.{gz,gz.tbi}"
  publishDir "${params.outDir}/somatic/${outputPrefix}/combined_svs/intermediate_files", mode: params.publishDirMode, pattern: "*.merged.raw.vcf.{gz,gz.tbi}"

  input:
    tuple val(idTumor), val(idNormal), val(target), 
      path(Vcfs), path(Tbis),
      val(callerNames)
    path(custom_scripts) 

  output:
    tuple val(idTumor), val(idNormal), val(target), path("${outputPrefix}.merged.vcf.gz"), path("${outputPrefix}.merged.vcf.gz.tbi"), emit: SVCallsCombinedVcf
    path("${outputPrefix}.merged.raw.vcf.{gz,gz.tbi}")

  script:
  outputPrefix = "${idTumor}__${idNormal}"
  // keep each caller name with its VCF while sorting, and don't sort callerNames in place
  def callerVcfs = [callerNames, Vcfs].transpose().sort(false) { it[0] }
  def labelparam = callerVcfs.collect { it[0] }.join(",")
  def inVCFs = callerVcfs.collect { it[1] }.join(" ")
  passMin = callerNames.size() > 2 ? 2 : 1
  """
  mergesvvcf \\
    -n -m 1 \\
    -l ${labelparam} \\
    -o ${outputPrefix}.merged.raw.vcf \\
    -f -d -s -v \\
    ${inVCFs}

  cat ${outputPrefix}.merged.raw.vcf | \\
    awk -F"\\t" -v OFS="\\t" '\$1 ~ /^#/ && \$1 !~ /^##/ && \$1 !~ /^#CHROM/{next;}{for(i=1; i<=NF; i++) if(\$i ~ /^ *\$/) \$i = "."; print \$0}' | \\
  bcftools sort --temp-dir ./ \\
    > ${outputPrefix}.merged.clean.anon.vcf

  bcftools annotate \\
    --set-id 'TEMPO_%INFO/SVTYPE\\_%CHROM\\_%POS\\_%INFO/CHR2\\_%INFO/END\\_%INFO/STRANDS' \\
    -o ${outputPrefix}.merged.clean.vcf \\
    ${outputPrefix}.merged.clean.anon.vcf

  python ${custom_scripts}/filter-sv-vcf.py \\
    --input ${outputPrefix}.merged.clean.vcf \\
    --output ${outputPrefix}.merged.clean.corrected.vcf \\
    --min ${passMin}

  bcftools view \\
    --samples ${idTumor},${idNormal} \\
    --output-type z \\
    --output-file ${outputPrefix}.merged.vcf.gz \\
    ${outputPrefix}.merged.clean.corrected.vcf
  
  tabix --preset vcf ${outputPrefix}.merged.vcf.gz 

  bcftools view -O z -o ${outputPrefix}.merged.raw.vcf.gz ${outputPrefix}.merged.raw.vcf
  """
}
