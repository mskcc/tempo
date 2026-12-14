process GermlineDellyCall {
  tag "${idNormal + '@' + svType}"

  publishDir "${params.outDir}/germline/${idNormal}/delly", mode: params.publishDirMode, pattern: "*delly.vcf.{gz,gz.tbi}"

  input:
    each svType
    tuple val(idNormal), val(target), path(bamNormal), path(baiNormal)
    tuple path(genomeFile), path(genomeIndex), path(svCallingExcludeRegions)

  output:
    tuple val(idNormal), val(target), path("${idNormal}_${svType}.delly.vcf.gz"), path("${idNormal}_${svType}.delly.vcf.gz.tbi"), emit: dellyFilter4CombineGermline
    tuple path("*delly.vcf.gz"), path("*delly.vcf.gz.tbi"), emit: dellyOutputGermline

  script:
  """
  delly sr \
    --threads ${task.cpus} \
    --svtype ${svType} \
    --genome ${genomeFile} \
    --exclude ${svCallingExcludeRegions} \
    --outfile ${idNormal}_${svType}.bcf \
    ${bamNormal}

  delly_samples=\$(bcftools query -l ${idNormal}_${svType}.bcf)
  if [ -z "\$delly_samples" ] ; then
    # Delly >= 2.x writes a BCF without sample columns when it finds no ${svType} calls,
    # and delly filter rejects it. Emit an empty VCF that keeps the sample column instead.
    bcftools view -h ${idNormal}_${svType}.bcf > delly_header.vcf
    sed -E '\$ s/(\\tFORMAT)?\$/\\tFORMAT\\t${idNormal}/' delly_header.vcf | \\
      bgzip -c > ${idNormal}_${svType}.delly.vcf.gz
  else
    delly filter \
      --filter germline \
      --outfile ${idNormal}_${svType}.filter.bcf \
      ${idNormal}_${svType}.bcf

    bcftools view --output-type z ${idNormal}_${svType}.filter.bcf > ${idNormal}_${svType}.delly.vcf.gz
  fi
  tabix --preset vcf ${idNormal}_${svType}.delly.vcf.gz
  """
}
