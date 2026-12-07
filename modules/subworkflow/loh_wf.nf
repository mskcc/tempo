include { HLAHD_FROM_BAM }             from '../../subworkflows/msk/hlahd_from_bam/main'
include { HlaHdToWinners }             from '../process/LoH/HlaHdToWinners'
include { RunLOHHLA }                  from '../process/LoH/RunLOHHLA'

workflow loh_wf
{
  take:
    bams          // [ idNormal, target, bamNormal, baiNormal ]
    bamFiles
    facetsPurity

  main:
    referenceMap = params.referenceMap
    targetsMap   = params.targetsMap

    // HLA typing with HLA-HD on the normal BAM (replaces POLYSOLVER).
    // smallGRCh37 test data has no HLA reads; use a fixed HLA-HD result instead.
    if (params.genome == 'smallGRCh37') {
      hlahdResult = bams.map{ idNormal, target, bam, bai ->
        [ idNormal, target, file("${projectDir}/modules/process/LoH/assets/smallGRCh37_final.result.txt") ] }
    } else {
      HLAHD_FROM_BAM(
        bams.map{ idNormal, target, bam, bai -> [ [id: idNormal, target: target], bam, bai ] },
        false   // keep RevertSam: Tempo BQSR uses --emit-original-quals
      )
      hlahdResult = HLAHD_FROM_BAM.out.result.map{ meta, result -> [ meta.id, meta.target, result ] }
    }

    // POLYSOLVER-format alleles for RunNeoantigen and MetaDataParser
    HlaHdToWinners(hlahdResult)
    hlaOutput = HlaHdToWinners.out.hlaOutput.map{ ["placeHolder"] + it }

    bamFiles.combine(facetsPurity, by: [0,1,2])
            .combine(hlahdResult.map{ ["placeHolder"] + it }, by: [1,2])
            .set{ mergedChannelLOHHLA }

    RunLOHHLA(mergedChannelLOHHLA,
            Channel.value([referenceMap.hlaFasta, referenceMap.hlaDat]))

  emit:
    hlaOutput            = hlaOutput
    hlahdResult          = hlahdResult
    lohhla4Aggregate     = RunLOHHLA.out.lohhla4Aggregate
}
