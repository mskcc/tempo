process HlaHdToWinners {
  tag "${idNormal}"

  input:
    tuple val(idNormal), val(target), path(hlahdResult)

  output:
    tuple val(idNormal), val(target), path("${idNormal}.hla.txt"), emit: hlaOutput

  script:
  // POLYSOLVER winners.hla.txt layout for RunNeoantigen and MetaDataParser; see bin/hlahd_to_winners.py
  """
  hlahd_to_winners.py ${hlahdResult} ${idNormal}.hla.txt
  """

  stub:
  """
  printf "HLA-A\\thla_a_01_01_01_01\\thla_a_01_01_01_01\\nHLA-B\\thla_b_15_02_01\\thla_b_15_02_01\\nHLA-C\\thla_c_01_02_01\\thla_c_01_02_01\\n" > ${idNormal}.hla.txt
  """
}
