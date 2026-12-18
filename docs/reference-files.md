# Reference Files

This and associated pages in this section provide details on the provenance and generation of all reference files used in `dsl2.nf`. Usage of these files is defined in the [references configuration file](https://github.com/mskcc/tempo/blob/master/conf/references.config).

::: tip Note
All reference files described herein are in assembly GRCh37/hg19 of the human genome.
:::

## Genome Assembly

Part of the [GATK bundle](https://software.broadinstitute.org/gatk/download/bundle), also available [here](https://console.cloud.google.com/storage/browser/gatk-legacy-bundles/b37). Tempo uses the **human_g1k_v37_decoy** assembly of the genome.

## Genomic Intervals

BED files that specify the regions of the genome to consider for variant calling are specified in the [input files](running-the-pipeline.md#input-files).

### Exome Capture Platforms
For exomes, use BED file corresponding to the platform used for target capture. Currently, Juno reference files are configured to support:
- __AgilentExon_51MB__: SureSelectXT Human All Exon V4 from Agilent.
- __IDT_Exome__: xGen Exome Research Panel v1.0 from IDT.
- __IDT_Exome_v2__: xGen Exome Research Panel v2.0 from IDT.

::: tip Note
Contact us if you are interested in support for other sequencing assays or capture kits.
:::

The bait and target files are provided by the kit manufacturer. These are used to estimate bait- and target-level coverage metrics as well as for variant calling.

Tempo adds 5 bp to each end of the regions in the target file to make sure splice site mutations can be called. This is done by the pipeline itself (see [Custom target files](#custom-target-files)), equivalent to:
``` shell
bedtools slop \
    -g b37.chrom.sizes \
    -i targets.bed \
    -b 5 \
    > targets.plus5bp.bed
```

### Callable Regions for Genomes
For genomes, a list of "callable" regions from GATK's bundle is used. This is converted from an interval list to a BED file:
```shell
gatk IntervalListToBed \
    --INPUT b37_wgs_calling_regions.v1.interval_list \
    --OUTPUT b37_wgs_calling_regions.v1.bed
```

## Custom target files

Target files have already been set up for Agilent and IDT exome baits and can be used readily with Tempo. Read this section if you have a different target design in mind.

### Required files

For each bait set, you only need to supply two BED files:

* `targets.bed`: The regions targeted by the bait set, as obtained from the provider of the bait set. Provide the regions **without** padding; Tempo adds the 5 bp padding itself. If you only have the file in gzipped format, please run `zcat <targets>.bed.gz > targets.bed`.
* `baits.bed`: The bait (probe) regions, also obtained from the provider of the bait set. If a bait BED file is not available, copy or link `targets.bed` to `baits.bed`.

Both files must use the same contig names as the reference genome (e.g. `1`, `2`, ..., `X`, `Y`, `MT` for GRCh37, without a `chr` prefix). Only the first three columns are used, and the files do not need to be sorted or merged beforehand.

From these two files, Tempo's `CreateBaitsetFiles` process creates everything else it needs for each bait set at runtime:

| File created by Tempo | How it is made | Used for |
|:---|:---|:---|
| targets/baits BED | `targets.bed` / `baits.bed` sorted and merged with `bedtools` | input to all of the files below |
| targets/baits interval lists | `gatk BedToIntervalList` against the reference sequence dictionary | `CollectHsMetrics` |
| targets + 5 bp BED (plain, and `bgzip`-ed with `tabix` index) | `bedtools slop -b 5` | scattered intervals for variant calling, Strelka2 call regions, Qualimap and Alfred QC |
| coding BED | targets intersected with the assembly's [coding regions BED](#coding-regions), then sorted and merged | TMB calculation |

You no longer need to make interval lists, padded or compressed target files, or a per-bait-set `coding.bed` yourself.

### Input to Tempo

Designate a folder for your target files. This folder is given to Tempo with the parameter `--targets_base`. Inside it, bait sets are grouped by assay type (`exome` or `genome`, matching `--assayType`), with one folder per bait set:
``` shell
<targets_base folder>
├── exome
│   ├── <target name 1>
│   │   ├── baits.bed
│   │   └── targets.bed
│   └── <target name 2>
│       ├── baits.bed
│       └── targets.bed
└── genome
    └── wgs
        ├── baits.bed
        └── targets.bed
```
You can have as many bait sets as you like. The name of each bait set folder is the value to use in the `TARGET` column of the [mapping file](running-the-pipeline.md#input-files). Files can be copied or linked (soft or hard links), but must be named exactly `targets.bed` and `baits.bed`. For example:
``` shell
<targets_base folder>/exome/agilent/
├── baits.bed -> ../../../baits/AgilentExon_51MB_b37_v3_baits.bed
└── targets.bed -> ../../../targets/AgilentExon_51MB_b37_v3_targets.bed
```

When running Tempo, use the parameter `--targets_base <targets_base folder>` so that Nextflow will know where to find your target files. Only the bait sets under `<targets_base>/<assayType>` are available in a run. With `--assayType genome`, the bait set must be named `wgs`, and its `targets.bed` and `baits.bed` should both contain the [callable regions for genomes](#callable-regions-for-genomes).

## Coding Regions

TMB is calculated over the coding regions covered by each bait set. Tempo builds this per bait set (see above) from a single coding regions BED for each reference assembly, which is set as `codingRegions` in the [references configuration file](https://github.com/mskcc/tempo/blob/master/conf/references.config). Unlike the target files, this file does not change between bait sets.

The file can be regenerated with [`scripts/make_coding_regions.sh`](https://github.com/mskcc/tempo/blob/master/scripts/make_coding_regions.sh), which requires `bedtools`:
``` shell
# GRCh37: writes ensGene.all_CODING_exons.reference.bed
scripts/make_coding_regions.sh --genome GRCh37

# GRCh38: writes gencodeV49.all_CODING_exons.reference.bed
scripts/make_coding_regions.sh --genome GRCh38 --gencode-version 49
```
Run `scripts/make_coding_regions.sh --help` for all options, including using a local copy of the annotation table instead of downloading it.

The script downloads a gene annotation table from the UCSC Genome Browser: the Ensembl Genes table (`ensGene`) for hg19, or the GENCODE comprehensive table (`wgEncodeGencodeCompV<N>`) for hg38. It then:
1. takes the exons of all transcripts with an annotated coding sequence (CDS),
2. intersects them with the coding span (CDS start to CDS end) of every transcript in the table,
3. sorts and merges the result, and for GRCh37 removes the `chr` prefix from contig names.

For GRCh37, this reproduces the file distributed with Tempo exactly (tested with `bedtools` v2.31.1), and the script warns if the downloaded table differs from the one originally used.

::: tip Note
Because exons are intersected with the coding *span* of every transcript (which includes introns), the result also contains untranslated exon sequence that falls within another transcript's coding span. For GRCh37 this makes the file larger (about 47 Mb) than the strict set of coding exons (about 37 Mb), which is what the UCSC Table Browser's "Coding Exons" output gives.
:::

## RepeatMasker and Mappability Blacklist
BED files with genomic repeat and mappability information are used to annotate the VCFs with somatic and germline SNV/indels. These data are from [RepeatMasker](http://www.repeatmasker.org/) and the [ENCODE consortium](http://rohsdb.cmb.usc.edu/GBshape/ENCODE/index.html), and the files are retrieved from the [UCSC Genome Browser](https://genome.ucsc.edu) and parsed as such:

``` shell
wget http://hgdownload.cse.ucsc.edu/goldenPath/hg19/database/rmsk.txt.gz
gunzip rmsk.txt.gz
cut -f6-8,12 rmsk.txt | \
    grep -e "Low_complexity" -e "Simple_repeat" | \
    sed 's/^chr//g'> rmsk_mod.bed
bgzip rmsk_mod.bed
tabix --preset bed rmsk_mod.bed.gz

wget http://hgdownload.cse.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/wgEncodeDacMapabilityConsensusExcludable.bed.gz
gunzip wgEncodeDacMapabilityConsensusExcludable.bed.gz
sed -i 's/^chr//g' wgEncodeDacMapabilityConsensusExcludable.bed
bgzip wgEncodeDacMapabilityConsensusExcludable.bed
tabix --preset bed wgEncodeDacMapabilityConsensusExcludable.bed.gz
``` 

## Preferred Transcript Isoforms
The `--custom-enst` argument to vcf2maf takes a list of preferred gene transcript isoforms which mutations are mapped onto. We supply a consensus list of [`isoform_overrides_at_mskcc` and `isoform_overrides_uniprot`](https://github.com/mskcc/vcf2maf/tree/master/data), generated as such:
``` r
t1 = readr::read_tsv('isoform_overrides_at_mskcc')
t2 = readr::read_tsv('isoform_overrides_uniprot')
t2 %>%
    dplyr::filter(gene_name %nin% t1$gene_name) %>%
    dplyr::bind_rows(., t1) %>%
    readr::write_tsv('isoforms')
```

## Hotspot Annotation
Three types of mutation hotspots are annotated in the somatic MAF. These include SNV, indel in linear space as well as SNV hotspots in 3D space. These are annotated with the [annotateMaf package](https://github.com/taylor-lab/annotateMaf). 

## OncoKB Annotation
Functional mutation effects and predicted oncogenicity of variants, as well as level of clinical actionability are from [OncoKB](https://oncokb.org) and annotated using the [OncoKB annotator](https://github.com/oncokb/oncokb-annotator).

## BRCA Exchange Annotation
Annotation of germline variants in _BRCA1_ and _BRCA2_ is carried out with the [annotateMaf package](https://github.com/taylor-lab/annotateMaf). This includes variant-level annotation from the ENIGMA consortium and ClinVar.

## Structural Variant Calling

Delly provides and takes as an argument a [file of regions](https://github.com/dellytools/delly/tree/master/excludeTemplates) to _exclude_ from variant calling. This excludes telomeres and centromeres from auto- and allosomes as well as any other contig.

For Manta, subtract these regions from a bed file of the whole genome to generate a list of regions to _include_. First clean up the file provided by Delly, since it is not in `bed` format:
``` shell
grep -Ev "chr|MT|GL00|NC|hs37d5" human.hg19.excl.tsv > human.hg19.excl.clean.bed
bedtools subtract -a b37.bed -b human.hg19.excl.clean.bed > b37.minusDellyExclude.bed
```

For BRASS, Tempo is using a pre-built reference packages linked to [Sanger's dockstore registry](ftp://ftp.sanger.ac.uk/pub/cancer/dockstore/human/). To download references for GRCh37:
``` shell
wget ftp://ftp.sanger.ac.uk/pub/cancer/dockstore/human/VAGrENT_ref_GRCh37d5_ensembl_75.tar.gz
tar -xzvf VAGrENT_ref_GRCh37d5_ensembl_75.tar.gz
wget ftp://ftp.sanger.ac.uk/pub/cancer/dockstore/human/CNV_SV_ref_GRCh37d5_brass6+.tar.gz
tar -xzvf CNV_SV_ref_GRCh37d5_brass6+.tar.gz
# grab CNV_SV_ref/brass and VAGrENT_ref_GRCh37d5_ensembl_75/vagrent
```
GRCh38 is also available from the same ftp server. To build a new reference, follow the instructions on the [BRASS wiki](https://github.com/cancerit/BRASS/wiki).

## Structural Variant Annotation

The bed and bedpe files used for the flags `pcawg_blacklist_bed`,`pcawg_blacklist_bedpe`, `pcawg_blacklist_fb_bedpe` and `pcawg_blacklist_te_bedpe` are sourced from the [SV merging tool used in the PCAWG paper](https://bitbucket.org/weischenfeldt/pcawg_sv_merge/src/docker/data/blacklist_files/). They can be downloaded as follows: 
``` shell
wget https://api.bitbucket.org/2.0/repositories/weischenfeldt/pcawg_sv_merge/src/docker/data/blacklist_files/pcawg6_blacklist.slop.bed.gz
wget https://api.bitbucket.org/2.0/repositories/weischenfeldt/pcawg_sv_merge/src/docker/data/blacklist_files/pcawg6_blacklist.slop.bedpe.gz
wget https://api.bitbucket.org/2.0/repositories/weischenfeldt/pcawg_sv_merge/src/docker/data/blacklist_files/pcawg6_blacklist_foldback_artefacts.slop.bedpe.gz
wget https://api.bitbucket.org/2.0/repositories/weischenfeldt/pcawg_sv_merge/src/docker/data/blacklist_files/pcawg6_blacklist_TE_pseudogene.bedpe.gz
```

Structural variants are also filtered with RepeatMasker and Mappability blacklists, whose preparation are described in [one of the above sections](#repeatMasker-and-mappability-blacklist).
