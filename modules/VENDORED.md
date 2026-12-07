# Vendored modules

Copied by hand, not installed with `nf-core modules install`: Tempo's `modules/` already holds
`process/`, `subworkflow/` and `function/`, which nf-core tools reject as untracked directories.
When updating, copy from the source commit, keeping the directory layout. That layout is needed
because `subworkflows/msk/hlahd_from_bam/main.nf` includes `../../../modules/...`.

| Path | Source | Commit |
|---|---|---|
| `modules/msk/hlahd/` | github.com/mskcc-omics-workflows/modules `develop` | `ead6112` |
| `subworkflows/msk/hlahd_from_bam/` | github.com/mskcc-omics-workflows/modules `develop` | `ead6112` |
| `modules/nf-core/samtools/view/` | github.com/nf-core/modules `master` | `e2c3135` |
| `modules/nf-core/gatk4/revertsam/` | github.com/nf-core/modules `master` | `e2c3135` |
| `modules/nf-core/samtools/collate/` | github.com/nf-core/modules `master` | `e2c3135` |
| `modules/nf-core/samtools/fastq/` | github.com/nf-core/modules `master` | `e2c3135` |

Note: in nf-core `samtools/view`, `ext.args` is placed before the input file and `ext.args2` after it.
A region has to go in `ext.args2` (see `conf/hlahd.config`). The comment in `hlahd_from_bam/main.nf`
that says to put the region in `ext.args` is wrong.
