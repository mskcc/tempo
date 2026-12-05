# SV Caller Upgrade Comparison Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run Tempo's somatic SV workflow on Iris with three configurations (baseline, Delly 1.5.0 + new SvABA, Delly 2.8.2 + new SvABA) and produce a per-SV, per-caller and cancer-gene comparison against the baseline.

**Architecture:** Two throwaway test branches build R1 and R2 on top of the Iris base branch. A standalone, standard-library-only Python package `sv_compare/` (on `tools/sv-compare`) reads each run's raw per-caller VCFs and `combined_svs/<pair>.unfiltered.bedpe`, matches calls against the baseline, attributes changes to callers, and writes TSVs, an HTML report and a de-identified JSON summary. Everything with sample data runs on Iris through `hpcgate`.

**Tech Stack:** Nextflow DSL2 (Tempo), Docker buildx, Singularity on Iris (SLURM), Python 3.6+ standard library, pytest (local tests only).

**Spec:** `docs/superpowers/specs/2026-12-04-sv-caller-upgrade-comparison-design.md`

---

## Ground rules for whoever executes this

- **Data handling (tacet):** sample IDs, per-sample coordinates and per-patient tables never enter git, this session's output, or any published page. On Iris, only print shapes, counts and aggregates (see the `sv_compare` stdout, which is aggregate-only). When listing files on Iris, strip pair names (examples below).
- **Iris access:** only through `hpcgate` (`run`, `submit`, `tail`, `history`, `status`). Never ssh/scp/rsync.
- **Git push:** a hook blocks `git push` from the agent for anything but the vault. Commit locally, then give the user the exact command to run, e.g. `! git -C /Users/anoronha/git/upgrade_sv_tempo push -u origin <branch>`.
- **Docker push** to `cmopipeline/*` is outward-facing: ask the user before pushing.
- Do not delete files (a hook blocks it); overwrite or leave them.
- Repo path: `/Users/anoronha/git/upgrade_sv_tempo`. Scratch: `$SCRATCH` = `/private/tmp/claude-503/-Users-anoronha-git-upgrade-sv-tempo/00273529-24a5-4d60-9467-7bc97f4026da/scratchpad`.

## File map

Pipeline test branches (code changes only on R2):

| File | R1 `test/iris-delly150-svaba` | R2 `test/iris-delly282-svaba` |
|---|---|---|
| `conf/containers.config` | from merges (delly 0.0.4, svaba 0.0.2) | delly → `0.0.5` |
| `containers/delly-bcftools/Dockerfile` | from merge (1.5.0) | rewritten for 2.8.2, multi-arch |
| `modules/process/SV/SomaticDellyCall.nf` | — | `delly call` → `delly sr` (+ TR normalization if needed) |
| `modules/process/GermSV/GermlineDellyCall.nf` | — | same |

`tools/sv-compare` branch (never merged into pipeline branches):

| File | Responsibility |
|---|---|
| `sv_compare/vcf.py` | minimal gz/plain VCF reader |
| `sv_compare/svtype.py` | normalize any caller's record to TRA/INS/INV/DEL/DUP(/BND), strands, mate key |
| `sv_compare/raw_counts.py` | load raw caller VCF (mates collapsed), counts, breakpoint index + nearest lookup |
| `sv_compare/bedpe.py` | read `unfiltered.bedpe` into merged-call dicts |
| `sv_compare/match.py` | one-to-one baseline↔new matching; PASS-flip explanations |
| `sv_compare/attribute.py` | per-caller attribution labels from raw calls |
| `sv_compare/genes.py` | OncoKB/IMPACT gene list, site/frame classes, gene rows |
| `sv_compare/discover.py` | runs.tsv, pairing TSV, output file locations |
| `sv_compare/report.py` | TSV/HTML writers, summaries, de-identified JSON |
| `sv_compare/cli.py` | command line entry point |
| `sv_compare/tests/*` | pytest tests on synthetic fixtures |
| `sv_compare/iris/*` | SLURM job templates + renderer for Iris |

---

## Phase A — Pipeline test branches

### Task 1: Create R1 branch `test/iris-delly150-svaba`

**Files:** merge only; verify `conf/containers.config`.

- [ ] **Step 1: Create the branch from the Iris base and merge both feature branches**

```bash
git -C /Users/anoronha/git/upgrade_sv_tempo fetch origin
git -C /Users/anoronha/git/upgrade_sv_tempo switch -c test/iris-delly150-svaba --no-track origin/feature/iris-migration-wgs
git -C /Users/anoronha/git/upgrade_sv_tempo merge --no-edit origin/feature/upgrade_delly_v150
git -C /Users/anoronha/git/upgrade_sv_tempo merge --no-edit origin/update/svaba
```

Expected: both merges complete without conflicts. If `conf/containers.config` conflicts, keep the base's `SomaticAnnotateMaf` line (`orgeraj/vep2mafonc:1.1.0`), Delly `0.0.4` and SvABA `0.0.2`.

- [ ] **Step 2: Verify container tags**

```bash
grep -n "delly-bcftools\|svaba:\|vep2mafonc" /Users/anoronha/git/upgrade_sv_tempo/conf/containers.config
```

Expected: three lines with `cmopipeline/delly-bcftools:0.0.4`, one with `cmopipeline/svaba:0.0.2`, one with `orgeraj/vep2mafonc:1.1.0`.

- [ ] **Step 3: Verify the iris profile and Delly command are present**

```bash
grep -n "iris" /Users/anoronha/git/upgrade_sv_tempo/nextflow.config | head -3
grep -n "delly call" /Users/anoronha/git/upgrade_sv_tempo/modules/process/SV/SomaticDellyCall.nf /Users/anoronha/git/upgrade_sv_tempo/modules/process/GermSV/GermlineDellyCall.nf
```

Expected: `iris {` profile found; `delly call` in both processes (1.5.0 still uses `call`).

- [ ] **Step 4: Ask the user to push**

Tell the user: `! git -C /Users/anoronha/git/upgrade_sv_tempo push -u origin test/iris-delly150-svaba`

### Task 2: Build the Delly 2.8.2 image (R2)

**Files:**
- Modify: `containers/delly-bcftools/Dockerfile` (full rewrite)

Why a rewrite: the current base `halllab/bcftools:v1.9` is amd64-only, so an arm64 build is impossible on it. Delly v2.8.2 publishes official binaries `delly-v2.8.2-linux-amd64` and `delly-v2.8.2-linux-arm64`; bcftools/tabix come from Ubuntu 22.04 (bcftools 1.13).

- [ ] **Step 1: Create the R2 branch from R1**

```bash
git -C /Users/anoronha/git/upgrade_sv_tempo switch -c test/iris-delly282-svaba test/iris-delly150-svaba
```

- [ ] **Step 2: Replace `containers/delly-bcftools/Dockerfile` with**

```dockerfile
FROM ubuntu:22.04

ARG TARGETARCH

LABEL maintainer="Anne Marie Noronha (noronhaa@mskcc.org)" \
      version.ubuntu="22.04" \
      version.delly="2.8.2" \
      version.bcftools="1.13" \
      version.image="0.0.5"

ENV delly_version=2.8.2

RUN apt-get update -y && apt-get install -y --no-install-recommends \
      bcftools \
      tabix \
      procps \
      libnss-sss \
      ca-certificates \
      curl \
    && rm -rf /var/lib/apt/lists/*

RUN curl -fsSL -o /usr/local/bin/delly \
      https://github.com/dellytools/delly/releases/download/v${delly_version}/delly-v${delly_version}-linux-${TARGETARCH} \
    && chmod +x /usr/local/bin/delly
```

- [ ] **Step 3: Build both platforms locally (no push yet)**

```bash
docker buildx create --name multiarch --use 2>/dev/null || docker buildx use multiarch
docker buildx build --platform linux/amd64,linux/arm64 -t cmopipeline/delly-bcftools:0.0.5 /Users/anoronha/git/upgrade_sv_tempo/containers/delly-bcftools
```

Expected: build succeeds for both platforms.

- [ ] **Step 4: Check the binary runs and its linking on each platform**

```bash
for a in amd64 arm64; do
  docker buildx build --platform linux/$a --load -t delly-check:$a /Users/anoronha/git/upgrade_sv_tempo/containers/delly-bcftools >/dev/null
  echo "== $a"; docker run --rm --platform linux/$a delly-check:$a sh -c 'delly 2>&1 | head -3; ldd /usr/local/bin/delly 2>&1 | head -5; bcftools --version | head -1; tabix --version | head -1'
done
```

Expected: Delly prints a 2.8.2 banner, `ldd` shows `not a dynamic executable` (static) or only libraries that resolve (no `not found`), bcftools 1.13, tabix 1.13. If `ldd` shows `not found` for boost/htslib libraries, add the matching Ubuntu runtime packages (e.g. `libboost-iostreams1.74.0 libboost-filesystem1.74.0 libboost-program-options1.74.0 libboost-date-time1.74.0 libhts3`) to the apt line and rebuild.

### Task 3: Verify the Delly 2.8.2 CLI against Tempo's processes

**Files:** none yet (findings feed Task 4).

- [ ] **Step 1: Print the help for the subcommands Tempo uses**

```bash
docker run --rm --platform linux/amd64 delly-check:amd64 sh -c 'delly sr 2>&1 | head -60; echo ====; delly filter 2>&1 | head -60'
```

- [ ] **Step 2: Check each flag**

Confirm in the output, and write the result in the Task 4 commit message:
- `delly sr`: `-t/--svtype`, `-g/--genome`, `-x/--exclude`, `-o/--outfile`
- `delly filter`: `-f/--filter` accepting `somatic` and `germline`, `-a/--altaf`, `-s/--samples`, `-o/--outfile`

If any flag was renamed, use the new name in Task 4. If `--svtype` is gone, drop it and change `SomaticDellyCall`/`GermlineDellyCall` to call all types once — then the `svTypes` scatter and `groupTuple(size: 5)` in `modules/subworkflow/sv_wf.nf` and `germlineSV_wf.nf` must change too; stop and ask the user before doing that.

### Task 4: Switch Tempo's Delly processes to `delly sr` and the 0.0.5 image

**Files:**
- Modify: `modules/process/SV/SomaticDellyCall.nf` (script block line `delly call \`)
- Modify: `modules/process/GermSV/GermlineDellyCall.nf` (script block line `delly call \`)
- Modify: `conf/containers.config` (3 Delly entries)

- [ ] **Step 1: Make the edits**

```bash
R=/Users/anoronha/git/upgrade_sv_tempo
sed -i '' 's/^  delly call \\$/  delly sr \\/' $R/modules/process/SV/SomaticDellyCall.nf $R/modules/process/GermSV/GermlineDellyCall.nf
sed -i '' 's#cmopipeline/delly-bcftools:0.0.4#cmopipeline/delly-bcftools:0.0.5#g' $R/conf/containers.config
git -C $R diff --stat
grep -n "delly sr\|delly call" $R/modules/process/SV/SomaticDellyCall.nf $R/modules/process/GermSV/GermlineDellyCall.nf
grep -c "delly-bcftools:0.0.5" $R/conf/containers.config
```

Expected: `delly sr` in both files, no `delly call`; count `3`.

- [ ] **Step 2: Commit**

```bash
git -C /Users/anoronha/git/upgrade_sv_tempo add containers/delly-bcftools/Dockerfile conf/containers.config modules/process/SV/SomaticDellyCall.nf modules/process/GermSV/GermlineDellyCall.nf
git -C /Users/anoronha/git/upgrade_sv_tempo commit -m "delly 2.8.2: multi-arch delly-bcftools:0.0.5, delly call -> delly sr"
```

### Task 5: Local smoke test of R1 and R2 (and Delly 2.8.2 SV-type labels)

**Files:** none in git. Worktrees and test data live outside the repo working tree.

- [ ] **Step 1: Tooling check**

```bash
java -version 2>&1 | head -1
docker info --format '{{.ServerVersion}}'
```

If Java is missing, stop and ask the user to install a JDK 17 (`brew install openjdk@17`, keg-only; prefix Nextflow commands with `export JAVA_HOME=/opt/homebrew/opt/openjdk@17 PATH=/opt/homebrew/opt/openjdk@17/bin:$PATH;`).

- [ ] **Step 2: Install Nextflow 25.04.7 into scratch**

The Iris base branch sets `nextflowVersion = '>=25.04.7'` and uses the `array` process directive; the 21.10.1 in `.travis.yml` cannot parse it.

```bash
mkdir -p $SCRATCH/nf25 && cd $SCRATCH/nf25 && curl -fsSL get.nextflow.io | NXF_VER=25.04.7 bash && ./nextflow -version | head -3
```

Use `$SCRATCH/nf25/nextflow` below. Nextflow 25 will not overwrite an existing `trace.txt`; delete-free workaround: pass `-with-trace trace-<run>-<n>.txt` with a new name per attempt.

- [ ] **Step 3: Build the 0.0.5 image for the local platform so the test profile can use it before it is pushed**

```bash
docker buildx build --load -t cmopipeline/delly-bcftools:0.0.5 /Users/anoronha/git/upgrade_sv_tempo/containers/delly-bcftools
```

- [ ] **Step 4: Worktrees + test data**

```bash
R=/Users/anoronha/git/upgrade_sv_tempo
git -C $R worktree add $SCRATCH/wt/r1 test/iris-delly150-svaba
git -C $R worktree add $SCRATCH/wt/r2 test/iris-delly282-svaba
mkdir -p $SCRATCH/testdata && cd $SCRATCH/testdata && \
  wget -O test-data.tar.gz --no-check-certificate 'https://drive.usercontent.google.com/download?export=download&confirm=no_antivirus&id=13zUVw4BZ0_5QAW7zmdCsZ_CZDHbNxyMV' && \
  tar -xzf test-data.tar.gz
ln -s $SCRATCH/testdata/test-data $SCRATCH/wt/r1/test-data
ln -s $SCRATCH/testdata/test-data $SCRATCH/wt/r2/test-data
```

(The Google Drive link is the one in `.travis.yml`; the test data is synthetic/public CI data.)

- [ ] **Step 5: Run the SV + germline SV workflows on each worktree**

```bash
for r in r1 r2; do
  cd $SCRATCH/wt/$r && $SCRATCH/nf/nextflow run dsl2.nf -profile test \
    --bamMapping tests/bamMapping.tsv --pairing tests/pairing.tsv \
    --workflows sv,germSV --outDir $SCRATCH/smoke/$r 2>&1 | tail -25
done
```

Run in the background if it is slow (amd64 images run under emulation on Apple silicon). Expected: both runs end with `Succeeded` and no `FAILED`/`IGNORED` tasks:

```bash
for r in r1 r2; do echo "== $r"; awk -F'\t' 'NR>1 {print $4, $6}' $SCRATCH/wt/$r/trace.txt | awk '{print $NF}' | sort | uniq -c; done
```

The `test` profile's errorStrategy ignores failures after retries, so check the trace status column for `FAILED`, not just the exit code.

**Execution finding (2026-12-05):** Delly 2.8.2 `delly sr` writes a BCF with no sample columns when an SV type has no calls, and `delly filter` then exits 1 ("BCF/VCF file has no sample genotypes!"). Fixed on R2 in commit `7a1091e8`: both Delly processes emit an empty VCF that keeps the sample columns in that case. The CI test data yields zero SV calls, so Steps 6–7 cannot be answered locally; they are repeated on the first Iris R2 outputs (Task 18, Step 6).

- [ ] **Step 6: Check how Delly 2.8.2 labels tandem repeats**

```bash
find $SCRATCH/smoke/r2/somatic -name '*_*.delly.vcf.gz' | head -5 | while read f; do zcat "$f" | grep -v '^#' | cut -f5,8 | grep -oE 'SVTYPE=[^;]+|<[^>]+>' ; done | sort | uniq -c
```

Decision rule:
- If no `:TR` appears in `SVTYPE=` values → nothing to do.
- If `SVTYPE=DEL:TR`/`INS:TR` appears → `filter-sv-vcf.py`/`mergesvvcf` compare SVTYPE strings, so normalize in both Delly processes. In `SomaticDellyCall.nf`, replace the final pipe stage `bcftools view --output-type z > \\` with:

```groovy
  bcftools view | \\
  sed -E 's/SVTYPE=(DEL|INS):TR/SVTYPE=\\1/; s/<(DEL|INS):TR>/<\\1>/' | \\
  bgzip -c > \\
```

and in `GermlineDellyCall.nf` replace `bcftools view --output-type z ${idNormal}_${svType}.filter.bcf > ${idNormal}_${svType}.delly.vcf.gz` with:

```groovy
  bcftools view ${idNormal}_${svType}.filter.bcf | \\
    sed -E 's/SVTYPE=(DEL|INS):TR/SVTYPE=\\1/; s/<(DEL|INS):TR>/<\\1>/' | \\
    bgzip -c > ${idNormal}_${svType}.delly.vcf.gz
```

Then rerun Step 5 for r2 only and commit: `git -C /Users/anoronha/git/upgrade_sv_tempo commit -am "normalize Delly 2.x DEL:TR/INS:TR SVTYPE for SV merging"`.

- [ ] **Step 7: Check the FORMAT fields the somatic filter relies on**

```bash
zcat $(find $SCRATCH/smoke/r2/somatic -name '*_DEL.delly.vcf.gz' | head -1) | grep '^##FORMAT' | grep -oE 'ID=(DV|RV)' | sort -u
```

Expected: `ID=DV` and `ID=RV`. If either is missing, stop and ask the user (the `bcftools filter` expressions in `SomaticDellyCall.nf` depend on them).

- [ ] **Step 8: Push image and branch (with user approval)**

Ask the user to approve pushing the image, then:

```bash
docker buildx build --platform linux/amd64,linux/arm64 -t cmopipeline/delly-bcftools:0.0.5 --push /Users/anoronha/git/upgrade_sv_tempo/containers/delly-bcftools
docker manifest inspect cmopipeline/delly-bcftools:0.0.5 | grep '"architecture"'
```

Expected: `amd64` and `arm64`. Then the user runs: `! git -C /Users/anoronha/git/upgrade_sv_tempo push -u origin test/iris-delly282-svaba`

---

## Phase B — `sv_compare` tool (branch `tools/sv-compare`)

All tasks in this phase run on `tools/sv-compare` with tests run from the repo root:

```bash
git -C /Users/anoronha/git/upgrade_sv_tempo switch tools/sv-compare
cd /Users/anoronha/git/upgrade_sv_tempo && python3 -m pytest sv_compare/tests -q
```

Code is Python 3.6-compatible (no f-strings with `=`, no dataclasses, no walrus) and standard library only.

### Task 6: Package skeleton, test helpers, VCF reader

**Files:**
- Create: `sv_compare/__init__.py`, `sv_compare/tests/__init__.py` (empty), `sv_compare/tests/helpers.py`
- Create: `sv_compare/vcf.py`
- Test: `sv_compare/tests/test_vcf.py`

- [ ] **Step 1: Create `sv_compare/__init__.py`**

```python
"""Compare Tempo somatic SV outputs between pipeline runs."""
```

and an empty `sv_compare/tests/__init__.py`.

- [ ] **Step 2: Create `sv_compare/tests/helpers.py`** (synthetic VCF/bedpe writers used by all tests)

```python
"""Writers for small synthetic VCF and bedpe files used in tests."""
import gzip
import os

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"
)


def write_vcf(dirpath, name, records):
    """records: list of (chrom, pos, id, alt, filter, info) tuples."""
    path = os.path.join(str(dirpath), name)
    parent = os.path.dirname(path)
    if not os.path.isdir(parent):
        os.makedirs(parent)
    with gzip.open(path, "wt") as fh:
        fh.write(VCF_HEADER)
        for chrom, pos, vid, alt, filt, info in records:
            fields = [chrom, str(pos), vid, "N", alt, ".", filt, info, "GT", "0/1", "0/0"]
            fh.write("\t".join(fields) + "\n")
    return path


BEDPE_COLS = [
    "#CHROM_A", "START_A", "END_A", "CHROM_B", "START_B", "END_B", "ID", "QUAL",
    "STRAND_A", "STRAND_B", "TYPE", "FILTER", "NAME_A", "REF_A", "ALT_A", "NAME_B",
    "REF_B", "ALT_B", "INFO_A", "INFO_B", "FORMAT", "TUMOR", "NORMAL",
    "TUMOR_ID", "NORMAL_ID", "gene1", "site1", "gene2", "site2", "fusion",
]


def bedpe_row(chrom_a, pos_a, chrom_b, pos_b, strands, svtype, filt="PASS",
              callers="delly,manta", gene1=".", site1=".", gene2=".", site2=".",
              fusion=".", tumor="T1", normal="N1", sv_id="sv1"):
    n = len(callers.split(","))
    info = "SVTYPE={};Callers={};NumCallers={};NumCallersPass={}".format(svtype, callers, n, n)
    return {
        "#CHROM_A": chrom_a, "START_A": str(pos_a - 1), "END_A": str(pos_a + 1),
        "CHROM_B": chrom_b, "START_B": str(pos_b - 1), "END_B": str(pos_b + 1),
        "ID": sv_id, "QUAL": ".", "STRAND_A": strands[0], "STRAND_B": strands[1],
        "TYPE": svtype, "FILTER": filt, "NAME_A": sv_id, "REF_A": "N", "ALT_A": "<{}>".format(svtype),
        "NAME_B": ".", "REF_B": ".", "ALT_B": ".", "INFO_A": info, "INFO_B": ".",
        "FORMAT": "GT", "TUMOR": "0/1", "NORMAL": "0/0", "TUMOR_ID": tumor, "NORMAL_ID": normal,
        "gene1": gene1, "site1": site1, "gene2": gene2, "site2": site2, "fusion": fusion,
    }


def write_bedpe(dirpath, name, rows):
    path = os.path.join(str(dirpath), name)
    parent = os.path.dirname(path)
    if not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w") as fh:
        fh.write("##fileformat=BEDPE\n")
        fh.write("\t".join(BEDPE_COLS) + "\n")
        for row in rows:
            fh.write("\t".join(row[c] for c in BEDPE_COLS) + "\n")
    return path
```

- [ ] **Step 3: Write the failing test `sv_compare/tests/test_vcf.py`**

```python
import gzip

from sv_compare.vcf import parse_info, read_vcf
from sv_compare.tests.helpers import write_vcf


def test_parse_info_flags_and_values():
    assert parse_info("SVTYPE=DEL;IMPRECISE;END=500") == {"SVTYPE": "DEL", "IMPRECISE": True, "END": "500"}
    assert parse_info(".") == {}


def test_read_vcf_skips_headers(tmp_path):
    path = write_vcf(tmp_path, "a.vcf.gz", [("1", 100, "x1", "<DEL>", "PASS", "SVTYPE=DEL;END=500")])
    recs = list(read_vcf(path))
    assert len(recs) == 1
    assert recs[0]["chrom"] == "1" and recs[0]["pos"] == 100
    assert recs[0]["info"]["END"] == "500"


def test_utf8_text_is_read(tmp_path):
    vcf = tmp_path / "u.vcf.gz"
    with gzip.open(str(vcf), "wb") as fh:
        fh.write("#h\n1\t100\tx1\tN\t<DEL>\t.\tPASS\tNOTE=caf\u00e9;END=500\n".encode("utf-8"))
    assert list(read_vcf(str(vcf)))[0]["info"]["NOTE"] == "caf\u00e9"
```

- [ ] **Step 4: Run it — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_vcf.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'sv_compare.vcf'`

- [ ] **Step 5: Implement `sv_compare/vcf.py`**

```python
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
```

- [ ] **Step 6: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_vcf.py -q`
Expected: `3 passed`

- [ ] **Step 7: Commit**

```bash
git add sv_compare/__init__.py sv_compare/tests/__init__.py sv_compare/tests/helpers.py sv_compare/vcf.py sv_compare/tests/test_vcf.py
git commit -m "sv_compare: package skeleton, test helpers, VCF reader"
```

### Task 7: SV type normalization

**Files:**
- Create: `sv_compare/svtype.py`
- Test: `sv_compare/tests/test_svtype.py`

Conventions: strands use the svtools/bedpe convention (`+-` DEL, `-+` DUP, `++`/`--` INV). Breakend ALT parsing: `t[p[` → `+-`, `t]p]` → `++`, `]p]t` → `-+`, `[p[t` → `--`. Breakpoints are ordered so the smaller `(chrom, pos)` in natural chromosome order (leading `chr` ignored; 1..22, X, Y, M/MT, then others lexically) comes first (strands flipped with them); raw calls and merged bedpe calls share this ordering so they line up. DEL/DUP without strand info get `+-`/`-+`. Breakend mates collapse by `MATEID`, then `EVENT`, then SvABA ids `<n>:1`/`<n>:2`; records with id `.` are keyed by position. SvABA labels everything BND, so its type comes from chromosomes + strands.

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_svtype.py`**

```python
from sv_compare.svtype import base_type, bnd_partner, chrom_key, classify, event_key, normalize_raw, order_breakpoints


def rec(chrom, pos, alt, info, vid="r1", filt="PASS"):
    return {"chrom": chrom, "pos": pos, "id": vid, "alt": alt, "filter": filt, "info": info}


def test_base_type_strips_tandem_repeat_suffix():
    assert base_type("DEL:TR") == "DEL"
    assert base_type("ins") == "INS"


def test_bnd_partner_all_four_orientations():
    assert bnd_partner("N[2:500[") == ("2", 500, "+-")
    assert bnd_partner("N]2:500]") == ("2", 500, "++")
    assert bnd_partner("]2:500]N") == ("2", 500, "-+")
    assert bnd_partner("[2:500[N") == ("2", 500, "--")
    assert bnd_partner("<DEL>") is None


def test_classify_by_strands():
    assert classify("1", "2", "+-") == "TRA"
    assert classify("1", "1", "+-") == "DEL"
    assert classify("1", "1", "-+") == "DUP"
    assert classify("1", "1", "++") == "INV"
    assert classify("1", "1", "--") == "INV"
    assert classify("1", "1", "") == "BND"


def test_svaba_style_bnd_is_typed_from_alt():
    call = normalize_raw(rec("1", 1000, "N[1:5000[", {"SVTYPE": "BND"}, vid="77:1"))
    assert call["svtype"] == "DEL"
    assert call["event"] == "svaba:77"


def test_interchromosomal_bnd_is_tra_and_ordered():
    call = normalize_raw(rec("3", 200, "N[1:900[", {"SVTYPE": "BND", "MATEID": "m2"}, vid="m1"))
    assert call["svtype"] == "TRA"
    assert (call["chrom_a"], call["pos_a"], call["chrom_b"], call["pos_b"]) == ("1", 900, "3", 200)
    assert call["strands"] == "-+"


def test_delly_symbolic_with_ct_and_tandem_repeat():
    call = normalize_raw(rec("1", 100, "<DEL>", {"SVTYPE": "DEL:TR", "CHR2": "1", "END": "900", "CT": "3to5"}))
    assert call["svtype"] == "DEL" and call["tr"] is True
    assert call["strands"] == "+-" and call["pos_b"] == 900


def test_delly_old_bnd_with_chr2():
    call = normalize_raw(rec("1", 100, "<BND>", {"SVTYPE": "BND", "CHR2": "5", "END": "300", "CT": "5to3"}))
    assert call["svtype"] == "TRA"


def test_filtered_record_not_passed():
    call = normalize_raw(rec("1", 100, "<DUP>", {"SVTYPE": "DUP", "END": "400"}, filt="LowQual"))
    assert call["passed"] is False and call["svtype"] == "DUP"


def test_chromosomes_in_natural_order():
    chroms = ["chrX", "chr10", "GL000220.1", "chrM", "chr2", "chrY", "chr1"]
    assert sorted(chroms, key=chrom_key) == ["chr1", "chr2", "chr10", "chrX", "chrY", "chrM", "GL000220.1"]
    assert chrom_key("chr10") > chrom_key("chr2") and chrom_key("10") > chrom_key("2")
    call = order_breakpoints({"chrom_a": "chr10", "pos_a": 5, "chrom_b": "chr2", "pos_b": 9, "strands": "+-"})
    assert (call["chrom_a"], call["pos_a"], call["chrom_b"], call["strands"]) == ("chr2", 9, "chr10", "-+")


def test_del_dup_get_default_strands():
    assert normalize_raw(rec("1", 100, "<DEL>", {"SVTYPE": "DEL", "END": "900"}))["strands"] == "+-"
    assert normalize_raw(rec("1", 100, "<DUP>", {"SVTYPE": "DUP", "END": "900"}))["strands"] == "-+"
    assert normalize_raw(rec("1", 100, "<INS>", {"SVTYPE": "INS", "END": "101"}))["strands"] == ""


def test_event_key_prefers_mateid_over_event():
    a = rec("1", 100, "N]1:900]", {"SVTYPE": "BND", "MATEID": "b", "EVENT": "e1"}, vid="a")
    c = rec("1", 110, "[1:910[N", {"SVTYPE": "BND", "MATEID": "d", "EVENT": "e1"}, vid="c")
    assert event_key(a) != event_key(c)


def test_event_key_svaba_fallback_only_for_svaba_ids():
    assert event_key(rec("1", 100, "N[1:900[", {}, vid="12:1")) == event_key(rec("1", 900, "]1:100]N", {}, vid="12:2"))
    assert event_key(rec("1", 100, "<DEL>", {}, vid="MantaDEL:1:0:1:0:0:0")) != \
        event_key(rec("1", 100, "<DEL>", {}, vid="MantaDEL:1:0:1:0:0:1"))
    assert event_key(rec("1", 100, "<DEL>", {}, vid=".")) != event_key(rec("1", 200, "<DEL>", {}, vid="."))
    assert "id:." not in event_key(rec("1", 100, "<DEL>", {}, vid="."))


def test_type_classified_after_ordering():
    call = normalize_raw(rec("1", 5000, "]1:1000]N", {"SVTYPE": "BND"}, vid="r2"))
    assert (call["pos_a"], call["pos_b"], call["strands"], call["svtype"]) == (1000, 5000, "+-", "DEL")
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_svtype.py -q`
Expected: FAIL with `No module named 'sv_compare.svtype'`

- [ ] **Step 3: Implement `sv_compare/svtype.py`**

```python
"""Normalize SV records from any caller to TRA, INS, INV, DEL, DUP (or BND if unresolved)."""
import re

TYPES = ("TRA", "INS", "INV", "DEL", "DUP", "BND")

_BND_ALT = re.compile(r"([\[\]])([^\[\]:]+):(\d+)([\[\]])")
_CT_STRANDS = {"3to5": "+-", "5to3": "-+", "3to3": "++", "5to5": "--"}
_STRAND_TYPES = {"+-": "DEL", "-+": "DUP", "++": "INV", "--": "INV"}
_DEFAULT_STRANDS = {"DEL": "+-", "DUP": "-+"}
_SEX_MITO_RANK = {"X": 1, "Y": 2, "M": 3, "MT": 3}
_SVABA_ID = re.compile(r"\d+:[12]$")


def base_type(svtype):
    """'DEL:TR' -> 'DEL'; also upper-cases."""
    return str(svtype).split(":")[0].upper() if svtype else ""


def bnd_partner(alt):
    """Parse a VCF breakend ALT. Return (chrom, pos, strands) or None.

    t[p[ -> '+-'   t]p] -> '++'   ]p]t -> '-+'   [p[t -> '--'
    """
    m = _BND_ALT.search(alt)
    if not m:
        return None
    strand_a = "+" if alt.index(m.group(0)) > 0 else "-"
    strand_b = "-" if m.group(1) == "[" else "+"
    return m.group(2), int(m.group(3)), strand_a + strand_b


def strands_from_info(info):
    if "STRANDS" in info:
        return str(info["STRANDS"])[:2]
    if "CT" in info:
        return _CT_STRANDS.get(info["CT"], "")
    if "INV3" in info:
        return "++"
    if "INV5" in info:
        return "--"
    return ""


def classify(chrom_a, chrom_b, strands):
    if chrom_a != chrom_b:
        return "TRA"
    return _STRAND_TYPES.get(strands, "BND")


def _flip(strands):
    return strands[::-1] if len(strands) == 2 else strands


def chrom_key(chrom):
    """Natural chromosome order (leading 'chr' ignored): 1..22, X, Y, M/MT, then others lexically."""
    c = str(chrom)
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.isdigit():
        return (0, int(c), "")
    if c.upper() in _SEX_MITO_RANK:
        return (_SEX_MITO_RANK[c.upper()], 0, "")
    return (4, 0, c)


def order_breakpoints(call, paired_fields=()):
    """Put the breakpoint that comes first in natural (chrom, pos) order on side a.

    Raw calls and merged bedpe calls both go through here so they line up.
    Swapping sides also flips the strands and swaps each (field_a, field_b) in paired_fields.
    """
    if (chrom_key(call["chrom_b"]), call["pos_b"]) < (chrom_key(call["chrom_a"]), call["pos_a"]):
        call["chrom_a"], call["chrom_b"] = call["chrom_b"], call["chrom_a"]
        call["pos_a"], call["pos_b"] = call["pos_b"], call["pos_a"]
        call["strands"] = _flip(call["strands"])
        for field_a, field_b in paired_fields:
            call[field_a], call[field_b] = call[field_b], call[field_a]
    return call


def normalize_raw(rec):
    """Turn a read_vcf() record into a breakpoint dict with a normalized svtype."""
    info = rec["info"]
    declared_raw = info.get("SVTYPE", "")
    declared = base_type(declared_raw)
    tandem_repeat = ":TR" in str(declared_raw) or ":TR" in rec["alt"]
    partner = bnd_partner(rec["alt"])
    known = ""  # declared type we keep as is; otherwise classified from the ordered breakpoints
    if declared in ("BND", "TRA", "") and partner:
        chrom_b, pos_b, strands = partner
    else:
        chrom_b = info.get("CHR2", rec["chrom"])
        pos_b = int(info.get("POS2", info.get("END", rec["pos"])))
        strands = strands_from_info(info)
        if declared in ("DEL", "DUP", "INV", "INS") and chrom_b == rec["chrom"]:
            known = declared
    call = order_breakpoints({
        "id": rec["id"],
        "chrom_a": rec["chrom"],
        "pos_a": rec["pos"],
        "chrom_b": chrom_b,
        "pos_b": pos_b,
        "strands": strands,
        "svtype": known,
        "tr": tandem_repeat,
        "passed": rec["filter"] in ("PASS", "."),
        "event": event_key(rec),
    })
    # classify after ordering: a second mate (e.g. 1:5000 ]1:1000]N) has its strands flipped there
    if not known:
        call["svtype"] = classify(call["chrom_a"], call["chrom_b"], call["strands"])
    if not call["strands"]:  # e.g. Manta <DEL>/<DUP> carry no strand info
        call["strands"] = _DEFAULT_STRANDS.get(call["svtype"], "")
    return call


def event_key(rec):
    """Key shared by the two mate records of one breakend event."""
    info = rec["info"]
    # MATEID first: Manta gives both junctions of an inversion the same EVENT
    if "MATEID" in info:
        return "mate:" + "|".join(sorted([rec["id"], str(info["MATEID"])]))
    if "EVENT" in info:
        return "event:" + str(info["EVENT"])
    if _SVABA_ID.match(rec["id"]):  # SvABA mates: 1234:1 / 1234:2
        return "svaba:" + rec["id"].rsplit(":", 1)[0]
    if rec["id"] == ".":  # no id: one event per record
        return "pos:{}:{}:{}".format(rec["chrom"], rec["pos"], rec["alt"])
    return "id:" + rec["id"]
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_svtype.py -q`
Expected: `13 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/svtype.py sv_compare/tests/test_svtype.py
git commit -m "sv_compare: normalize caller SV records to TRA/INS/INV/DEL/DUP"
```

### Task 8: Raw caller VCFs — load, count, index

**Files:**
- Create: `sv_compare/raw_counts.py`
- Test: `sv_compare/tests/test_raw_counts.py`

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_raw_counts.py`**

```python
from sv_compare.raw_counts import build_index, count_by_type, load_raw, nearest
from sv_compare.tests.helpers import write_vcf


def test_mates_collapse_to_one_event(tmp_path):
    path = write_vcf(tmp_path, "svaba.vcf.gz", [
        ("1", 1000, "5:1", "N[2:500[", "PASS", "SVTYPE=BND"),
        ("2", 500, "5:2", "]1:1000]N", "PASS", "SVTYPE=BND"),
        ("1", 100, "6:1", "N[1:900[", "LOWQ", "SVTYPE=BND"),
        ("1", 900, "6:2", "]1:100]N", "LOWQ", "SVTYPE=BND"),
    ])
    calls = load_raw(path)
    assert len(calls) == 2
    counts = count_by_type(calls)
    assert counts[("TRA", True)] == 1
    assert counts[("DEL", False)] == 1


def test_nearest_respects_window():
    a = {"chrom_a": "1", "pos_a": 100, "chrom_b": "1", "pos_b": 900, "svtype": "DEL", "strands": "+-"}
    b = {"chrom_a": "1", "pos_a": 150, "chrom_b": "1", "pos_b": 880, "svtype": "DEL", "strands": "+-"}
    index = build_index([b])
    assert nearest(index, a, 50) == (50, b)
    assert nearest(index, a, 49) is None


def bp(pos_a, pos_b, svtype="DEL", strands="+-", chrom_a="1", chrom_b="1"):
    return {"chrom_a": chrom_a, "pos_a": pos_a, "chrom_b": chrom_b, "pos_b": pos_b,
            "svtype": svtype, "strands": strands}


def test_nearest_requires_same_strands():
    index = build_index([bp(100, 900, "INV", "--")])
    assert nearest(index, bp(100, 900, "INV", "++"), 50) is None
    assert nearest(index, bp(100, 900, "INV", ""), 50) is not None   # no strand info: type only


def test_nearest_requires_same_type():
    index = build_index([bp(100, 900, "DUP", "-+")])
    assert nearest(index, bp(100, 900, "DEL", "+-"), 50) is None


def test_manta_junctions_sharing_event_stay_separate(tmp_path):
    path = write_vcf(tmp_path, "manta.vcf.gz", [
        ("1", 1000, "MantaBND:5:0:1:0:0:0:0", "N]1:5000]", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:1:0:0:0:1;EVENT=MantaBND:5:0:1:0:0:0"),
        ("1", 5000, "MantaBND:5:0:1:0:0:0:1", "N]1:1000]", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:1:0:0:0:0;EVENT=MantaBND:5:0:1:0:0:0"),
        ("1", 1010, "MantaBND:5:0:2:0:0:0:0", "[1:5010[N", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:2:0:0:0:1;EVENT=MantaBND:5:0:1:0:0:0"),
        ("1", 5010, "MantaBND:5:0:2:0:0:0:1", "[1:1010[N", "PASS", "SVTYPE=BND;MATEID=MantaBND:5:0:2:0:0:0:0;EVENT=MantaBND:5:0:1:0:0:0"),
    ])
    assert sorted(c["strands"] for c in load_raw(path)) == ["++", "--"]


def test_distinct_ids_are_not_collapsed(tmp_path):
    path = write_vcf(tmp_path, "x.vcf.gz", [
        ("1", 1000, "MantaDEL:1:0:1:0:0:0", "<DEL>", "PASS", "SVTYPE=DEL;END=2000"),
        ("1", 3000, "MantaDEL:1:0:1:0:0:1", "<DEL>", "PASS", "SVTYPE=DEL;END=4000"),
        ("2", 1000, ".", "<DEL>", "PASS", "SVTYPE=DEL;END=2000"),
        ("2", 3000, ".", "<DEL>", "PASS", "SVTYPE=DEL;END=4000"),
    ])
    assert len(load_raw(path)) == 4


def test_nearest_ties_go_to_first_listed_call():
    first, second = bp(140, 900), bp(60, 900)        # both 40bp away; second sorts first by pos_a
    index = build_index([first, second, bp(5000, 9000)])
    assert nearest(index, bp(100, 900), 50) == (40, first)
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_raw_counts.py -q`
Expected: FAIL with `No module named 'sv_compare.raw_counts'`

- [ ] **Step 3: Implement `sv_compare/raw_counts.py`**

```python
"""Load a caller's raw VCF as deduplicated breakpoints; count and index them."""
from bisect import bisect_left, bisect_right
from collections import Counter

from .svtype import normalize_raw
from .vcf import read_vcf


def load_raw(path):
    """One normalized call per SV event (breakend mates collapsed)."""
    calls, seen = [], set()
    for rec in read_vcf(path):
        call = normalize_raw(rec)
        if call["event"] in seen:
            continue
        seen.add(call["event"])
        calls.append(call)
    return calls


def count_by_type(calls):
    """Counter keyed by (svtype, passed)."""
    return Counter((c["svtype"], c["passed"]) for c in calls)


def chrom_pair(call):
    return (call["chrom_a"], call["chrom_b"])


def build_index(calls, key=chrom_pair):
    """Bucket calls by key(call) for nearest-breakpoint lookups.

    {key: (sorted pos_a list, [(input order, call)] in the same order)}; the input order
    breaks distance ties in favour of the call listed first.
    """
    index = {}
    for i, c in enumerate(calls):
        index.setdefault(key(c), []).append((c["pos_a"], i, c))
    for k, entries in index.items():
        entries.sort(key=lambda e: (e[0], e[1]))
        index[k] = ([e[0] for e in entries], [(i, c) for _, i, c in entries])
    return index


def within(index, call, window, key=chrom_pair):
    """Yield (distance, input order, other) for indexed calls with both breakpoints within window."""
    positions, entries = index.get(key(call), ([], []))
    lo = bisect_left(positions, call["pos_a"] - window)
    hi = bisect_right(positions, call["pos_a"] + window)
    for i, other in entries[lo:hi]:
        d = max(abs(other["pos_a"] - call["pos_a"]), abs(other["pos_b"] - call["pos_b"]))
        if d <= window:
            yield d, i, other


def compatible(a, b):
    """Same svtype, and same strands when both calls have strand info."""
    if a["svtype"] != b["svtype"]:
        return False
    return not (a["strands"] and b["strands"]) or a["strands"] == b["strands"]


def nearest(index, call, window, key=chrom_pair):
    """Closest compatible indexed call with both breakpoints within window: (distance, call) or None."""
    hits = [(d, i, other) for d, i, other in within(index, call, window, key) if compatible(other, call)]
    if not hits:
        return None
    d, _, other = min(hits, key=lambda h: (h[0], h[1]))
    return d, other
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_raw_counts.py -q`
Expected: `7 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/raw_counts.py sv_compare/tests/test_raw_counts.py
git commit -m "sv_compare: load raw caller VCFs with mate dedup, counts and breakpoint index"
```

### Task 9: Merged-call bedpe reader

**Files:**
- Create: `sv_compare/bedpe.py`
- Test: `sv_compare/tests/test_bedpe.py`

Source file: `<outDir>/somatic/<pair>/combined_svs/<pair>.unfiltered.bedpe` — svtools bedpe columns (`#CHROM_A START_A END_A CHROM_B START_B END_B ID QUAL STRAND_A STRAND_B TYPE FILTER ... INFO_A INFO_B FORMAT TUMOR NORMAL TUMOR_ID NORMAL_ID`) followed by iAnnotateSV columns. `INFO_A` carries `Callers`, `NumCallersPass` and `<caller>_filters` from `mergesvvcf` + `filter-sv-vcf.py`. Breakpoint position = midpoint of START/END. The iAnnotateSV column names (`gene1 site1 gene2 site2 fusion`) are confirmed against real output in Task 17. Calls go through `order_breakpoints` (svtools writes karyotypic order); when sides swap, `gene1/site1` and `gene2/site2` swap with them.

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_bedpe.py`**

```python
from sv_compare.bedpe import read_bedpe
from sv_compare.tests.helpers import bedpe_row, write_bedpe


def test_read_bedpe_fields(tmp_path):
    path = write_bedpe(tmp_path, "x.bedpe", [
        bedpe_row("1", 1000, "1", 5000, "+-", "DEL", callers="manta,delly", gene1="TP53", site1="Exon 3 of TP53(-)"),
        bedpe_row("1", 1000, "4", 300, "+-", "BND", filt="minPassFilter", sv_id="sv2"),
        bedpe_row("2", 10, "2", 90, "-+", "BND", sv_id="sv3"),
    ])
    calls = read_bedpe(path)
    assert [c["svtype"] for c in calls] == ["DEL", "TRA", "DUP"]
    assert calls[0]["pos_a"] == 1000 and calls[0]["pos_b"] == 5000
    assert calls[0]["callers"] == ("delly", "manta")
    assert calls[0]["gene1"] == "TP53"
    assert calls[1]["passed"] is False and calls[1]["filter"] == "minPassFilter"


def test_read_bedpe_orders_breakpoints_naturally(tmp_path):
    path = write_bedpe(tmp_path, "x.bedpe", [
        bedpe_row("10", 5000, "2", 1000, "+-", "BND", gene1="GENEA", site1="Intron of GENEA(+)",
                  gene2="GENEB", site2="Exon 1 of GENEB(-)"),
    ])
    c = read_bedpe(path)[0]
    assert (c["chrom_a"], c["pos_a"], c["chrom_b"], c["pos_b"], c["strands"]) == ("2", 1000, "10", 5000, "-+")
    assert (c["gene1"], c["site1"], c["gene2"], c["site2"]) == ("GENEB", "Exon 1 of GENEB(-)", "GENEA", "Intron of GENEA(+)")


def test_read_bedpe_utf8(tmp_path):
    bedpe = tmp_path / "u.bedpe"
    bedpe.write_bytes(("#CHROM_A\tSTART_A\tEND_A\tCHROM_B\tSTART_B\tEND_B\tID\tSTRAND_A\tSTRAND_B\tTYPE\tFILTER\tgene1\n"
                       "1\t99\t101\t1\t499\t501\tsv1\t+\t-\tDEL\tPASS\tG\u00e9NE\n").encode("utf-8"))
    assert read_bedpe(str(bedpe))[0]["gene1"] == "G\u00e9NE"


def test_read_bedpe_classifies_after_ordering(tmp_path):
    path = write_bedpe(tmp_path, "x.bedpe", [bedpe_row("1", 5000, "1", 1000, "-+", "BND")])
    c = read_bedpe(path)[0]
    assert (c["pos_a"], c["pos_b"], c["strands"], c["svtype"]) == (1000, 5000, "+-", "DEL")
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_bedpe.py -q`
Expected: FAIL with `No module named 'sv_compare.bedpe'`

- [ ] **Step 3: Implement `sv_compare/bedpe.py`**

```python
"""Read Tempo's combined_svs/*.unfiltered.bedpe (svtools bedpe + merge INFO + iAnnotateSV)."""
from .svtype import base_type, classify, order_breakpoints
from .vcf import parse_info

ANNOTATION_COLUMNS = ("gene1", "site1", "gene2", "site2", "fusion")
# Swapped with the breakpoints so each side keeps its own annotation
PAIRED_COLUMNS = (("gene1", "gene2"), ("site1", "site2"))


def _mid(start, end):
    return (int(start) + int(end)) // 2


def read_bedpe(path):
    """Return a list of merged-call dicts. Missing annotation columns become '.'.

    Breakpoints are put in natural chromosome order (svtools writes karyotypic order) so
    merged calls line up with raw calls.
    """
    calls, header = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            row = dict(zip(header, fields))
            info = parse_info(row.get("INFO_A", "."))
            chrom_a, chrom_b = row["#CHROM_A"], row["CHROM_B"]
            strands = row["STRAND_A"] + row["STRAND_B"]
            declared = base_type(row["TYPE"])
            known = declared if declared in ("DEL", "DUP", "INV", "INS") and chrom_a == chrom_b else ""
            call = {
                "id": row["ID"],
                "chrom_a": chrom_a,
                "pos_a": _mid(row["START_A"], row["END_A"]),
                "chrom_b": chrom_b,
                "pos_b": _mid(row["START_B"], row["END_B"]),
                "strands": strands,
                "svtype": known,
                "filter": row["FILTER"],
                "passed": row["FILTER"] == "PASS",
                "callers": tuple(sorted(c for c in str(info.get("Callers", "")).split(",") if c)),
                "num_callers_pass": info.get("NumCallersPass", "."),
            }
            for col in ANNOTATION_COLUMNS:
                call[col] = row.get(col, ".") or "."
            order_breakpoints(call, PAIRED_COLUMNS)
            if not known:  # classify after ordering so type and strands agree
                call["svtype"] = classify(call["chrom_a"], call["chrom_b"], call["strands"])
            calls.append(call)
    return calls
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_bedpe.py -q`
Expected: `4 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/bedpe.py sv_compare/tests/test_bedpe.py
git commit -m "sv_compare: read merged calls from unfiltered.bedpe"
```

### Task 10: Matching baseline vs new calls

**Files:**
- Create: `sv_compare/match.py`
- Test: `sv_compare/tests/test_match.py`

Rules: candidate pairs need equal svtype, chromosomes and strands, and both breakpoints within `window`; pairs are taken nearest-first, one-to-one. Changes on a shared call: `breakpoint_shift`, `callers` (caller set or `NumCallersPass`), `pass_status`, `filter`. At the filtered level, `explain_filter_flips` looks up each lost/gained PASS call in the other run's full merged set; if the nearest compatible call there is itself PASS (matched one-to-one to a different call), the note is `matched to another PASS call`.

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_match.py`**

```python
from sv_compare.match import explain_filter_flips, match_calls


def call(pos_a, pos_b, svtype="DEL", strands="+-", chrom_a="1", chrom_b="1",
         callers=("delly", "manta"), filt="PASS", ncp="2"):
    return {"chrom_a": chrom_a, "pos_a": pos_a, "chrom_b": chrom_b, "pos_b": pos_b,
            "svtype": svtype, "strands": strands, "callers": callers,
            "num_callers_pass": ncp, "filter": filt, "passed": filt == "PASS"}


def cats(results):
    return sorted(r["category"] for r in results)


def test_identical_calls_are_shared_unchanged():
    r = match_calls([call(100, 900)], [call(100, 900)], 100)
    assert cats(r) == ["shared_unchanged"]


def test_shift_at_window_boundary():
    assert cats(match_calls([call(100, 900)], [call(200, 900)], 100)) == ["shared_changed"]
    assert cats(match_calls([call(100, 900)], [call(201, 900)], 100)) == ["gained", "lost"]


def test_type_or_strand_mismatch_does_not_match():
    assert cats(match_calls([call(100, 900)], [call(100, 900, svtype="DUP", strands="-+")], 100)) == ["gained", "lost"]


def test_one_to_one_picks_nearest():
    base = [call(100, 900)]
    new = [call(150, 900), call(110, 900)]
    r = match_calls(base, new, 100)
    shared = [x for x in r if x["category"].startswith("shared")]
    assert len(shared) == 1 and shared[0]["new"]["pos_a"] == 110
    assert cats(r) == ["gained", "shared_changed"]


def test_changes_recorded():
    r = match_calls([call(100, 900)], [call(100, 900, callers=("delly", "manta", "svaba"), ncp="3")], 100)
    assert r[0]["changes"] == ["callers"]


def test_filter_flip_explained():
    base_pass = [call(100, 900)]
    new_all = [call(100, 900, filt="minPassFilter")]
    r = explain_filter_flips(match_calls(base_pass, [], 100), base_pass, new_all, 100)
    assert r[0]["filter_note"] == "new FILTER=minPassFilter"


def test_filter_flip_when_other_run_call_already_matched():
    base_pass = [call(100, 900), call(105, 900)]
    new_all = [call(100, 900)]
    r = explain_filter_flips(match_calls(base_pass, new_all, 100), base_pass, new_all, 100)
    lost = [x for x in r if x["category"] == "lost"]
    assert len(lost) == 1 and lost[0]["filter_note"] == "matched to another PASS call"
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_match.py -q`
Expected: FAIL with `No module named 'sv_compare.match'`

- [ ] **Step 3: Implement `sv_compare/match.py`**

```python
"""One-to-one matching of merged calls between a baseline run and a new run."""
from .raw_counts import build_index, nearest, within


def _bucket(call):
    return (call["svtype"], call["chrom_a"], call["chrom_b"], call["strands"])


def _changes(base, new, shift):
    changes = []
    if shift > 0:
        changes.append("breakpoint_shift")
    if base["callers"] != new["callers"] or base["num_callers_pass"] != new["num_callers_pass"]:
        changes.append("callers")
    if base["passed"] != new["passed"]:
        changes.append("pass_status")
    elif base["filter"] != new["filter"]:
        changes.append("filter")
    return changes


def match_calls(base, new, window):
    """Nearest-first, one-to-one matching.

    Two calls can match when svtype, chromosomes and strands agree and both
    breakpoints are within `window` bp. Returns one result dict per call:
    category is shared_unchanged, shared_changed, lost (base only) or gained (new only).
    """
    index = build_index(new, _bucket)
    candidates = []
    for i, a in enumerate(base):
        for d, j, _ in within(index, a, window, _bucket):
            candidates.append((d, i, j))
    candidates.sort()
    used_base, used_new, results = set(), set(), []
    for d, i, j in candidates:
        if i in used_base or j in used_new:
            continue
        used_base.add(i)
        used_new.add(j)
        changes = _changes(base[i], new[j], d)
        results.append({
            "category": "shared_changed" if changes else "shared_unchanged",
            "base": base[i], "new": new[j], "shift": d, "changes": changes,
        })
    for i, a in enumerate(base):
        if i not in used_base:
            results.append({"category": "lost", "base": a, "new": None, "shift": None, "changes": []})
    for j, b in enumerate(new):
        if j not in used_new:
            results.append({"category": "gained", "base": None, "new": b, "shift": None, "changes": []})
    return results


def find_best(call, pool_index, window):
    """Closest compatible call within window, or None. pool_index: build_index(pool, _bucket)."""
    hit = nearest(pool_index, call, window, _bucket)
    return hit[1] if hit else None


def _flip_note(other, run):
    if other is None:
        return "absent from {} merged calls".format(run)
    if other["passed"]:  # it is in the PASS set, so it was matched one-to-one to a different call
        return "matched to another PASS call"
    return "{} FILTER={}".format(run, other["filter"])


def explain_filter_flips(results, base_all, new_all, window):
    """For PASS-level results, note why a lost/gained call is absent from the other run's PASS set."""
    base_index, new_index = build_index(base_all, _bucket), build_index(new_all, _bucket)
    for r in results:
        if r["category"] == "lost":
            r["filter_note"] = _flip_note(find_best(r["base"], new_index, window), "new")
        elif r["category"] == "gained":
            r["filter_note"] = _flip_note(find_best(r["new"], base_index, window), "baseline")
        else:
            r["filter_note"] = ""
    return results
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_match.py -q`
Expected: `7 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/match.py sv_compare/tests/test_match.py
git commit -m "sv_compare: one-to-one call matching and PASS-flip explanations"
```

### Task 11: Caller attribution

**Files:**
- Create: `sv_compare/attribute.py`
- Test: `sv_compare/tests/test_attribute.py`

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_attribute.py`**

```python
from sv_compare.attribute import attribute
from sv_compare.bedpe import read_bedpe
from sv_compare.raw_counts import build_index, load_raw, nearest
from sv_compare.tests.helpers import bedpe_row, write_bedpe, write_vcf


def bp(pos_a, pos_b, passed=True):
    return {"chrom_a": "1", "pos_a": pos_a, "chrom_b": "1", "pos_b": pos_b, "passed": passed,
            "svtype": "DEL", "strands": "+-"}


def test_labels_per_caller():
    merged = bp(1000, 5000)
    raw_base = {
        "delly": build_index([bp(1000, 5000)]),
        "manta": build_index([bp(1000, 5000)]),
        "svaba": build_index([bp(1005, 5000)]),
    }
    raw_new = {
        "delly": build_index([bp(1240, 5000)]),
        "manta": build_index([bp(1000, 5000)]),
        "svaba": build_index([]),
    }
    labels = attribute(merged, None, raw_base, raw_new, 500)
    assert labels == ["delly: breakpoint shifted 240bp", "manta: unchanged", "svaba: lost support"]


def test_gained_and_pass_flip():
    merged = bp(1000, 5000)
    raw_base = {"delly": build_index([bp(1000, 5000, passed=False)]), "svaba": build_index([])}
    raw_new = {"delly": build_index([bp(1000, 5000)]), "svaba": build_index([bp(1000, 5000)])}
    assert attribute(None, merged, raw_base, raw_new, 500) == ["delly: FILTER->PASS", "svaba: gained support"]


def test_caller_without_evidence_is_omitted():
    merged = bp(1000, 5000)
    raw = {"brass": build_index([bp(90000, 95000)])}
    assert attribute(merged, merged, raw, raw, 500) == []


def test_caller_missing_from_one_run_is_skipped():
    merged = bp(1000, 5000)
    raw_base = {"delly": build_index([bp(1000, 5000)]), "brass": build_index([bp(1000, 5000)])}
    raw_new = {"delly": build_index([bp(1000, 5000)])}
    assert attribute(merged, merged, raw_base, raw_new, 500) == ["delly: unchanged"]


def test_translocation_2_to_10_found_in_raw_calls(tmp_path):
    vcf = write_vcf(tmp_path, "svaba.vcf.gz", [
        ("2", 1000, "4:1", "N[10:5000[", "PASS", "SVTYPE=BND"),
        ("10", 5000, "4:2", "]2:1000]N", "PASS", "SVTYPE=BND"),
    ])
    bedpe = write_bedpe(tmp_path, "x.bedpe", [bedpe_row("2", 1000, "10", 5000, "+-", "BND", callers="svaba")])
    index = build_index(load_raw(vcf))
    merged = read_bedpe(bedpe)[0]
    assert nearest(index, merged, 500) is not None
    assert attribute(merged, None, {"svaba": index}, {"svaba": build_index([])}, 500) == ["svaba: lost support"]
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_attribute.py -q`
Expected: FAIL with `No module named 'sv_compare.attribute'`

- [ ] **Step 3: Implement `sv_compare/attribute.py`**

```python
"""Attribute a changed/lost/gained merged call to the callers whose raw calls changed."""
from .raw_counts import nearest


def attribute(call_base, call_new, raw_base, raw_new, window):
    """Return labels like 'svaba: lost support'.

    raw_base / raw_new: {caller: index from raw_counts.build_index} for each run.
    A caller with no raw call near the locus in either run is omitted, and so is a caller
    whose raw VCF exists in only one run (its absence says nothing about support).
    """
    labels = []
    for caller in sorted(set(raw_base) & set(raw_new)):
        hit_base = nearest(raw_base[caller], call_base or call_new, window)
        hit_new = nearest(raw_new[caller], call_new or call_base, window)
        if hit_base is None and hit_new is None:
            continue
        if hit_new is None:
            labels.append(caller + ": lost support")
        elif hit_base is None:
            labels.append(caller + ": gained support")
        else:
            b, n = hit_base[1], hit_new[1]
            shift = max(abs(b["pos_a"] - n["pos_a"]), abs(b["pos_b"] - n["pos_b"]))
            if b["passed"] != n["passed"]:
                labels.append("{}: {}".format(caller, "FILTER->PASS" if n["passed"] else "PASS->FILTER"))
            elif shift:
                labels.append("{}: breakpoint shifted {}bp".format(caller, shift))
            else:
                labels.append(caller + ": unchanged")
    return labels
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_attribute.py -q`
Expected: `5 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/attribute.py sv_compare/tests/test_attribute.py
git commit -m "sv_compare: attribute changed calls to callers via raw breakpoints"
```

### Task 12: Cancer-gene view

**Files:**
- Create: `sv_compare/genes.py`
- Test: `sv_compare/tests/test_genes.py`

Gene list: OncoKB `cancerGeneList` TSV (`Hugo Symbol`, `MSK-IMPACT` = Yes/No). Optional `--impact` file overrides the IMPACT flag. Shared calls whose per-gene effect (`site class|frame class`) differs become `effect_changed`.

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_genes.py`**

```python
from sv_compare.genes import call_effect, frame_class, gene_rows, load_gene_list, site_class


def test_load_gene_list_impact_column(tmp_path):
    p = tmp_path / "oncokb.tsv"
    p.write_text("Hugo Symbol\tEntrez Gene ID\tMSK-IMPACT\nTP53\t7157\tYes\nFOO1\t1\tNo\n")
    assert load_gene_list(str(p)) == {"TP53": True, "FOO1": False}


def test_load_gene_list_impact_override(tmp_path):
    p = tmp_path / "oncokb.tsv"
    p.write_text("Hugo Symbol\nTP53\nFOO1\n")
    i = tmp_path / "impact.txt"
    i.write_text("FOO1\n")
    assert load_gene_list(str(p), str(i)) == {"TP53": False, "FOO1": True}


def test_site_and_frame_classes():
    assert site_class("Exon 3 of TP53(-)") == "exonic"
    assert site_class("Intron of ALK(-):1Kb after exon 19") == "intronic"
    assert site_class("IGR: 20Kb before MYC(+)") == "intergenic"
    assert site_class(".") == "none"
    assert frame_class("Protein Fusion: in frame  {EML4:ALK}") == "in_frame"
    assert frame_class("Protein Fusion: out of frame  {EML4:ALK}") == "out_of_frame"
    assert frame_class("-") == "none"


def sv(gene1=".", site1=".", gene2=".", site2=".", fusion="."):
    return {"gene1": gene1, "site1": site1, "gene2": gene2, "site2": site2, "fusion": fusion}


def test_call_effect():
    c = sv("EML4", "Intron of EML4(+)", "ALK", "Intron of ALK(-)", "Protein Fusion: in frame {EML4:ALK}")
    assert call_effect(c, "ALK") == "intronic|in_frame"


def test_gene_rows_categories():
    genes = {"ALK": True, "TP53": False}
    results = [
        {"category": "shared_unchanged",
         "base": sv("ALK", "Intron of ALK(-)", fusion="Protein Fusion: in frame {EML4:ALK}"),
         "new": sv("ALK", "Intron of ALK(-)", fusion="Protein Fusion: out of frame {EML4:ALK}")},
        {"category": "lost", "base": sv("TP53", "Exon 5 of TP53(-)"), "new": None},
        {"category": "gained", "base": None, "new": sv("NOTCANCER", "Exon 1 of NOTCANCER(+)")},
    ]
    rows = gene_rows(results, genes)
    assert [(r["gene"], r["category"], r["impact"]) for r in rows] == [
        ("ALK", "effect_changed", "yes"), ("TP53", "lost", "no")]
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_genes.py -q`
Expected: FAIL with `No module named 'sv_compare.genes'`

- [ ] **Step 3: Implement `sv_compare/genes.py`**

```python
"""Cancer-gene view of match results using iAnnotateSV columns."""

_EMPTY = ("", ".", "-", "nan")


def load_gene_list(oncokb_path, impact_path=None):
    """Return {gene: is_impact}.

    oncokb_path: OncoKB cancerGeneList TSV with a 'Hugo Symbol' column and,
    unless impact_path is given, an 'MSK-IMPACT' column (Yes/No).
    impact_path: optional one-gene-per-line file overriding the IMPACT flag.
    """
    genes = {}
    with open(oncokb_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        gene_col = header.index("Hugo Symbol")
        impact_col = header.index("MSK-IMPACT") if "MSK-IMPACT" in header else None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= gene_col or not f[gene_col]:
                continue
            flag = impact_col is not None and len(f) > impact_col and f[impact_col].strip().lower() == "yes"
            genes[f[gene_col]] = flag
    if impact_path:
        with open(impact_path) as fh:
            impact = {line.strip() for line in fh if line.strip()}
        genes = {g: g in impact for g in genes}
    return genes


def site_class(site):
    s = str(site).strip().lower()
    if s in _EMPTY:
        return "none"
    if s.startswith("igr"):
        return "intergenic"
    if s.startswith("exon"):
        return "exonic"
    if s.startswith("intron"):
        return "intronic"
    if "promoter" in s:
        return "promoter"
    if "utr" in s:
        return "utr"
    return "other"


def frame_class(fusion):
    s = str(fusion).strip().lower()
    if s in _EMPTY:
        return "none"
    if "out of frame" in s:
        return "out_of_frame"
    if "in frame" in s:
        return "in_frame"
    return "other"


def call_genes(call):
    return {g for g in (call["gene1"], call["gene2"]) if g not in _EMPTY}


def call_effect(call, gene):
    """e.g. 'exonic|in_frame'; both sides listed if both breakpoints hit the gene."""
    sites = sorted(site_class(call["site" + side]) for side in ("1", "2") if call["gene" + side] == gene)
    return "+".join(sites) + "|" + frame_class(call["fusion"])


def gene_rows(results, gene_list):
    """One row per (match result, cancer gene it touches)."""
    rows = []
    for r in results:
        genes = set()
        for c in (r["base"], r["new"]):
            if c is not None:
                genes |= call_genes(c)
        for gene in sorted(g for g in genes if g in gene_list):
            eff_base = call_effect(r["base"], gene) if r["base"] is not None else ""
            eff_new = call_effect(r["new"], gene) if r["new"] is not None else ""
            category = r["category"]
            if category.startswith("shared") and eff_base != eff_new:
                category = "effect_changed"
            rows.append({
                "gene": gene,
                "impact": "yes" if gene_list[gene] else "no",
                "category": category,
                "effect_base": eff_base,
                "effect_new": eff_new,
                "result": r,
            })
    return rows
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_genes.py -q`
Expected: `5 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/genes.py sv_compare/tests/test_genes.py
git commit -m "sv_compare: OncoKB/IMPACT gene view with effect changes"
```

### Task 13: Output discovery

**Files:**
- Create: `sv_compare/discover.py`
- Test: `sv_compare/tests/test_discover.py`

Delly's raw file is the concatenated `delly/<pair>.delly.vcf.gz` (from `DellyCombine`), not the per-type `<pair>_<TYPE>.delly.vcf.gz` files in the same folder. SvABA/BRASS patterns are confirmed in Task 17.

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_discover.py`**

```python
from sv_compare.discover import pair_paths, read_pairs
from sv_compare.tests.helpers import write_vcf


def test_read_pairs(tmp_path):
    p = tmp_path / "pairing.tsv"
    p.write_text("NORMAL_ID\tTUMOR_ID\nN1\tT1\n")
    assert read_pairs(str(p)) == ["T1__N1"]


def test_pair_paths_finds_callers(tmp_path):
    base = tmp_path / "somatic" / "T1__N1"
    write_vcf(base, "delly/T1__N1.delly.vcf.gz", [])
    write_vcf(base, "delly/T1__N1_DEL.delly.vcf.gz", [])
    write_vcf(base, "svaba/T1__N1.reheader.svaba.somatic.sv.vcf.gz", [])
    paths = pair_paths(str(tmp_path), "T1__N1")
    assert paths["raw"]["delly"].endswith("delly/T1__N1.delly.vcf.gz")
    assert "svaba" in paths["raw"] and "manta" not in paths["raw"]
    assert paths["bedpe"].endswith("combined_svs/T1__N1.unfiltered.bedpe")
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_discover.py -q`
Expected: FAIL with `No module named 'sv_compare.discover'`

- [ ] **Step 3: Implement `sv_compare/discover.py`**

```python
"""Locate Tempo SV outputs for each run and tumor/normal pair."""
import csv
import glob
import os

# Raw per-caller VCFs relative to <outDir>/somatic/<pair>/. '{pair}' is filled in.
# First existing match wins. Confirm against real outputs before running (plan Task 17).
RAW_PATTERNS = {
    "delly": ["delly/{pair}.delly.vcf.gz"],
    "manta": ["manta/{pair}.manta.vcf.gz"],
    "svaba": ["svaba/*.svaba.somatic.sv.vcf.gz"],
    "brass": ["brass/*.annot.vcf.gz", "brass/*.vcf.gz"],
}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_runs(path):
    """runs.tsv columns: run, outDir, pairing."""
    return read_tsv(path)


def read_pairs(pairing_path):
    """Tempo pairing TSV -> list of 'TUMOR__NORMAL' pair names."""
    return ["{}__{}".format(r["TUMOR_ID"], r["NORMAL_ID"]) for r in read_tsv(pairing_path)]


def pair_paths(out_dir, pair):
    base = os.path.join(out_dir, "somatic", pair)
    raw = {}
    for caller, patterns in RAW_PATTERNS.items():
        for pattern in patterns:
            hits = sorted(glob.glob(os.path.join(base, pattern.format(pair=pair))))
            if hits:
                raw[caller] = hits[0]
                break
    return {
        "bedpe": os.path.join(base, "combined_svs", pair + ".unfiltered.bedpe"),
        "raw": raw,
    }
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_discover.py -q`
Expected: `2 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/discover.py sv_compare/tests/test_discover.py
git commit -m "sv_compare: locate run outputs per tumor/normal pair"
```

### Task 14: Report writers and de-identified summary

**Files:**
- Create: `sv_compare/report.py`
- Test: `sv_compare/tests/test_report.py`

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_report.py`**

```python
from sv_compare.report import deid_summary, gene_summary, summarize


def test_summarize_counts_and_sums():
    rows = [{"a": "x", "n": 2}, {"a": "x", "n": 3}, {"a": "y", "n": 1}]
    assert summarize(rows, ["a"], "n") == [{"a": "x", "n": 5}, {"a": "y", "n": 1}]
    assert summarize(rows, ["a"]) == [{"a": "x", "n": 2}, {"a": "y", "n": 1}]


def test_gene_summary_counts_distinct_samples():
    rows = [{"comparison": "c", "level": "filtered", "gene": "ALK", "impact": "yes", "category": "lost", "sample": s}
            for s in ("A", "A", "B")]
    assert gene_summary(rows)[0]["n_events"] == 3
    assert gene_summary(rows)[0]["n_samples"] == 2


def test_deid_summary_drops_coordinates():
    match = {"sample": "T__N", "comparison": "c", "level": "merged", "category": "lost",
             "base_call": "1:100-1:900 +-", "attribution": "svaba: lost support"}
    out = deid_summary({}, [], [match], [], {"T__N": "S1"})
    assert "1:100" not in str(out)
    assert out["attribution_summary"] == [
        {"comparison": "c", "level": "merged", "category": "lost", "label": "svaba: lost support", "n": 1}]


def test_deid_summary_buckets_breakpoint_shifts():
    labels = ["delly: breakpoint shifted 5bp", "manta: breakpoint shifted 100bp",
              "svaba: breakpoint shifted 240bp", "brass: lost support"]
    match = {"sample": "T__N", "comparison": "c", "level": "merged", "category": "shared_changed",
             "attribution": "; ".join(labels)}
    out = deid_summary({}, [], [match], [], {"T__N": "S1"})
    assert [r["label"] for r in out["attribution_summary"]] == [
        "brass: lost support", "delly: breakpoint shifted <=10bp",
        "manta: breakpoint shifted <=100bp", "svaba: breakpoint shifted >100bp"]
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_report.py -q`
Expected: FAIL with `No module named 'sv_compare.report'`

- [ ] **Step 3: Implement `sv_compare/report.py`**

```python
"""Write comparison tables (TSV), an HTML report, and a de-identified JSON summary."""
import html
import json
import re
from collections import Counter

_SHIFT = re.compile(r"(.*: breakpoint shifted )(\d+)bp$")


def fmt_call(call):
    if call is None:
        return ""
    return "{}:{}-{}:{} {}".format(call["chrom_a"], call["pos_a"], call["chrom_b"], call["pos_b"], call["strands"])


def write_tsv(path, rows, fields):
    with open(path, "w") as fh:
        fh.write("\t".join(fields) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(f, "")) for f in fields) + "\n")


def _table(rows, fields):
    head = "".join("<th>{}</th>".format(html.escape(f)) for f in fields)
    body = "".join(
        "<tr>" + "".join("<td>{}</td>".format(html.escape(str(r.get(f, "")))) for f in fields) + "</tr>"
        for r in rows
    )
    return "<table><thead><tr>{}</tr></thead><tbody>{}</tbody></table>".format(head, body)


def write_html(path, title, sections):
    """sections: list of (heading, rows, fields)."""
    parts = [
        "<!doctype html><html><head><meta charset='utf-8'><title>{}</title>".format(html.escape(title)),
        "<style>body{font-family:sans-serif;margin:2em}table{border-collapse:collapse;margin-bottom:2em}"
        "td,th{border:1px solid #ccc;padding:2px 6px;font-size:13px}th{background:#eee}</style></head><body>",
        "<h1>{}</h1>".format(html.escape(title)),
    ]
    for heading, rows, fields in sections:
        parts.append("<h2>{}</h2>".format(html.escape(heading)))
        parts.append(_table(rows, fields))
    parts.append("</body></html>")
    with open(path, "w") as fh:
        fh.write("".join(parts))


def summarize(rows, keys, count_field=None):
    """Group rows by keys; n = row count (or sum of count_field)."""
    counter = Counter()
    for r in rows:
        counter[tuple(r[k] for k in keys)] += r[count_field] if count_field else 1
    return [dict(zip(keys, k), n=n) for k, n in sorted(counter.items())]


def gene_summary(gene_rows):
    """Per comparison/level/gene/category: number of events and of distinct samples."""
    groups = {}
    for r in gene_rows:
        key = (r["comparison"], r["level"], r["gene"], r["impact"], r["category"])
        g = groups.setdefault(key, {"n_events": 0, "samples": set()})
        g["n_events"] += 1
        g["samples"].add(r["sample"])
    out = []
    for (comparison, level, gene, impact, category), g in sorted(groups.items()):
        out.append({"comparison": comparison, "level": level, "gene": gene, "impact": impact,
                    "category": category, "n_events": g["n_events"], "n_samples": len(g["samples"])})
    return out


def shift_bucket(label):
    """'delly: breakpoint shifted 37bp' -> 'delly: breakpoint shifted <=100bp'; other labels unchanged."""
    m = _SHIFT.match(label)
    if not m:
        return label
    n = int(m.group(2))
    return m.group(1) + ("<=10bp" if n <= 10 else "<=100bp" if n <= 100 else ">100bp")


def deid_summary(meta, count_rows, match_rows, gene_rows, sample_labels):
    """Aggregate-only summary: samples relabeled S1..Sn; no IDs, no coordinates (exact shifts bucketed)."""
    relabeled_counts = [dict(r, sample=sample_labels[r["sample"]]) for r in count_rows]
    relabeled_matches = [dict(r, sample=sample_labels[r["sample"]]) for r in match_rows]
    attribution = []
    for r in match_rows:
        for label in (r["attribution"].split("; ") if r["attribution"] else []):
            attribution.append({"comparison": r["comparison"], "level": r["level"],
                                "category": r["category"], "label": shift_bucket(label)})
    genes = [dict(r, sample=sample_labels[r["sample"]]) for r in gene_rows]
    return {
        "meta": meta,
        "counts": summarize(relabeled_counts, ["sample", "run", "level", "caller", "svtype", "passed"], "n"),
        "match_summary": summarize(relabeled_matches, ["sample", "comparison", "level", "category"]),
        "attribution_summary": summarize(attribution, ["comparison", "level", "category", "label"]),
        "genes": gene_summary(genes),
    }


def write_json(path, data):
    with open(path, "w") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
```

- [ ] **Step 4: Run — expect pass**

Run: `python3 -m pytest sv_compare/tests/test_report.py -q`
Expected: `4 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/report.py sv_compare/tests/test_report.py
git commit -m "sv_compare: TSV/HTML writers and de-identified summary"
```

### Task 15: CLI and end-to-end test

**Files:**
- Create: `sv_compare/cli.py`
- Test: `sv_compare/tests/test_cli.py`

The end-to-end test builds two synthetic runs where SvABA loses a DEL (so the merged ALK call drops to `minPassFilter`) and the TRA shifts 30 bp, then checks the TSVs and that no sample ID or coordinate appears in `summary_deid.json`. Attribution uses only callers with a raw VCF in both runs; callers missing in some runs are listed (caller and run label only) on stdout as `callers missing in some runs: ...` and in `meta.callers_missing`.

- [ ] **Step 1: Write the failing test `sv_compare/tests/test_cli.py`**

```python
import json
import os

import pytest

import sv_compare.cli
from sv_compare.cli import main, sample_labels
from sv_compare.tests.helpers import bedpe_row, write_bedpe, write_vcf

PAIR = "TUMORSECRET1__NORMALSECRET1"


def make_run(root, label, svaba_has_del, delly_tra_pos, with_svaba=True):
    out = os.path.join(str(root), label)
    base = os.path.join(out, "somatic", PAIR)
    write_vcf(base, "delly/{}.delly.vcf.gz".format(PAIR), [
        ("1", 1000, "d1", "<DEL>", "PASS", "SVTYPE=DEL;CHR2=1;END=5000;CT=3to5"),
        ("2", delly_tra_pos, "d2", "<BND>", "PASS", "SVTYPE=BND;CHR2=17;END=7570000;CT=3to5"),
    ])
    write_vcf(base, "manta/{}.manta.vcf.gz".format(PAIR), [
        ("1", 1000, "m1", "<DEL>", "PASS", "SVTYPE=DEL;END=5000"),
    ])
    svaba = [("2", delly_tra_pos, "9:1", "N[17:7570000[", "PASS", "SVTYPE=BND"),
             ("17", 7570000, "9:2", "]2:{}]N".format(delly_tra_pos), "PASS", "SVTYPE=BND")]
    if svaba_has_del:
        svaba.append(("1", 1000, "8:1", "N[1:5000[", "PASS", "SVTYPE=BND"))
    if with_svaba:
        write_vcf(base, "svaba/{}.reheader.svaba.somatic.sv.vcf.gz".format(PAIR), svaba)
    rows = [bedpe_row("2", delly_tra_pos, "17", 7570000, "+-", "BND", callers="delly,svaba",
                      gene2="TP53", site2="Intron of TP53(-)", tumor="TUMORSECRET1", normal="NORMALSECRET1", sv_id="t1")]
    if svaba_has_del:
        rows.append(bedpe_row("1", 1000, "1", 5000, "+-", "DEL", callers="delly,manta,svaba",
                              gene1="ALK", site1="Exon 2 of ALK(-)", tumor="TUMORSECRET1",
                              normal="NORMALSECRET1", sv_id="x1"))
    else:
        rows.append(bedpe_row("1", 1000, "1", 5000, "+-", "DEL", filt="minPassFilter", callers="delly,manta",
                              gene1="ALK", site1="Exon 2 of ALK(-)", tumor="TUMORSECRET1",
                              normal="NORMALSECRET1", sv_id="x1"))
    write_bedpe(base, "combined_svs/{}.unfiltered.bedpe".format(PAIR), rows)
    return out


def test_end_to_end(tmp_path):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    r1 = make_run(tmp_path, "R1", svaba_has_del=False, delly_tra_pos=20030)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, r1, pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\nTP53\tYes\n")
    outdir = tmp_path / "out"

    assert main(["--runs", str(runs), "--oncokb", str(oncokb), "--label", "wgs", "--outdir", str(outdir)]) == 0

    genes = (outdir / "genes.tsv").read_text()
    assert "ALK" in genes and "lost" in genes          # ALK DEL lost PASS at filtered level
    matches = (outdir / "matches.tsv").read_text()
    assert "svaba: lost support" in matches
    assert "new FILTER=minPassFilter" in matches
    assert "breakpoint_shift" in matches               # TRA shifted 30bp

    summary_text = (outdir / "summary_deid.json").read_text()
    for secret in ("TUMORSECRET1", "NORMALSECRET1", PAIR, "7570000"):
        assert secret not in summary_text
    summary = json.loads(summary_text)
    assert summary["meta"]["n_pairs_compared"] == 1
    assert (summary["meta"]["oncokb_file"], summary["meta"]["n_genes"], summary["meta"]["n_impact"]) == ("oncokb.tsv", 2, 2)
    assert summary["meta"]["callers_missing"] == []
    assert {r["sample"] for r in summary["counts"]} == {"S1"}
    assert any(g["gene"] == "ALK" and g["category"] == "lost" for g in summary["genes"])


def test_incomplete_pair_is_skipped(tmp_path):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, tmp_path / "missing", pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\n")
    main(["--runs", str(runs), "--oncokb", str(oncokb), "--outdir", str(tmp_path / "out")])
    assert json.loads((tmp_path / "out" / "summary_deid.json").read_text())["meta"]["n_pairs_skipped"] == 1


def test_sample_labels_are_a_random_permutation(monkeypatch):
    pairs = ["A__N", "B__N", "C__N", "D__N"]
    labels = sample_labels(pairs)
    assert set(labels) == set(pairs) and sorted(labels.values()) == ["S1", "S2", "S3", "S4"]

    class Reverse(object):  # stands in for random.SystemRandom: order comes from the shuffle only
        def shuffle(self, items):
            items.reverse()
    monkeypatch.setattr(sv_compare.cli.random, "SystemRandom", Reverse)
    assert sample_labels(pairs) == {"D__N": "S1", "C__N": "S2", "B__N": "S3", "A__N": "S4"}
    assert pairs == ["A__N", "B__N", "C__N", "D__N"]   # caller's list untouched


def test_caller_missing_in_one_run_is_reported_and_not_attributed(tmp_path, capsys):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    r1 = make_run(tmp_path, "R1", svaba_has_del=False, delly_tra_pos=20030, with_svaba=False)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, r1, pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\n")
    outdir = tmp_path / "out"
    main(["--runs", str(runs), "--oncokb", str(oncokb), "--outdir", str(outdir)])
    out = capsys.readouterr().out
    assert "callers missing in some runs: svaba(R1)" in out
    for secret in ("TUMORSECRET1", "NORMALSECRET1"):
        assert secret not in out
    assert "svaba:" not in (outdir / "matches.tsv").read_text()
    summary = json.loads((outdir / "summary_deid.json").read_text())
    assert summary["meta"]["callers_missing"] == ["svaba(R1)"]


def test_attribution_computed_once_per_call_pair(tmp_path, monkeypatch):
    pairing = tmp_path / "pairing.tsv"
    pairing.write_text("NORMAL_ID\tTUMOR_ID\nNORMALSECRET1\tTUMORSECRET1\n")
    r0 = make_run(tmp_path, "R0", svaba_has_del=True, delly_tra_pos=20000)
    r1 = make_run(tmp_path, "R1", svaba_has_del=False, delly_tra_pos=20030)
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\t{}\t{}\nR1\t{}\t{}\n".format(r0, pairing, r1, pairing))
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text("Hugo Symbol\tMSK-IMPACT\nALK\tYes\n")
    calls = []
    real = sv_compare.cli.attribute
    monkeypatch.setattr(sv_compare.cli, "attribute", lambda *a: calls.append(a) or real(*a))
    main(["--runs", str(runs), "--oncokb", str(oncokb), "--outdir", str(tmp_path / "out")])
    # merged: TRA and DEL shared_changed; filtered: TRA reused, DEL lost (new pair) -> 3, not 4
    assert len(calls) == 3


def test_unknown_baseline_is_an_argument_error(tmp_path):
    runs = tmp_path / "runs.tsv"
    runs.write_text("run\toutDir\tpairing\nR0\tx\ty\n")
    with pytest.raises(SystemExit):
        main(["--runs", str(runs), "--baseline", "R9", "--oncokb", "o.tsv", "--outdir", str(tmp_path / "out")])
```

- [ ] **Step 2: Run — expect failure**

Run: `python3 -m pytest sv_compare/tests/test_cli.py -q`
Expected: FAIL with `No module named 'sv_compare.cli'`

- [ ] **Step 3: Implement `sv_compare/cli.py`**

```python
"""sv_compare command line: compare Tempo SV outputs of several runs against a baseline.

Example:
  python3 -m sv_compare.cli --runs runs.tsv --oncokb cancerGeneList.tsv --label wgs --outdir out/wgs
"""
import argparse
import os
import random
import sys

from .attribute import attribute
from .bedpe import read_bedpe
from .discover import pair_paths, read_pairs, read_runs
from .genes import gene_rows, load_gene_list
from .match import explain_filter_flips, match_calls
from .raw_counts import build_index, count_by_type, load_raw
from .report import fmt_call, summarize, gene_summary, deid_summary, write_html, write_json, write_tsv

COUNT_FIELDS = ["sample", "run", "level", "caller", "svtype", "passed", "n"]
MATCH_FIELDS = ["sample", "comparison", "level", "category", "changes", "svtype", "shift",
                "base_call", "new_call", "base_callers", "new_callers", "base_filter", "new_filter",
                "filter_note", "attribution"]
GENE_FIELDS = ["sample", "comparison", "level", "gene", "impact", "category", "effect_base",
               "effect_new", "svtype", "base_call", "new_call", "filter_note", "attribution"]


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", required=True, help="TSV with columns run, outDir, pairing")
    p.add_argument("--baseline", help="baseline run label (default: first row of --runs)")
    p.add_argument("--oncokb", required=True, help="OncoKB cancerGeneList TSV")
    p.add_argument("--impact", help="optional IMPACT gene list (one per line); overrides MSK-IMPACT column")
    p.add_argument("--window", type=int, default=100, help="breakpoint match window for merged calls (bp)")
    p.add_argument("--raw-window", type=int, default=500,
                   help="window for raw-call lookups in attribution (bp); wider because the merged "
                        "breakpoint can come from a different caller")
    p.add_argument("--label", default="sv_compare", help="label used in report titles, e.g. wgs")
    p.add_argument("--outdir", required=True)
    args = p.parse_args(argv)
    if args.baseline and args.baseline not in [r["run"] for r in read_runs(args.runs)]:
        p.error("--baseline {} is not a run in {}".format(args.baseline, args.runs))
    return args


def load_run(out_dir, pair):
    paths = pair_paths(out_dir, pair)
    calls = read_bedpe(paths["bedpe"])
    raw = {caller: load_raw(path) for caller, path in paths["raw"].items()}
    return calls, raw


def count_rows(pair, run, calls, raw):
    rows = []
    sets = [("raw", caller, c) for caller, c in sorted(raw.items())]
    sets += [("merged", "merged", calls), ("filtered", "merged", [c for c in calls if c["passed"]])]
    for level, caller, cs in sets:
        for (svtype, passed), n in sorted(count_by_type(cs).items()):
            rows.append({"sample": pair, "run": run, "level": level, "caller": caller,
                         "svtype": svtype, "passed": passed, "n": n})
    return rows


def result_row(pair, comparison, level, r):
    ref = r["base"] or r["new"]
    return {
        "sample": pair, "comparison": comparison, "level": level, "category": r["category"],
        "changes": ",".join(r["changes"]), "svtype": ref["svtype"],
        "shift": "" if r["shift"] is None else r["shift"],
        "base_call": fmt_call(r["base"]), "new_call": fmt_call(r["new"]),
        "base_callers": ",".join(r["base"]["callers"]) if r["base"] else "",
        "new_callers": ",".join(r["new"]["callers"]) if r["new"] else "",
        "base_filter": r["base"]["filter"] if r["base"] else "",
        "new_filter": r["new"]["filter"] if r["new"] else "",
        "filter_note": r.get("filter_note", ""), "attribution": "; ".join(r.get("attribution", [])),
    }


def missing_callers(loaded):
    """{(caller, run)} for callers with a raw VCF in some runs of this pair but not in `run`."""
    raw_by_run = {run_label: set(raw) for run_label, (_, raw) in loaded.items()}
    all_callers = set().union(*raw_by_run.values())
    return {(caller, run_label) for run_label, have in raw_by_run.items() for caller in all_callers - have}


def compare_pair(pair, runs, baseline, genes, window, raw_window):
    """Return (count rows, match rows, gene rows, {(caller, run)} of callers missing in a run)."""
    loaded = {run["run"]: load_run(run["outDir"], pair) for run in runs}
    counts, matches, gene_out = [], [], []
    for run_label, (calls, raw) in loaded.items():
        counts += count_rows(pair, run_label, calls, raw)
    base_calls, base_raw = loaded[baseline]
    base_index = {c: build_index(v) for c, v in base_raw.items()}
    for run_label, (new_calls, new_raw) in loaded.items():
        if run_label == baseline:
            continue
        comparison = "{}_vs_{}".format(baseline, run_label)
        new_index = {c: build_index(v) for c, v in new_raw.items()}
        merged = match_calls(base_calls, new_calls, window)
        filtered = explain_filter_flips(
            match_calls([c for c in base_calls if c["passed"]], [c for c in new_calls if c["passed"]], window),
            base_calls, new_calls, window)
        # attribution depends only on the (base call, new call) pair, so the filtered level
        # reuses what the merged level computed (keyed by object identity: same call dicts)
        attributed = {}
        for level, results in (("merged", merged), ("filtered", filtered)):
            for r in results:
                if r["category"] != "shared_unchanged":
                    key = (id(r["base"]), id(r["new"]))
                    if key not in attributed:
                        attributed[key] = attribute(r["base"], r["new"], base_index, new_index, raw_window)
                    r["attribution"] = attributed[key]
                row = result_row(pair, comparison, level, r)
                matches.append(row)
            for g in gene_rows(results, genes):
                row = result_row(pair, comparison, level, g["result"])
                row.update({"gene": g["gene"], "impact": g["impact"], "category": g["category"],
                            "effect_base": g["effect_base"], "effect_new": g["effect_new"]})
                gene_out.append(row)
    return counts, matches, gene_out, missing_callers(loaded)


def sample_labels(pairs):
    """{pair: 'S1'..'Sn'} in a random order, so labels cannot be recomputed from the pairing file."""
    shuffled = list(pairs)
    random.SystemRandom().shuffle(shuffled)
    return {p: "S{}".format(i + 1) for i, p in enumerate(shuffled)}


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    runs = read_runs(args.runs)
    baseline = args.baseline or runs[0]["run"]
    genes = load_gene_list(args.oncokb, args.impact)
    pairs = read_pairs(next(r["pairing"] for r in runs if r["run"] == baseline))
    complete = [p for p in pairs
                if all(os.path.exists(pair_paths(r["outDir"], p)["bedpe"]) for r in runs)]
    skipped = [p for p in pairs if p not in complete]
    if not os.path.isdir(args.outdir):
        os.makedirs(args.outdir)

    counts, matches, gene_out, missing = [], [], [], set()
    for pair in complete:
        c, m, g, mc = compare_pair(pair, runs, baseline, genes, args.window, args.raw_window)
        counts += c
        matches += m
        gene_out += g
        missing |= mc
    # caller names and run labels only; such callers are left out of attribution
    callers_missing = ["{}({})".format(caller, run) for caller, run in sorted(missing)]

    out = lambda name: os.path.join(args.outdir, name)
    write_tsv(out("counts.tsv"), counts, COUNT_FIELDS)
    write_tsv(out("matches.tsv"), [m for m in matches if m["category"] != "shared_unchanged"], MATCH_FIELDS)
    write_tsv(out("genes.tsv"), gene_out, GENE_FIELDS)
    genes_summary = gene_summary(gene_out)
    write_tsv(out("gene_summary.tsv"), genes_summary,
              ["comparison", "level", "gene", "impact", "category", "n_events", "n_samples"])
    with open(out("skipped_pairs.txt"), "w") as fh:
        fh.write("".join(p + "\n" for p in skipped))

    count_totals = summarize(counts, ["run", "level", "caller", "svtype", "passed"], "n")
    match_totals = summarize(matches, ["comparison", "level", "category"])
    title = "SV comparison ({}) baseline {}".format(args.label, baseline)
    write_html(out("report.html"), title, [
        ("Counts by SV type (all pairs)", count_totals, ["run", "level", "caller", "svtype", "passed", "n"]),
        ("Match categories (all pairs)", match_totals, ["comparison", "level", "category", "n"]),
        ("Cancer genes (OncoKB; impact = MSK-IMPACT)", [g for g in genes_summary if g["category"] != "shared_unchanged"],
         ["comparison", "level", "gene", "impact", "category", "n_events", "n_samples"]),
        ("Cancer-gene events", [g for g in gene_out if g["category"] != "shared_unchanged"], GENE_FIELDS),
    ])

    labels = sample_labels(complete)
    meta = {"label": args.label, "baseline": baseline, "runs": [r["run"] for r in runs],
            "window": args.window, "raw_window": args.raw_window,
            "n_pairs_compared": len(complete), "n_pairs_skipped": len(skipped),
            "callers_missing": callers_missing, "oncokb_file": os.path.basename(args.oncokb),
            "n_genes": len(genes), "n_impact": sum(1 for g in genes.values() if g)}
    write_json(out("summary_deid.json"), deid_summary(meta, counts, matches, gene_out, labels))

    # stdout carries aggregates only (no sample IDs or coordinates)
    print("pairs compared: {}  skipped: {}".format(len(complete), len(skipped)))
    if callers_missing:
        print("callers missing in some runs: " + ", ".join(callers_missing))
    for row in match_totals:
        print("{comparison}\t{level}\t{category}\t{n}".format(**row))
    return 0


if __name__ == "__main__":
    sys.exit(main())
```

- [ ] **Step 4: Run the full suite — expect pass**

Run: `python3 -m pytest sv_compare/tests -q`
Expected: `56 passed`

- [ ] **Step 5: Commit**

```bash
git add sv_compare/cli.py sv_compare/tests/test_cli.py
git commit -m "sv_compare: command line entry point and end-to-end test"
```

### Task 16: Iris job templates

**Files:**
- Create: `sv_compare/iris/run_tempo.sh.template`
- Create: `sv_compare/iris/run_compare.sh.template`
- Create: `sv_compare/iris/render.sh` (executable)
- Create: `sv_compare/iris/trace_summary.sh`, `sv_compare/iris/outputs_summary.sh` (executable), `sv_compare/iris/stable_callers.py`

Each run writes its own `trace-<run>.txt`, `report-<run>.html` and `timeline-<run>.html` in the launch directory, so runs never overwrite each other's trace. Templates contain only paths built from `WORKROOT`, assay (`wgs`/`wes`) and run (`r0`/`r1`/`r2`) — no sample IDs. Input TSVs are expected at `WORKROOT/inputs/<assay>_bamMapping.tsv` and `WORKROOT/inputs/<assay>_pairing.tsv`. Each launch gets a unique run name `<run>-<assay>-<timestamp>`. From `.nextflow/history`, a resubmitted run resumes its own latest session (retry); a first R1/R2 attempt resumes the latest successful (`OK`) R0 session; a first R0 attempt starts fresh. R1 and R2 must not run concurrently in one launch directory.

- [ ] **Step 1: Create `sv_compare/iris/run_tempo.sh.template`**

```bash
#!/bin/bash
#SBATCH --job-name=tempo-__RUN__-__ASSAY__
#SBATCH --partition=cmobic_cpu
#SBATCH --time=7-00:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --output=__WORKROOT__/launch/__ASSAY__/tempo-__RUN__.%j.log
# Nextflow head job for one Tempo run (rendered by render.sh; no sample IDs in here).
set -euo pipefail
cd __WORKROOT__/launch/__ASSAY__
__NXF_SETUP__

# Nextflow >= 23 will not overwrite an existing trace/report/timeline (it silently skips writing),
# so keep any copies from an earlier attempt of this run under a timestamped name.
for f in trace-__RUN__.txt report-__RUN__.html timeline-__RUN__.html; do
  if [ -e "$f" ]; then mv "$f" "$f.$(date +%Y%m%d%H%M%S)"; fi
done

# r1 and r2 must not run concurrently in one launch directory: both would resume the same r0
# session (Nextflow locks a session's cache) and append to the same .nextflow/history.
# .nextflow/history is tab-separated: timestamp, duration, run name, status, revision, session id, command
history_sid() {  # $1: awk condition; prints the session id of the last matching line (none if no history)
  if [ -f .nextflow/history ]; then awk -F'\t' "$1 {sid=\$6} END {print sid}" .nextflow/history; fi
}
# A retry of this run resumes its own latest session; a first r1/r2 attempt resumes the latest
# successful r0 session; a first r0 attempt starts fresh.
SID=$(history_sid '$3 ~ "^__RUN__-__ASSAY__-"')
if [ -z "$SID" ] && [ "__RUN__" != "r0" ]; then
  SID=$(history_sid '$3 ~ "^r0-__ASSAY__-" && $4 == "OK"')
  if [ -z "$SID" ]; then echo "no successful r0-__ASSAY__ session in .nextflow/history" >&2; exit 1; fi
fi
RESUME=""
if [ -n "$SID" ]; then RESUME="-resume $SID"; fi

nextflow run __WORKROOT__/code/__RUN__/dsl2.nf \
  -profile iris \
  -name __RUN__-__ASSAY__-$(date +%Y%m%d%H%M%S) \
  --assayType __ASSAYTYPE__ \
  --workflows sv \
  --bamMapping __WORKROOT__/inputs/__ASSAY___bamMapping.tsv \
  --pairing __WORKROOT__/inputs/__ASSAY___pairing.tsv \
  --outDir __WORKROOT__/results/__RUN__/__ASSAY__ \
  -with-trace trace-__RUN__.txt \
  -with-report report-__RUN__.html \
  -with-timeline timeline-__RUN__.html \
  $RESUME
```

- [ ] **Step 2: Create `sv_compare/iris/run_compare.sh.template`**

```bash
#!/bin/bash
#SBATCH --job-name=sv-compare-__ASSAY__
#SBATCH --partition=cmobic_cpu
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=__WORKROOT__/compare/__ASSAY__/sv_compare.%j.log
set -euo pipefail
mkdir -p __WORKROOT__/compare/__ASSAY__
cd __WORKROOT__/code/sv-compare
python3 -m sv_compare.cli \
  --runs __WORKROOT__/compare/__ASSAY__/runs.tsv \
  --oncokb __WORKROOT__/inputs/cancerGeneList.tsv \
  --label __ASSAY__ \
  --outdir __WORKROOT__/compare/__ASSAY__
```

- [ ] **Step 3: Create `sv_compare/iris/render.sh`**

```bash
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
```

- [ ] **Step 4: Create `sv_compare/iris/trace_summary.sh`** (per-run process x status counts; no sample IDs)

```bash
#!/bin/bash
# Per-run counts of (process, status) from trace-<run>.txt files. No sample IDs are printed.
# Usage: trace_summary.sh <launch dir>
set -euo pipefail
cd "$1"
for r in r0 r1 r2; do
  f=trace-$r.txt
  if [ ! -f "$f" ]; then echo "== $r: no $f"; continue; fi
  echo "== $r"
  # a header without process/status columns fails the pipeline (pipefail) instead of printing blanks
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i
                    if(!("process" in h) || !("status" in h)){print FILENAME ": no process/status column in header" > "/dev/stderr"; exit 1}
                    next}
              {p=$h["process"]; sub(/.*:/, "", p); print p, $h["status"]}' "$f" | sort | uniq -c
done
```

- [ ] **Step 5: Create `sv_compare/iris/outputs_summary.sh`** (file names per caller folder with the pair directory's tumor and normal IDs replaced literally by `<tumor>`/`<normal>`, plus iAnnotateSV column names)

```bash
#!/bin/bash
# File names per SV caller folder, plus the columns after NORMAL_ID in one unfiltered.bedpe
# (the iAnnotateSV columns). Each pair directory is <tumor>__<normal>; in the path relative to
# it, those exact strings are replaced literally (no regex, longer first) by <tumor> and <normal>,
# e.g. delly/<tumor>__<normal>_DEL.delly.vcf.gz or brass/<tumor>_vs_<normal>.annot.vcf.gz.
# The pair directory itself is never printed.
# Usage: outputs_summary.sh <results/<run>/<assay> dir>
set -euo pipefail
cd "$1/somatic"
for c in delly manta svaba brass combined_svs; do
  echo "== $c"
  find . -path "./*/$c/*" \( -name '*.vcf.gz' -o -name '*.bedpe' \) | awk '
    # replace every literal occurrence of old in s by new
    function lit(s, old, new,   out, i) {
      if (old == "") return s
      out = ""
      while ((i = index(s, old)) > 0) { out = out substr(s, 1, i - 1) new; s = substr(s, i + length(old)) }
      return out s
    }
    {
      p = substr($0, 3)                                    # drop leading ./
      pair = substr(p, 1, index(p, "/") - 1); rel = substr(p, length(pair) + 2)
      k = index(pair, "__")
      if (k > 0) { t = substr(pair, 1, k - 1); n = substr(pair, k + 2) } else { t = pair; n = "" }
      # \001/\002 placeholders so the shorter ID cannot match inside an inserted token
      if (length(n) > length(t)) { rel = lit(rel, n, "\002"); rel = lit(rel, t, "\001") }
      else { rel = lit(rel, t, "\001"); rel = lit(rel, n, "\002") }
      rel = lit(lit(rel, "\001", "<tumor>"), "\002", "<normal>")
      print rel
    }' | sort | uniq -c
done
echo "== unfiltered.bedpe columns after NORMAL_ID"
# -print -quit and awk 'exit' instead of `| head -1`, which can SIGPIPE the writer under pipefail
f=$(find . -name '*.unfiltered.bedpe' -print -quit)
if [ -z "$f" ]; then echo "no unfiltered.bedpe found"; exit 0; fi
awk '!/^##/{print; exit}' "$f" | tr '\t' '\n' | awk 'seen{print} $0=="NORMAL_ID"{seen=1}'
```

- [ ] **Step 6: Create `sv_compare/iris/stable_callers.py`** (Manta/BRASS totals per run from the de-identified summary)

```python
"""Print total Manta/BRASS calls per run from summary_deid.json (should be equal across runs).

Usage: python3 stable_callers.py <summary_deid.json>
"""
import json
import sys
from collections import Counter

summary = json.load(open(sys.argv[1]))
totals = Counter()
for row in summary["counts"]:
    if row["level"] == "raw" and row["caller"] in ("manta", "brass"):
        totals[(row["caller"], row["run"])] += row["n"]
for (caller, run), n in sorted(totals.items()):
    print(caller, run, n)
print("gene summary rows:", len(summary["genes"]))
```

- [ ] **Step 7: Test the helpers on fake data**

```bash
chmod +x sv_compare/iris/*.sh
T=$SCRATCH/fake && P='T.1-x__N+2.y' && B="$T/res/somatic/$P" && mkdir -p $T/launch "$B/delly" "$B/brass" "$B/combined_svs"
printf 'task_id\tprocess\tstatus\n1\tsv_wf:SomaticDellyCall\tCOMPLETED\n2\tSomaticRunManta\tCACHED\n' > $T/launch/trace-r0.txt
touch "$B/delly/$P.delly.vcf.gz" "$B/delly/${P}_DEL.delly.vcf.gz" "$B/brass/T.1-x_vs_N+2.y.annot.vcf.gz"
printf '##x\n#CHROM_A\tNORMAL_ID\tgene1\tsite1\n' > "$B/combined_svs/$P.unfiltered.bedpe"
sv_compare/iris/trace_summary.sh $T/launch
sv_compare/iris/outputs_summary.sh $T/res
sv_compare/iris/outputs_summary.sh $T/res | grep -c 'TA\|NB' || true
sv_compare/iris/outputs_summary.sh $T/res | grep -cF -e 'T.1' -e '1-x' -e 'N+2' -e '2.y' || true
echo '{"counts":[{"level":"raw","caller":"manta","run":"R0","n":3},{"level":"raw","caller":"manta","run":"R1","n":3}],"genes":[]}' > $T/s.json
python3 sv_compare/iris/stable_callers.py $T/s.json
```

Expected: `1 SomaticDellyCall COMPLETED`, `1 SomaticRunManta CACHED`, `== r1: no trace-r1.txt`; `delly/<tumor>__<normal>.delly.vcf.gz`, `delly/<tumor>__<normal>_DEL.delly.vcf.gz`, `brass/<tumor>_vs_<normal>.annot.vcf.gz` and `combined_svs/<tumor>__<normal>.unfiltered.bedpe`; columns `gene1`, `site1`; `0` (no ID or ID fragment printed, even with `.`, `-` and `+` in the IDs); `manta R0 3`, `manta R1 3`.

- [ ] **Step 8: Render one script and syntax-check it**

```bash
chmod +x sv_compare/iris/render.sh
sv_compare/iris/render.sh sv_compare/iris/run_tempo.sh.template $SCRATCH/render_check.sh /data1/core005/noronhaa/svup wgs r1 "module load java && export A=1"
grep -Fx 'module load java && export A=1' $SCRATCH/render_check.sh
grep -n "r0-wgs\|r1-wgs\|assayType\|wgs_bamMapping\|with-trace" $SCRATCH/render_check.sh && bash -n $SCRATCH/render_check.sh && echo syntax-ok
```

Expected: `module load java && export A=1` exactly as given (sed-special `&` escaped by render.sh), then the grep lines (`r1-wgs-` retry and `r0-wgs-` session lookups, `-name r1-wgs-$(date ...)`, `--assayType genome`, `inputs/wgs_bamMapping.tsv`, `-with-trace trace-r1.txt`) and `syntax-ok`.

- [ ] **Step 9: Commit and ask the user to push**

```bash
git add sv_compare/iris
git commit -m "sv_compare: Iris SLURM templates for Tempo runs and comparison"
```

User runs: `! git -C /Users/anoronha/git/upgrade_sv_tempo push -u origin tools/sv-compare`

---

## Phase C — Iris

**Pause here until the user brings up the samples.** Agree on `WORKROOT` with the user (proposed: `/data1/core005/noronhaa/sv_upgrade_2026-12`). Below, replace `WORKROOT` with that path.

### Task 17: Iris setup

- [ ] **Step 1: Environment check**

```bash
hpcgate status
hpcgate run 'command -v nextflow; nextflow -version 2>&1 | grep -i version | head -2; module avail nextflow 2>&1 | tail -5; python3 --version; command -v singularity apptainer'
```

Record how Nextflow is made available (e.g. `module load nextflow/<ver>` or a path) as `NXF_SETUP` for rendering. The branches require **Nextflow >= 25.04.7**; if Iris only offers older versions, stop and ask the user (a per-user install with `NXF_VER=25.04.7` is an option). If `python3` is older than 3.6, stop and ask the user.

- [ ] **Step 2: Create the folder layout and clone the four branches**

```bash
hpcgate run 'mkdir -p WORKROOT/{code,inputs,launch/wgs,launch/wes,results,compare/wgs,compare/wes} && cd WORKROOT/code && \
  git clone -q -b feature/iris-migration-wgs https://github.com/mskcc/tempo.git r0 && \
  git clone -q -b test/iris-delly150-svaba https://github.com/mskcc/tempo.git r1 && \
  git clone -q -b test/iris-delly282-svaba https://github.com/mskcc/tempo.git r2 && \
  git clone -q -b tools/sv-compare https://github.com/mskcc/tempo.git sv-compare && \
  for d in r0 r1 r2 sv-compare; do echo "$d $(git -C $d log -1 --format=%h)"; done'
```

Expected: four lines with commit hashes matching the pushed branches.

- [ ] **Step 3: Run the tool's tests on Iris** (synthetic data only; checks the Python version works)

```bash
hpcgate run 'cd WORKROOT/code/sv-compare && python3 -m pytest sv_compare/tests -q 2>&1 | tail -3 || python3 -c "import sv_compare.cli; print(\"import ok\")"'
```

Expected: `56 passed`, or `import ok` if pytest is not installed on Iris.

- [ ] **Step 4: Get the OncoKB gene list onto Iris**

```bash
hpcgate run 'cd WORKROOT/inputs && curl -fsSL -o cancerGeneList.tsv https://www.oncokb.org/api/v1/utils/cancerGeneList.txt && head -1 cancerGeneList.tsv | tr "\t" "\n" | grep -n "Hugo Symbol\|MSK-IMPACT" && wc -l < cancerGeneList.tsv && date +%F > cancerGeneList.retrieved'
```

Expected: both column names found and roughly 1,200 lines. If the download fails (no internet on the node) or the columns differ, ask the user for a copy on Iris and its path; if IMPACT is not a column, ask for an IMPACT gene list and pass it with `--impact` (add `--impact WORKROOT/inputs/impact_genes.txt` to `run_compare.sh.template` rendering).

- [ ] **Step 5: Inputs from the user**

Ask the user for the WGS and WES bamMapping and pairing TSV paths on Iris. Copy them into place and check only their shape:

```bash
hpcgate run 'cp <user wgs bamMapping> WORKROOT/inputs/wgs_bamMapping.tsv && cp <user wgs pairing> WORKROOT/inputs/wgs_pairing.tsv && \
  cp <user wes bamMapping> WORKROOT/inputs/wes_bamMapping.tsv && cp <user wes pairing> WORKROOT/inputs/wes_pairing.tsv && \
  for f in WORKROOT/inputs/*_{bamMapping,pairing}.tsv; do echo "$(basename $f): $(($(wc -l < $f) - 1)) rows; columns: $(head -1 $f | tr "\t" " ")"; done; \
  cut -f2 WORKROOT/inputs/wgs_bamMapping.tsv | sort | uniq -c; cut -f2 WORKROOT/inputs/wes_bamMapping.tsv | sort | uniq -c'
```

Expected: bamMapping columns `SAMPLE TARGET BAM BAI`, pairing columns include `TUMOR_ID NORMAL_ID`; TARGET values are target names only (e.g. `wgs`, `idt`). Confirm with the user that `--genome` default `GRCh37` matches their BAMs; if not, add `--genome GRCh38` to `run_tempo.sh.template` before rendering.

### Task 18: Run R0 → R1 → R2 for WGS and WES

- [ ] **Step 1: Render the six head-job scripts locally**

```bash
cd /Users/anoronha/git/upgrade_sv_tempo
for a in wgs wes; do for r in r0 r1 r2; do
  sv_compare/iris/render.sh sv_compare/iris/run_tempo.sh.template $SCRATCH/iris/tempo-$r-$a.sh WORKROOT $a $r "<NXF_SETUP from Task 17>"
done; done
```

(`mkdir -p $SCRATCH/iris` first.)

- [ ] **Step 2: Submit R0, then chain R1 and R2 with `afterany` dependencies**

For each assay (`wgs`, then `wes`):

```bash
hpcgate submit --local $SCRATCH/iris/tempo-r0-wgs.sh -D WORKROOT/launch/wgs
# note the job id J0 printed
hpcgate submit --local $SCRATCH/iris/tempo-r1-wgs.sh -D WORKROOT/launch/wgs -d afterany:J0
# note J1
hpcgate submit --local $SCRATCH/iris/tempo-r2-wgs.sh -D WORKROOT/launch/wgs -d afterany:J1
```

`afterany` (not `afterok`) because a Nextflow run with ignored tasks can still exit 0, and a failed R0 is handled in Step 3 anyway. The runs must not overlap: two Nextflow runs cannot resume the same session concurrently.

- [ ] **Step 3: Monitor**

```bash
hpcgate history | head -20
hpcgate tail WORKROOT/launch/wgs/tempo-r0.<jobid>.log
```

If R0 fails, cancel the dependent jobs (ask the user first — mass job cancels are reviewed by a person), fix, and resubmit.

- [ ] **Step 4: Verify success and caching from the traces** (aggregates only)

```bash
hpcgate run 'bash WORKROOT/code/sv-compare/sv_compare/iris/trace_summary.sh WORKROOT/launch/wgs'
hpcgate run 'bash WORKROOT/code/sv-compare/sv_compare/iris/trace_summary.sh WORKROOT/launch/wes'
```

Expected:
- No `FAILED` rows for `SomaticDellyCall`, `SomaticDellyCombine`, `SomaticRunSvABA`, `SomaticMergeSVs`, `SomaticSVVcf2Bedpe`, `SomaticAnnotateSVBedpe` in the final attempt (retried-then-`COMPLETED` is fine).
- In the R1 and R2 traces: `SomaticRunManta`, facets (`DoFacets`, `SnpPileup`) and BRASS (`SomaticRunBRASS*`, WGS) show `CACHED`. If they do not, note it for the report ("Manta/BRASS reran; may include rerun noise").


- [ ] **Step 5: Confirm raw-file patterns** (file suffixes only, no pair names)

```bash
hpcgate run 'bash WORKROOT/code/sv-compare/sv_compare/iris/outputs_summary.sh WORKROOT/results/r0/wgs'
```

Expected: delly shows `delly/<tumor>__<normal>.delly.vcf.gz` (the concatenated file) plus per-type files (`delly/<tumor>__<normal>_DEL.delly.vcf.gz`, ...); svaba shows `svaba/<tumor>__<normal>.reheader.svaba.somatic.sv.vcf.gz`; brass shows its VCF name(s), e.g. `brass/<tumor>_vs_<normal>.annot.vcf.gz`; any remaining text that looks sample-derived means a file name does not use the exact pair IDs — stop and report only that it happened; if no unfiltered.bedpe exists yet the last block says `no unfiltered.bedpe found`; the last block lists iAnnotateSV column names including `gene1 site1 gene2 site2 fusion`. If any pattern or column name differs from `RAW_PATTERNS` in `sv_compare/discover.py` or `ANNOTATION_COLUMNS` in `sv_compare/bedpe.py`, update them locally (and the matching test), rerun the tests, commit, have the user push, and `git -C WORKROOT/code/sv-compare pull` via `hpcgate run`.

- [ ] **Step 6: Delly 2.8.2 checks deferred from the smoke test** (counts only)

```bash
hpcgate run 'cd WORKROOT/results/r2/wgs/somatic && for f in $(find . -path "*/delly/*_*.delly.vcf.gz" | head -20); do gzip -dc $f | grep -v "^#" | cut -f5,8 | grep -oE "SVTYPE=[^;]+"; done | sort | uniq -c; \
  gzip -dc $(find . -path "*/delly/*_DEL.delly.vcf.gz" | head -1) | grep "^##FORMAT" | grep -oE "ID=(DV|RV)" | sort -u'
```

Expected: `ID=DV` and `ID=RV`. If any `SVTYPE=DEL:TR`/`INS:TR` appears, apply the Task 5 Step 6 normalization on R2, have the user push, and rerun R2 (resume) before comparing.

### Task 19: Run the comparison on Iris

- [ ] **Step 1: Write runs.tsv files on Iris**

```bash
hpcgate run 'for a in wgs wes; do printf "run\toutDir\tpairing\nR0\tWORKROOT/results/r0/$a\tWORKROOT/inputs/${a}_pairing.tsv\nR1\tWORKROOT/results/r1/$a\tWORKROOT/inputs/${a}_pairing.tsv\nR2\tWORKROOT/results/r2/$a\tWORKROOT/inputs/${a}_pairing.tsv\n" > WORKROOT/compare/$a/runs.tsv; done; cat WORKROOT/compare/wgs/runs.tsv'
```

- [ ] **Step 2: Render and submit the comparison jobs**

```bash
mkdir -p $SCRATCH/iris
for a in wgs wes; do
  sv_compare/iris/render.sh sv_compare/iris/run_compare.sh.template $SCRATCH/iris/compare-$a.sh WORKROOT $a
  hpcgate submit --local $SCRATCH/iris/compare-$a.sh -D WORKROOT/compare/$a
done
```

- [ ] **Step 3: Read the aggregate stdout**

```bash
hpcgate tail WORKROOT/compare/wgs/sv_compare.<jobid>.log
hpcgate tail WORKROOT/compare/wes/sv_compare.<jobid>.log
```

Expected: `pairs compared: N  skipped: 0` and one line per comparison/level/category. If `skipped` > 0, report the count to the user (names are in `skipped_pairs.txt` on Iris for them to view).

- [ ] **Step 4: Sanity checks** (aggregates only)

```bash
hpcgate run 'python3 WORKROOT/code/sv-compare/sv_compare/iris/stable_callers.py WORKROOT/compare/wgs/summary_deid.json'
hpcgate run 'python3 WORKROOT/code/sv-compare/sv_compare/iris/stable_callers.py WORKROOT/compare/wes/summary_deid.json'
```

Expected: Manta (and BRASS for WGS) totals are identical across R0/R1/R2. If not, the cached-result assumption failed for those callers; flag it in the summary to the user.

### Task 20: Review and shareable summary

- [ ] **Step 1:** Tell the user where the report is: `WORKROOT/compare/<assay>/report.html` plus `counts.tsv`, `matches.tsv`, `genes.tsv`, `gene_summary.tsv`. They review on Iris.
- [ ] **Step 2:** Ask the user whether to build the shareable page. If yes, read `summary_deid.json` via `hpcgate run 'cat WORKROOT/compare/wgs/summary_deid.json'` (it holds only S-labels, counts, caller labels and gene names). Show the user what will be published and get approval, then load the `artifact-design` skill and publish a private page with: counts by SV type per run/level/caller, match categories per comparison/level, attribution summary, and the cancer-gene table (IMPACT flagged).
- [ ] **Step 3:** Update the vault (`Work/ClaudeCode/upgrade_sv_tempo/README.md` + session log) per the user's CLAUDE.md, without sample IDs.

---

## Known gaps carried from the spec

- Germline SV results are not compared; `GermlineDellyCall` is upgraded and only smoke-tested (Task 5).
- Read support is not compared on merged calls (representative-caller FORMAT fields differ across callers).
- bcftools in the Delly image moves 1.9 → 1.13 in R2 (Ubuntu 22.04 package).
