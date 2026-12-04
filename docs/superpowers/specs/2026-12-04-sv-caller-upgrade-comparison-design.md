# SV caller upgrade comparison (Delly + SvABA) — design

Date: 2026-12-04
Branch: `tools/sv-compare` (tooling and this spec only; never merged into pipeline PRs)

## Goal

Decide whether to adopt the Delly and SvABA upgrades in Tempo by comparing somatic SV results on Iris against the current baseline, and choose between Delly 1.5.0 and Delly 2.8.2.

## Runs

| Run | Branch | Delly | SvABA |
|---|---|---|---|
| R0 baseline | `feature/iris-migration-wgs` | 0.8.2 (`delly-bcftools:0.0.1`) | 1.1.3 (`svaba:0.0.1`) |
| R1 | `test/iris-delly150-svaba` = R0 + `feature/upgrade_delly_v150` + `update/svaba` | 1.5.0 (`delly-bcftools:0.0.4`) | commit `ab39e3f` (`svaba:0.0.2`) |
| R2 | `test/iris-delly282-svaba` = R1 + Delly 2.8.2 changes | 2.8.2 (`delly-bcftools:0.0.5`) | commit `ab39e3f` (`svaba:0.0.2`) |

Delly and SvABA changes are attributed per locus using the caller labels in the merged calls, so no SvABA-only run is needed. R1 vs R2 shares SvABA and so isolates Delly 1.5.0 vs 2.8.2.

Test branches exist only for this evaluation. If a configuration is adopted, the PR comes from a clean branch.

## 1. Pipeline changes

### R1 `test/iris-delly150-svaba`
- Branch from `feature/iris-migration-wgs`; merge `feature/upgrade_delly_v150` and `update/svaba`. Their `containers.config` hunks do not overlap with each other or with the base's SomaticAnnotateMaf change.
- No code changes. `feature/upgrade_delly_v150` points all three Delly processes to `cmopipeline/delly-bcftools:0.0.4` (Delly 1.5.0, confirmed on Docker Hub; commit `80c6d858`). Merge the latest `feature/upgrade_delly_v150` into R1 so R2 inherits it. Confirm `cmopipeline/svaba:0.0.2` exists on Docker Hub; build and push if not.

### R2 `test/iris-delly282-svaba`
- Branch from R1.
- `containers/delly-bcftools/Dockerfile`: rewrite on `ubuntu:22.04` (multi-arch) with apt `bcftools`/`tabix` and the official Delly v2.8.2 release binary for the build's `TARGETARCH` (`delly-v2.8.2-linux-amd64` / `-linux-arm64`); `version.image="0.0.5"`. The old `halllab/bcftools:v1.9` base is amd64-only, so it cannot produce an arm64 image. Build and push for `linux/amd64` and `linux/arm64`. Note: bcftools moves from 1.9 to the Ubuntu 22.04 package (1.13) for the Delly processes.
- `conf/containers.config`: `SomaticDellyCall`, `.*DellyCombine`, `GermlineDellyCall` → `cmopipeline/delly-bcftools:0.0.5`.
- `delly call` → `delly sr` (renamed in Delly v2.3.0) in `modules/process/SV/SomaticDellyCall.nf` and `modules/process/GermSV/GermlineDellyCall.nf`.
- CLI verification in the built image:
  - `delly sr`: `--svtype`, `--genome`, `--exclude`, `--outfile`
  - `delly filter`: `--filter somatic`, `--filter germline`, `-a`, `--samples`, `--outfile`
  - FORMAT `DV` and `RV` still emitted (used by the `bcftools filter` expressions in `SomaticDellyCall`)
  - Fix anything changed on this branch.
- SV type labels: Delly ≥2.3.0 annotates tandem repeats as `DEL:TR` / `INS:TR`. Determine whether this appears in `INFO/SVTYPE` or only ALT, and whether `mergesvvcf`, `filter-sv-vcf.py` and vcf2bedpe handle it. If not, normalize to `DEL`/`INS` in `SomaticDellyCall` (and `GermlineDellyCall`).

### Germline Delly
`GermlineDellyCall` is upgraded along with the somatic processes in R1 and R2 (same image; R2 also switches to `delly sr`). Germline SV results are **not** compared in this evaluation — only the smoke test exercises it. This is a known gap for the eventual PR to accept or cover separately.

### Smoke test
Before Iris, run each test branch locally with `-profile test` (Docker, Travis test-data) and `--workflows sv,germSV` and confirm it completes.

## 2. Iris runs

- Working folder under `/data1/core005/noronhaa/` containing one checkout per branch, `inputs/` (user-supplied bamMapping and pairing TSVs) and a single shared `launch/` directory (shared `work/` and `.nextflow/` history).
- Command per run: `nextflow run <checkout>/dsl2.nf -profile iris --bamMapping inputs/<x>.tsv --pairing inputs/<x>_pairing.tsv --workflows sv --assayType genome|exome --outDir results/<R0|R1|R2>/<wgs|wes>`.
- Head jobs submitted via `hpcgate submit`.
- WGS and WES are separate runs (6 total). WGS is the primary comparison; WES checks the exome path and gives a smaller comparison.
- Separate launch directories per assay (`launch/wgs`, `launch/wes`). Within each, R0 runs first, then R1, then R2, each with `-resume <R0 session id>`. Runs are chained with SLURM `afterany` dependencies; they must not overlap, because two Nextflow runs cannot resume the same session concurrently.
- Cache verification: Manta, facets and BRASS tasks in R1/R2 traces should be `CACHED`. If not, the comparison proceeds and the report notes possible rerun noise in those callers.
- Failure check: the `iris` profile retries then ignores failed tasks, so a zero exit does not mean success. Inspect each trace for failed/ignored SV tasks. A pair is compared only if all three runs completed its SV workflow.

## 3. Comparison tool `sv_compare`

Standalone Python 3 package on `tools/sv-compare`. Python 3.6+ standard library only (no pandas), so it runs on Iris without installing anything; VCFs parsed with `gzip`.

**Input:** `runs.tsv` with columns `run` (R0/R1/R2), `outDir`, `pairing` (path to pairing TSV); baseline is R0.

Per pair, files read from `<outDir>/somatic/<tumor>__<normal>/`:
- raw: `delly/<pair>.delly.vcf.gz` (all SV types concatenated), `manta/*.manta.vcf.gz`, `svaba/*.svaba.somatic.sv.vcf.gz`, `brass/*.vcf.gz` (WGS)
- merged and filtered: `combined_svs/<pair>.unfiltered.bedpe`. This holds every merged record (the bedpe form of `merged.vcf.gz`, i.e. calls with at least `passMin` callers) with its FILTER, merge INFO (`Callers`, `NumCallersPass`, `<caller>_filters`) and iAnnotateSV columns. Merged level = all rows; filtered level = `FILTER == PASS` rows, which is exactly `final.bedpe`.

Exact Manta/SvABA/BRASS filenames are confirmed against real output during implementation.

### Modules
1. **`svtype.py`** — normalize each caller's records to TRA/BND, INS, INV, DEL, DUP.
   - Delly `DEL:TR`/`INS:TR` → DEL/INS with a TR flag.
   - SvABA types inferred:
     - different chromosomes → TRA
     - `+-` → DEL
     - `-+` → DUP
     - `++`/`--` → INV
     - indels → INS/DEL
2. **`raw_counts.py`** — counts by run × caller × SV type × PASS for the published per-caller VCFs (for Delly, post `delly filter`). Manta/BRASS counts are expected identical across runs.
3. **`match.py`** — one-to-one, nearest-first matching of baseline vs each new run. A match requires:
   - same SV type
   - both breakpoints within ±W bp (default 100, configurable)
   - for TRA, same chromosome pair
   - same strands

   Applied to merged calls (merged VCF) and filtered calls (`final.bedpe`, with `unfiltered.bedpe` used to explain PASS flips: filter tag changes or caller support below `passMin`). Categories:
   - shared-unchanged
   - shared-changed (breakpoint shift, caller set / `NumCallersPass`, PASS status, FILTER value). Read support is not compared: merged records carry the representative caller's FORMAT fields, which are not comparable across callers.
   - lost
   - gained
4. **`attribute.py`** — for every changed/lost/gained call, give the supporting callers in each run (merge labels), confirmed by a ±W lookup in each caller's raw VCF. Output labels like `svaba: lost support`, `delly: breakpoint shifted 240bp`, `manta: unchanged`.
5. **`genes.py`** — using iAnnotateSV gene/site/fusion/frame columns (names confirmed against a real `final.bedpe`), keep calls touching an OncoKB cancer gene; flag IMPACT genes. Per gene × run: SVs and effects, with changes marked: gained/lost, intergenic ↔ disrupting, fusion frame change. Gene lists are user-supplied fixed versions or pulled once; the version used is recorded in the report.
6. **`report.py`** — writes to Iris:
   - per-SV match tables, per-gene tables, count tables (TSV)
   - a self-contained HTML report
   - `summary_deid.json`: counts by type/caller/level and gene names with change categories; samples relabeled S1…Sn; no sample IDs or coordinates

### Tests
Local unit tests on synthetic VCF/bedpe fixtures (no real data):
- SvABA type inference
- matching edge cases (shift at ±W boundary, one-to-many candidates)
- attribution
- de-identification: no input sample ID appears in `summary_deid.json`

## 4. Order of work

1. Build R1/R2 branches; R2 image, `sr` switch, CLI and SV-type checks.
2. Local smoke test of both branches.
3. Write `sv_compare` and tests locally; push `tools/sv-compare`.
4. **Pause for samples:** user gives input TSV paths on Iris. Check their shape only; user picks WGS and WES pairs.
5. Run R0 → R1 + R2 for WGS and WES; verify caching and no failed SV tasks.
6. Run `sv_compare` on Iris via `hpcgate submit`; only aggregate counts are read back into the session.
7. User reviews the HTML report on Iris, then approves `summary_deid.json` before a shareable page is published from it.

## Data handling

- Per-sample outputs stay on Iris.
- Sample IDs, per-sample coordinates and per-patient tables never enter git, the session transcript or published pages.
- Branches contain only code and synthetic test fixtures.

## Done when

- R1 and R2 complete the SV workflow on all chosen pairs with no failed/ignored Delly or SvABA tasks.
- The report contains:
  - raw/merged/filtered counts by SV type
  - merged and filtered matching
  - caller attribution for every changed call
  - the OncoKB gene view with IMPACT flags
- The user can decide Delly 1.5.0 vs 2.8.2 and whether to adopt the SvABA update.

## Out of scope

- Germline SV result comparison (smoke test only; see Germline Delly above)
- HRDetect and clonality
- Filter threshold tuning
- The pipeline PR itself
