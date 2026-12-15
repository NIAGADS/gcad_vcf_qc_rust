# VCF QC Analysis Tool

A high-performance Rust tool for quality control analysis of VCF.gz and SAV files with configurable genotype filtering thresholds.

## Changes

For a detailed history of changes, see [CHANGELOG.md](CHANGELOG.md).

## Features

- **Multiple Input Formats**: Support for VCF.gz and SAV (Savvy) file formats
- **Flash Reader Mode**: Experimental high-speed VCF parsing with ISA-L and SIMD optimizations
- **Configurable Quality Thresholds**: Apply customizable DP (depth) and GQ (genotype quality) filters
- **Comprehensive Statistics**: Generate detailed per-variant QC metrics
- **Genotype Classification**: Count passing/failing genotypes (RR, RA, AA) with proper handling of compound heterozygotes
- **Variant Type Detection**: Classify variants as SNV, Insertion, Deletion, MULTI_SNP, MULTI_INDEL (different lengths), or MULTI_MIX (SNVs + indels)
- **Enhanced Ti/Tv Analysis**: Examines each position in equal-length variants, properly handles multi-SNP variants and mixed Ti/Tv events
- **Allele Balance**: Calculate ABHet for heterozygous genotypes (per-allele for multiallelic sites)
- **Quality Metrics**: CallRate, AltAF, MeanDepth, and GLNexus pass/fail
- **Monomorphism Detection**: Identify monomorphic variants with relaxed rules for multiallelic sites
- **Recommended Drop**: Combined QC metrics to flag low-quality variants
- **Mendelian Error Checking**: Detect inheritance inconsistencies using pedigree information (optional FAM file)
- **chrX Hemizygosity Mode**: Sex-aware processing for X chromosome: males hemizygous, and diploid in the pseudoautosomal regions (`--par-aware`)
- **Filtered VCF Output**: Generate bgzip-compressed VCF with failed genotypes masked and recalculated INFO fields (AN, AC, AF)
- **Automatic Indexing**: Creates CSI index (.csi) for filtered VCF output during single-pass writing
- **Region-Based Analysis**: Efficiently analyze specific genomic regions using indexed VCF files (standard and flash readers)
- **Fast Region Queries**: Combine `--flash --region` for ultra-fast targeted analysis on 100GB+ files with index-based seeking
- **S3 Support**: Read VCF files directly from S3 URLs (s3://)
- **Per-Sample Statistics**: Generate detailed per-sample QC metrics with Ti/Tv ratios, Het/Hom ratios, singleton/doubleton counts, Mendelian errors, and indel call counts
- **Sample Filtering**: Optionally analyze only a subset of samples using a sample list file
- **Configurable Output**: Specify output directory for all generated files
- **Logging Support**: Write detailed logs to file with configurable log levels
- **Instrumentation Control**: Clean output by default, detailed timing breakdowns available with `--verbose` flag
- **High Performance**: Optimized for large cohorts (50k+ samples) with mimalloc allocator, libdeflate, and parallel compression
- **Flexible Configuration**: Command-line args or TOML config file

## Installation

### System Dependencies

First, install required system libraries:

**Ubuntu/Debian:**
```bash
sudo apt-get update
sudo apt-get install -y \
    build-essential \
    libclang-dev clang llvm-dev \
    zlib1g-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev libssl-dev \
    libzstd-dev \
    nasm
```

**Fedora/RHEL/CentOS:**
```bash
sudo dnf install -y \
    clang clang-devel llvm-devel \
    zlib-devel bzip2-devel xz-devel \
    libcurl-devel openssl-devel \
    libzstd-devel \
    nasm \
    glibc-static
```

**Required dependencies:**
- **clang/llvm**: Required for compiling rust-htslib bindings
- **zlib, bzip2, lzma**: Compression libraries for VCF/BCF handling
- **libcurl, openssl**: Required for S3 support
- **libzstd**: Required for SAV file format support (zstd compression)
- **nasm**: Required for ISA-L assembly (flash reader and indexed BGZF writer)
- **glibc-static** (Fedora/RHEL only): Required for static linking

### Build from Source

```bash
# Clone the repository with submodules
git clone --recurse-submodules https://github.com/NIAGADS/gcad_vcf_qc_rust.git
cd gcad_vcf_qc_rust

# If already cloned without submodules, initialize them:
git submodule update --init --recursive

# Build in release mode (optimized)
cargo build --release

# Binary will be available at:
# ./target/release/gcad_vcf_qc_rust
```

## Usage

### Basic Usage

```bash
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz
```

This will generate (all files in the current directory by default):
- `summary.snv.tsv` - QC statistics with default thresholds (DP≥10, GQ≥20)
- `summary.by-sample.tsv` - Per-sample statistics including genotype counts, singleton/doubleton counts, Ti/Tv ratios, and Het/Hom ratios
- `input_masked.vcf.gz` - Filtered VCF with failed genotypes masked as `./.` and recalculated INFO/AN, INFO/AC, INFO/AF
- `input_masked.vcf.gz.csi` - CSI index for the filtered VCF
- When using `--fam-file`: Also generates `mendelian_errors.tsv` with detailed per-family error reports
- When using `--make-compact`: Also generates `input_masked_compact.vcf.gz` (GT-only, ~60% smaller) and its index

### Using S3 URLs

The tool supports reading VCF files directly from S3:

```bash
./target/release/gcad_vcf_qc_rust --vcf s3://my-bucket/path/to/input.vcf.gz
```

**Requirements**:
- VCF must be bgzip-compressed and indexed (`.tbi` or `.csi` in same location)
- AWS credentials configured (via environment variables or `~/.aws/credentials`)

### Using SAV Files

The tool natively supports SAV (Savvy) format files:

```bash
./target/release/gcad_vcf_qc_rust --sav input.sav
```

**Notes**:
- SAV files are a binary format optimized for large cohorts
- All QC features work with SAV files including pedigree/Mendelian checking
- VCF output is not supported when reading SAV files (TSV statistics only)
- Use `--vcf` or `--sav`, not both

### Flash Reader Mode (Experimental)

For faster VCF parsing, use the experimental Flash reader:

```bash
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --flash
```

**Features**:
- Uses ISA-L for faster BGZF decompression
- SIMD-optimized parsing for improved throughput
- BGZF decompression runs in a background thread, so reading overlaps with parsing and QC
- Region queries (`--region`) seek to the region's first record through the `.tbi`/`.csi` index

**`--parallel-io`** (v0.5.0): no longer needed. Up to v0.4.2 it selected the background-thread
reader, and `--flash` alone read in the main thread. `--flash` now always uses the background
reader, which was 9% faster than the single-thread one on a CPU-bound host (see
[Splitting a chromosome across parallel jobs](#splitting-a-chromosome-across-parallel-jobs)). The
flag is still accepted with `--flash`, so existing commands keep working; it only logs a warning,
and will be removed in a later release.

**`--parse-threads N`** (default 1): parse the records on N threads instead of the main thread.
Records keep their file order, so the outputs are the same for any N. It speeds up a single run on
a host with idle cores. One split job of a large masked chr22 export with companions ("the
benchmark job" below) on an otherwise idle 40-core host, one run at a time:

| `--parse-threads` | Wall | CPU (user) | Peak RSS |
|---|---|---|---|
| 1 | 983 s | 1,411 s | 4.1 GB |
| 4 | 389 s | 1,597 s | 2.6 GB |
| 8 | 388 s | 1,785 s | 3.8 GB |
| 16 | 401 s | 1,864 s | 5.1 GB |

`summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` were byte-identical in all four
runs (and to v0.5.3), and `mendelian_errors` had the same rows. The peak RSS column is for v0.6.1
and earlier: from v0.6.2 the same job peaks at 1.3 GB with 1 thread and 1.1 GB with 4 (16-vCPU host). Use 4: from about 4 threads on, the
thread that decompresses the VCF is the limit (it was busy for about 350 s of each run), so more
threads only add CPU and memory. Leave the default in split runs, whose jobs already fill the host's
cores. With N > 1 the "VCF Reading" line of the timing summary is the time the main thread waited
for parsed records, and the reader's "Parse Variant" time is summed over the threads.

**Example with region query**:

```bash
# Efficient region analysis (seeks to the region, doesn't read from the beginning)
./target/release/gcad_vcf_qc_rust \
    --vcf large_cohort.vcf.gz \
    --flash \
    --region chr9:131969000-131970000
```

**Limitations**:
- The output VCF is written (use `--no-output-vcf` to skip it), but the flash writer keeps only
  the recalculated `AN`/`AC`/`AF` in INFO, so other INFO fields of the input are dropped; FORMAT is
  kept as in the input unless `--sample-list` is used (then only `GT:DP:GQ` is written)
- Experimental feature, may have edge cases

### Masked varoco exports (`--enable-qc`)

`varoco-export --enable-qc` writes a VCF in which genotypes failing varoco's DP/GQ thresholds are
already masked to `./.`, plus companion `qc.parquet` files that record every masked cell. Reading
such a VCF as-is would lose the QC-failure information (masked cells would look like ordinary
no-calls), so this tool restores it from the companions and then runs its normal QC. The result
matches a run on the unmasked export of the same data.

- **Detection**: automatic, from the `##varoco_exportQC=min_dp=<D>,min_gq=<G>` header line. Nothing
  changes for VCFs without that line.
- **Companions**: found next to the VCF as `<vcf>.qc.parquet`, or as a contiguous run
  `<vcf>.shard_0.qc.parquet`, `<vcf>.shard_1.qc.parquet`, ... (read in numeric order). A gap in the
  shard numbers, an empty file, or no companion at all is an error. Use `--qc-parquet <file>`
  (repeatable, in VCF order) when the companions live elsewhere or are named differently.
- **One chromosome**: the companions cover one chromosome and their rows are matched to records by
  position and ALT, not by chromosome, so every VCF record must be on the companions' chromosome; a
  record on another chromosome stops the run with an error.
- **Sample mapping**: companion rows carry the varoco `sample_idx`, not a sample name. By default
  the mapping to VCF columns is inferred from the distinct `sample_idx` values in the companions.
  That cannot see samples that are never masked (for example on chrY, where some samples have no
  masked cell at all), so pass `--sample-map <sample_map.parquet>` (`sample_idx`, `sample_name`) in
  that case.
- **Flash readers only**: restoring needs the `RNC` FORMAT field, which only the flash readers
  parse. Use `--flash` (optionally with `--region`). The standard htslib reader,
  including `s3://` URLs, stops with an error on a masked export; run it with `--flash` on a local or
  mounted path instead. A SAV file converted from a masked export (`--sav`) is rejected the same way.
- **Thresholds**: `--min-dp` / `--min-gq` lower than the values varoco masked with is an error
  (the VCF cannot support a looser filter); higher values are allowed. `--qc-parquet` or
  `--sample-map` with a VCF that is not a masked export is also an error.
- **Output VCF**: unchanged behavior, so the VCF this tool writes has the same genotypes as the
  input. Pass `--no-output-vcf` for QC runs.
- **Unexplained cells**: a `./.` cell with empty `RNC` on both haplotypes and no companion row is
  counted as Missing and written to `qc_parquet_unexplained.tsv` in the output directory
  (`qc_parquet_unexplained.<region>.tsv` with `--region`; header only on a clean run), and the run
  logs a warning with the count and the file path at the end. It means either a genuine no-call with
  an empty `RNC` (never seen in real data) or a lost companion row, so the run stops with an error
  in three cases: (1) an unexplained cell at a position after the last companion row (the companions
  end at `<chrom>:<last_pos>`, so the last shard(s) are probably missing; this also catches a
  missing last shard when only a few samples are parsed), (2) unexplained cells at 100
  consecutive VCF sites inside the companions' span, and (3) any unexplained cell when every
  companion file has no rows. All three errors name the TSV file.

Example:

```bash
gcad_vcf_qc_rust --flash --no-output-vcf \
  --vcf /path/to/varoco-output/export/chr22/chr22.vcf.gz \
  -o /local/out/chr22
```

For a whole chromosome this takes many hours in one process; see
[Splitting a chromosome across parallel jobs](#splitting-a-chromosome-across-parallel-jobs) to run it
as parallel jobs.

### Splitting a chromosome across parallel jobs

A single `--flash` run keeps only about 1.6 vCPUs busy (about 1.3 per job when ten
jobs share a host; `--parse-threads 4` makes one run use about 4, see
[Flash Reader Mode](#flash-reader-mode-experimental)), so a large chromosome of a masked export takes many hours (an
estimated 12 h for chr22 of a large cohort). A split run cuts the chromosome
into one `--region` job per companion shard, runs the jobs in parallel on one host, and merges their
outputs into the files a single run over the same span would write. Use it on the masked varoco
exports described in [Masked varoco exports](#masked-varoco-exports---enable-qc) above; it does not
apply to other VCFs.

Run it inside `tmux` (a full chromosome takes hours). Example for chr22, with the export and the varoco store on an S3 mount:

```bash
M=/path/to/varoco-output
scripts/run_split.sh --bin /path/to/gcad_vcf_qc_rust \
  --vcf $M/export/chr22/chr22.vcf.gz \
  --sample-map $M/store/chr22/sample_map.parquet \
  -o $HOME/varoco-qc/chr22 -j 10 -- --fam-file /path/to/pedigree.fam
```

- **What it does**: `split-plan` reads the VCF header and the companion footers and writes
  `plan.tsv`, one job per non-empty companion shard, together tiling the contig with no gap or
  overlap. Each job runs this tool with `--region <job span>`, only the companion files that
  intersect its span (plus the next shard, so its "after the last companion row" check matches the
  whole export), `--sample-map`, the reader flags and `--no-output-vcf`. When all jobs are done,
  `merge` rebuilds the single-run files. The merged `summary.snv`, `summary.by-sample`,
  `qc_parquet_unexplained` and `mendelian_errors` files are byte-identical to a single run over the same span
  (up to v0.6.0 `mendelian_errors` had the same rows, but the order within a site varied between runs).
- **Options**: `-j` is the number of concurrent jobs (default 10; more than the number of jobs is
  fine). `--reader pio` (default) and `--reader flash` both run the jobs with `--flash` from v0.5.0 (both are
  still accepted; with an older binary `pio` adds `--parallel-io` and `flash` gets its single-thread reader).
  `--region chr:s-e` splits only that span instead of the whole contig; it must be canonical
  (positive decimal integers, no leading zeros or sign), otherwise the runner stops before planning.
  Everything after `--` is passed to every job (for example `--fam-file`, `--par-aware`, `--min-dp 15`);
  `--region`, `-o`, `--qc-parquet`, `--vcf`, `--sav` and `--sample-map` are rejected there because the
  runner sets them. A file may be passed as a separate argument (`--fam-file F`), as `--fam-file=F`
  or attached to a short option (`-cF`): in each spelling the file is content-fingerprinted (see
  Run fingerprint).
- **`--sample-map` is required**: one shard is not guaranteed to hold every sample (chrY does not),
  so the runner always passes the store's `sample_map.parquet` to every job.
- **Summaries only**: jobs always run with `--no-output-vcf`, so a split run writes the TSV
  summaries and no VCF. Splitting works on masked varoco exports only, and one chromosome is run on
  one host (the QC team assigns chromosomes to hosts).
- **Limits**: `-o` must be on a local POSIX filesystem (the lock uses `flock` and the merge renames
  files; the S3 mount supports neither). The run stops after 100 consecutive VCF records with an
  unexplained cell (a missing or truncated shard); in a split run this count restarts in every job,
  so 60 such sites at the end of one job and 40 at the start of the next do not stop the run, where
  a single run would stop. Missing shards are still caught when the plan is made and in the
  preflight.
- **Resume**: if jobs fail or the run is interrupted (Ctrl-C, closed session), run the same command
  again. Jobs with a `parts/<job>/job.ok` are skipped, the others are retried, and nothing is merged
  until every job has succeeded. A failed job is listed with its exit code and the last lines of its
  `stdout.txt`; the other jobs are never stopped for it.
- **Run fingerprint**: the first invocation records its settings in `<out>/run.conf`: binary path,
  version and sha256, reader, sample map path and sha256, the extra arguments, the sha256 of every
  extra argument that is a file (such as the FAM file; also in the `--opt=F` and `-cF` spellings),
  and the size and modification time of the VCF, its index and every companion in the plan. The
  fingerprint is computed again after the last job and before the merge; if it changed while the
  jobs ran (for example the FAM file was re-exported), the runner prints the differing lines and
  exits with "inputs changed while the jobs ran; nothing merged", so use a new `-o`. A later invocation on the same `-o` must produce
  the identical `run.conf`; otherwise it stops with a diff before running or merging anything, and
  you use a new `-o`. Each `job.ok` records the sha256 of `run.conf` (also in `run.conf.sha256`),
  and `merge` refuses parts from different fingerprints. Editing the FAM file or replacing a
  companion in place is therefore caught, never merged silently.
- **Lock**: the runner holds `<out>/.lock` for the whole run. A second `run_split.sh` on the same
  `-o`, or a re-run while jobs orphaned by a killed runner are still alive, is refused. A
  companion listed in the plan that is missing at startup is an error before any job runs.
- **Outputs** in `<out>`:
  - the merged files, named as a single run over the span: `summary.snv.tsv`,
    `summary.by-sample.tsv`, `qc_parquet_unexplained.tsv`, and `mendelian_errors.tsv` with
    `--fam-file` (with `--region`, the span suffix is added, e.g. `summary.snv.chr22_33292289_34111834.tsv`)
  - `plan.tsv` (the job list, with `#vcf`, `#span`, `#whole_contig` comment lines), `run.conf` and
    `run.conf.sha256`
  - `parts/<job>/`: each job's own outputs, `run.log`, `stdout.txt` and `job.ok` (kept after the merge)
  - `split_summary.txt` (jobs, skipped jobs, concurrency, reader, wall time, sum of job wall times,
    bytes covered and `vcf_bytes_per_second`, the read rate in VCF bytes per second (excludes
    companion files), for a whole-contig run) and `host_stats.log` (`vmstat -t 60` for the whole run)
- **Choosing `-j`**: measured with v0.3.0 on a large masked chr22 export, on a 16-vCPU host (8
  physical cores with SMT, 61 GB) reading the export through an S3 mount, before the startup-skip fix
  described below:
  - **Memory**: a `pio` job peaked at about 0.9 GB RSS and a `flash` job at about 0.6 GB; ten `pio`
    jobs used 14.2 GB of the host. From v0.5.0 to v0.6.1 jobs needed about three times as much: the
    reader's reused line buffers grew to the longest line of the run (4.1 GB for the benchmark job).
    From v0.6.2 the benchmark job peaks at 1.3 GB (1.1 GB with `--parse-threads 4`).
  - **CPU is the limit, not the mount**: a lone job keeps about 1.6 vCPUs busy, and about 1.3 each at
    `-j 10` (82% of the host, 0% iowait). Ten jobs give about 4 times one job's steady speed; the
    whole chromosome with `-j 10` took about 3.5 times less than the estimate for one process.
  - **Above about 10 jobs the host is CPU-bound**: 12 or 16 jobs were no faster than 10.
    `-j 10` is a good default for a 16-vCPU host; raise it only on hosts with more cores.
  - **Job wall times**: every job has about the same number of sites. Up to v0.4.0 a job started at the
    index's first chunk for its region. With a `.csi` written by varoco-export (noodles), that chunk
    can lie far before the region, so some jobs read tens of GB before their first record and took
    3 times as long as others. From v0.4.1 a job jumps over the gaps between the index chunks to the
    region's first record, and the slowest jobs took as long as the rest, with identical outputs.
  - **Later speed-ups** (the benchmark job, identical outputs): sample parsing (v0.4.2) took 20% less
    time and 15% less CPU; from v0.5.0 the background reader, with the line copies cut to one, was 9%
    faster than the single-thread reader at `-j 16` and is the only `--flash` reader; restoring the
    masked cells (v0.5.1) took about half as long, 3-5% of the whole job, and with `--no-output-vcf`
    the reader no longer copies each record's samples for VCF output.
- **Without the runner**: `gcad_vcf_qc_rust split-plan --vcf <vcf> [--region chr:s-e] [-o plan.tsv]`
  writes the plan, and `gcad_vcf_qc_rust merge --plan <plan.tsv> --parts <dir> -o <out>` merges job
  outputs from `<dir>/<job>/`: each part dir is named by the plan's job label (`000`, `001`, ...) and
  needs a `job.ok` with `wall_seconds=<int>` and `run_conf_sha256=<64 hex>` lines, so `merge` is meant for
  parts produced by the runner. `merge` checks that every job finished (`job.ok`), that the headers,
  sample sets and sexes agree, that every row lies inside its job's region and that the regions tile
  the span, and writes nothing on error.

### chrX Hemizygosity Mode

Enable sex-aware processing for X chromosome analysis:

```bash
./target/release/gcad_vcf_qc_rust \
    --vcf chrX.vcf.gz \
    --fam-file pedigree.fam \
    --par-aware
```

**Behavior on chrX outside the pseudoautosomal regions**:
- Requires a FAM file with sex (0=male, 1=female; column 6, or the `sex` column of a file with a header row; see FAM File Format below)
- Samples missing from the FAM file are treated as female (diploid)
- Male heterozygous genotypes are flagged as invalid: counted in MaleHet and FailRA, set to missing in the output VCF and left out of allele frequencies
- The genotype count columns are written as `male;female`, for example `PassRR=50;70`
- Father-son pairs are left out of the Mendelian checks, as a son gets no X from his father

**In the pseudoautosomal regions** (PAR1 chrX:10,001-2,781,479 and PAR2 chrX:155,701,383-156,030,895, by POS) a male has two copies of the sequence, one on X and one on Y. Records there are counted exactly like autosomal ones: male hets are valid, males contribute two alleles, father-son pairs are checked, and the count columns are plain numbers (`PassRR=120`), so a script reading chrX rows has to accept both forms.

- The coordinates are GRCh38's. If the VCF header gives chrX another length than 156,040,895 the run stops; if it gives none, the run logs a warning at the first chrX record and assumes GRCh38.
- The flag has no effect on other chromosomes, so the same command can be used for all of them. chrY and chrM are counted as diploid.

`--chrx` is the older form of this mode: males are hemizygous on **all** of chrX, so real male hets in the PARs are counted as errors and many PAR variants get `RecommendedDrop=1`. Use `--par-aware` instead; `--chrx` logs a warning. With both flags, `--par-aware` applies.

### Sample Filtering

Analyze only specific samples using a sample list file:

```bash
# Create sample list (one sample name per line)
cat > samples.txt << EOF
SAMPLE001
SAMPLE002
SAMPLE003
EOF

# Run with sample filtering
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --sample-list samples.txt
```

Only genotypes for samples in the list will be analyzed, significantly improving performance for large cohorts.

With `--fam-file`, a parent who is not on the list is treated as absent: a child with one listed parent is checked against that parent only, and a child with none is not checked.

### Mendelian Error Checking

Enable Mendelian error checking by providing a FAM format pedigree file:

```bash
# Create FAM file (tab-delimited: SampID FAMILY_ID ? FATHER MOTHER Sex)
cat > pedigree.fam << EOF
CHILD001	FAM1	0	FATHER001	MOTHER001	0
FATHER001	FAM1	0	0	0	0
MOTHER001	FAM1	0	0	0	1
CHILD002	FAM2	0	FATHER002	MOTHER002	1
FATHER002	FAM2	0	0	0	0
MOTHER002	FAM2	0	0	0	1
EOF

# Run with Mendelian error checking
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --fam-file pedigree.fam
```

This will generate:
- Per-variant Mendelian statistics in `summary.snv.tsv` (Mend_Incon, Mend_pairs, propMI columns)
- Per-sample Mendelian statistics in `summary.by-sample.tsv` (1P_MI, 2P_MI, MI_pairs columns)
- Detailed error report in `mendelian_errors.tsv` with per-family inheritance violations

A pedigree file with a header row works too; columns are found by name, in any order:

```bash
printf 'SampleID\tADSP_FamID\tfather\tmother\tsex\n' > pedigree_header.fam
printf 'CHILD001\tFAM1\tFATHER001\tMOTHER001\t0\n' >> pedigree_header.fam
printf 'FATHER001\tFAM1\t0\t0\t0\n' >> pedigree_header.fam
printf 'MOTHER001\tFAM1\t0\t0\t1\n' >> pedigree_header.fam
```

**FAM File Format**: tab-separated text (UTF-8), optionally gzip-compressed. The file is read in one of two layouts, chosen by its first line.

- **With a header row**: the first line has at least two different names out of `SampleID`, `sex`, `father`, `mother`, `ADSP_FamID`, `FamID`, `FID`, `family_id` (a first line with only one of them, such as a `Father` value in an extra role column, is read as data). Columns are found by name (case-insensitive; surrounding whitespace, a BOM and surrounding double quotes ignored), in any order, and other columns are ignored (they may hold any bytes; the five used columns must be UTF-8):
  - `SampleID`
  - family: the first present of `ADSP_FamID`, `FamID`, `FID`, `family_id` (only reported in `mendelian_errors.tsv`)
  - `father`, `mother`: parent sample IDs, `0` for none
  - `sex`
  - all five are required; a missing one is an error, so a header that has some of these names but not, say, `SampleID` or `sex` (for example `Gender` or `IID`) is reported, not read as data
- **Without a header row**: no header line, same number of columns on every row, at least 6. Only the first 6 columns are read: SampleID, family, [ignored], father, mother, sex; further columns are ignored. A row with fewer than 6 columns is skipped with a warning.
- Use `0` for missing parents (founders)
- Sex: 0=male, 1=female (**not** PLINK's 1=male, 2=female coding); surrounding spaces are trimmed. For a sample in the VCF any other value is an error. Rows of samples not in the VCF are ignored, whatever their sex value
- Sample IDs are matched exactly against the VCF header (in a header file, after trimming surrounding whitespace)
- CRLF and CR line endings and a UTF-8 BOM are accepted; gzip-compressed files (`ped.fam.gz`) are accepted
- Samples missing from the FAM file are treated as female (diploid) and reported as Sex `1` in `summary.by-sample.tsv`
- The run reads the file once, into memory, at the start (so a pipe or process substitution such as `<(zcat ped.gz)` works; a file over 1 GiB, before or after gzip decompression, is an error, which stops a mistaken `--fam-file` such as a VCF early) and logs one line, for example `Pedigree pedigree_header.fam: header layout (columns SampleID, ADSP_FamID, father, mother, sex), 3 rows, 3 samples in the VCF (2 male, 1 female), 1 children with parents in the VCF`. This line is logged at info level: it shows on the console with `--verbose`, or in `<output_dir>/run.log` with `--log-info` (or in `FILE` with `--log FILE=info`).
- The run stops with a message, before any output is written, when:
  - a VCF sample's sex is not `0` or `1` (the message lists the first lines)
  - a VCF sample is listed twice with different values
  - none of the pedigree's samples is in the VCF (check that the `SampleID` column matches the VCF sample names)
  - a header file lacks one of the five columns (including a first line with known names but no `SampleID` or `sex`), or repeats one
  - a used column holds bytes that are not UTF-8 (the message names the line and column)
  - a row of a header file has fewer fields than needed (the message gives the line number)
  - the file is an `.xlsx` (zip), `.xls` (Excel 97-2003) or UTF-16 file (export the sheet as tab-separated UTF-8 text)
  - no rows could be read (a file that is not tab-separated, or has fewer than 6 columns and no header row)

### Region-Based Analysis

Analyze a specific genomic region (requires indexed VCF):

```bash
# First, ensure your VCF is indexed (if not already)
tabix -p vcf input.vcf.gz

# Analyze a specific region
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --region chr9:131969269-131970340
```

**Region Format**: `chr:start-end` (1-based coordinates)
- Example: `chr9:131969269-131970340`
- Example: `1:1000000-2000000`

**Requirements**:
- VCF must be bgzip-compressed (`.vcf.gz`)
- Index file must exist adjacent to VCF (`.tbi` or `.csi`)
- Chromosome name must match exactly as in VCF header

### With Custom Thresholds and Output Directory

```bash
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --output-dir /path/to/output \
    --min-dp 15 \
    --min-gq 30 \
    --high-dp 600 \
    --callrate-threshold 0.95 \
    --max-missing-rate 0.15
```

All output files will be written to the specified directory.

### Using a Config File

Create a `config.toml` file:

```toml
min_dp = 15
min_gq = 30
high_dp = 600
max_missing_rate = 0.05
```

Run with config:

```bash
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --config config.toml
```

**Note**: Command-line arguments override config file values.

### Logging to File

Enable detailed logging to a file:

```bash
# Auto-create run.log in output directory with info level
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --output-dir results \
    --log-info

# Auto-create run.log with debug level
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --output-dir results \
    --log-debug

# Log to custom file path with default level (info)
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --log output.log

# Log to custom file with specific level
./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --log output.log=debug

# Combine with RUST_LOG for both file and console
RUST_LOG=info ./target/release/gcad_vcf_qc_rust \
    --vcf input.vcf.gz \
    --log output.log=debug
```

**Auto log flags**: `--log-error`, `--log-warn`, `--log-info`, `--log-debug`, `--log-trace`
- Creates `run.log` in the output directory with the specified level
- Simpler alternative to `--log path/to/file=level`

**Log levels**: `error`, `warn`, `info` (default), `debug`, `trace`

### Verbose Output (Instrumentation Details)

Control instrumentation and timing output:

```bash
# Default: Suppress instrumentation output (clean console)
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --flash

# With --verbose: Show detailed timing breakdowns
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --flash --verbose
```

**Output without `--verbose`**:
- Minimal console output (only errors, warnings, and final summary)
- Log level set to WARN (hides INFO messages)
- Cleaner, less cluttered output

**Output with `--verbose`**:
- Shows detailed timing breakdowns for:
  - BGZF decompression and I/O
  - VCF parsing
  - QC computation
  - VCF writing and compression
  - Index building
  - Per-variant processing
- Log level set to INFO
- Useful for performance profiling and debugging

**Note**: The `--verbose` flag works independently of `--log`. You can combine them:

```bash
# Verbose output to both console and log file
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --flash --verbose --log output.log=debug
```

### Command-Line Options

| Option | Short | Default | Description |
|--------|-------|---------|-------------|
| `--vcf` | `-v` | | Input VCF.gz file path (local or S3 URL) - use --vcf or --sav, not both |
| `--sav` | | | Input SAV file path - use --vcf or --sav, not both |
| `--output-dir` | `-o` | `.` | Output directory for all generated files |
| `--min-dp` | | `10` | Minimum depth threshold |
| `--min-gq` | | `20` | Minimum genotype quality threshold |
| `--high-dp` | | `500` | High depth threshold for flagging |
| `--max-missing-rate` | | `0.2` | Maximum missing rate threshold (for CallBad and RecommendedDrop) |
| `--config` | `-c` | | Optional TOML config file |
| `--no-output-vcf` | | `false` | Disable VCF.gz output generation (TSV only) |
| `--make-compact` | | `false` | Generate both full and compact (GT-only) VCF outputs in parallel |
| `--region` | | | Region to analyze (format: chr:start-end, requires index) |
| `--compression-threads` | | `0` | Number of compression threads (0=auto-detect, 1=disable parallel) |
| `--log` | | | Log output to file with optional level (format: file or file=level) |
| `--log-info` | | `false` | Create run.log in output directory at info level |
| `--log-debug` | | `false` | Create run.log in output directory at debug level |
| `--log-warn` | | `false` | Create run.log in output directory at warn level |
| `--log-error` | | `false` | Create run.log in output directory at error level |
| `--log-trace` | | `false` | Create run.log in output directory at trace level |
| `--sample-list` | | | Sample list file (one sample name per line) |
| `--fam-file` | | | Pedigree file (tab-separated) for Mendelian error checking. With a header row, columns are found by name (SampleID, ADSP_FamID/FamID/FID/family_id, father, mother, sex); without one: SampleID col 1, family col 2, father col 4, mother col 5, sex col 6. Sex: 0=male, 1=female (see FAM File Format) |
| `--par-aware` | | `false` | chrX hemizygosity mode with males diploid in PAR1 and PAR2 (GRCh38); requires `--fam-file`. See [chrX Hemizygosity Mode](#chrx-hemizygosity-mode) |
| `--chrx` | | `false` | chrX hemizygosity mode on all of chrX, also in the PARs, where it miscounts males; use `--par-aware` |
| `--flash` | | `false` | Use the high-speed VCF parser; decompression runs in a background thread (output VCF keeps only recalculated AN/AC/AF in INFO; `--no-output-vcf` to skip it) |
| `--parallel-io` | | `false` | No longer needed (v0.5.0): `--flash` always reads in a background thread. Accepted with --flash for existing commands; logs a warning; to be removed |
| `--parse-threads` | | `1` | Parse records on N threads (requires --flash); outputs are the same for any N. 4 speeds up a single run on a host with idle cores (benchmark job: 389 s instead of 983 s); leave 1 in split runs. See [Flash Reader Mode](#flash-reader-mode-experimental) |
| `--qc-parquet` | | | Companion `qc.parquet` file of a varoco-masked export (repeatable, in VCF order; requires --flash). Default: discovered next to the VCF |
| `--sample-map` | | | Parquet file mapping `sample_idx` to sample name for a varoco-masked export (requires --flash). Default: inferred from the companions |
| `--verbose` | | `false` | Enable verbose output with detailed timing and instrumentation metrics |

### Console Logging

Set the `RUST_LOG` environment variable for console output:

```bash
# Info level (recommended)
RUST_LOG=info ./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz

# Debug level (verbose)
RUST_LOG=debug ./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz
```

## Output Formats

### TSV Output (summary.snv.tsv)

The tool generates a tab-separated file with the following columns:

| Column | Description |
|--------|-------------|
| **CHR** | Chromosome |
| **POS** | Position (1-based) |
| **PassRR** | **Per-allele** count of passing reference homozygotes (0/0), comma-separated |
| **PassRA** | **Per-allele** count of passing heterozygotes (0/1, 0/2, etc.), comma-separated |
| **PassAA** | **Per-allele** count of passing alternate homozygotes (1/1, 2/2, etc.), comma-separated |
| **FailRR** | **Per-allele** count of failing reference homozygotes, comma-separated |
| **FailRA** | **Per-allele** count of failing heterozygotes, comma-separated |
| **FailAA** | **Per-allele** count of failing alternate homozygotes, comma-separated |
| **Missing** | Count of missing genotypes (./.) |
| **GT_Failed** | Total genotypes failing DP/GQ thresholds |
| **rsID** | Variant ID from VCF |
| **RefAllele** | Reference allele |
| **AltAllele** | Alternate allele(s), comma-separated if multiallelic |
| **VTYPE** | Variant type: SNV, Insertion, Deletion, MULTI_SNP, MULTI_INDEL (indels of different lengths), MULTI_MIX (SNVs + indels) |
| **MultiAllele** | 1 if multiallelic, 0 otherwise |
| **QUAL** | Quality score from VCF |
| **GLNexusPass** | 1 if QUAL ≥ 100, 0 otherwise |
| **Mono** | 1 if monomorphic, 0 otherwise |
| **CallRate** | 1 - (Missing + GT_Failed) / (Missing + GT_Failed + PassRR + PassRA + PassAA) |
| **AltAF** | Per-allele alternate allele frequency (AC/AN from passing genotypes), comma-separated for multiallelic |
| **MeanDepth** | Mean depth across passing genotypes |
| **HiDepth** | 1 if MeanDepth > high_dp threshold, 0 otherwise |
| **ABHet** | Per-allele pooled allele balance for 0/X hets: sum(ALT)/sum(REF+ALT), comma-separated for multiallelic; '.' if no data |
| **CallBad** | 1 if CallRate < (1 - max_missing_rate), 0 otherwise |
| **RecommendedDrop** | 1 if variant should be dropped based on QC metrics, 0 otherwise |
| **Mend_Incon** | Count of Mendelian inconsistencies at this variant (requires --fam-file) |
| **Mend_pairs** | Number of informative parent-offspring pairs evaluated (requires --fam-file) |
| **propMI** | Proportion of Mendelian inconsistencies: Mend_Incon / Mend_pairs (requires --fam-file) |

### Per-Sample TSV Output (summary.by-sample.tsv)

The tool also generates a per-sample statistics file with comprehensive QC metrics separated by variant type (biallelic vs multiallelic):

| Column | Description |
|--------|-------------|
| **SampleID** | Sample identifier from VCF |
| **total_nRR_Bi** | Count of reference homozygotes (0/0) for biallelic variants |
| **total_nRA_Bi** | Count of heterozygotes (0/1) for biallelic variants |
| **total_nAA_Bi** | Count of alternate homozygotes (1/1) for biallelic variants |
| **Missing_Bi** | Count of originally missing genotypes for biallelic variants |
| **Set_Missing_Bi** | Count of genotypes set to missing due to QC threshold failures (DP/GQ) for biallelic variants |
| **IndDepthSum_Bi** | Sum of depth values for biallelic variants |
| **IndMeanDepth_Bi** | Mean depth for biallelic variants |
| **Singleton_Bi** | Count of singleton variants (AltAC=1) for biallelic variants |
| **Private_Doubleton_Bi** | Count of private doubletons (sample is 1/1, AltAC=2) for biallelic variants |
| **Doubleton_Bi** | Count of doubleton variants (AltAC=2) for biallelic variants |
| **HetHom_Bi** | Het/Hom ratio for biallelic variants |
| **Ti_Bi** | Count of transitions for biallelic variants (examines each position in equal-length alleles) |
| **Tv_Bi** | Count of transversions for biallelic variants (examines each position in equal-length alleles) |
| **TiTvRatio_Bi** | Ti/Tv ratio for biallelic variants |
| **total_nRR_Multi** | Count of reference homozygotes for multiallelic variants |
| **total_nRA_Multi** | Count of heterozygotes for multiallelic variants |
| **total_nAA_Multi** | Count of alternate homozygotes for multiallelic variants |
| **Missing_Multi** | Count of originally missing genotypes for multiallelic variants |
| **Set_Missing_Multi** | Count of genotypes set to missing due to QC threshold failures (DP/GQ) for multiallelic variants |
| **IndDepthSum_Multi** | Sum of depth values for multiallelic variants |
| **IndMeanDepth_Multi** | Mean depth for multiallelic variants |
| **Singleton_Multi** | Count of singleton variants for multiallelic variants |
| **Private_Doubleton_Multi** | Count of private doubletons for multiallelic variants |
| **Doubleton_Multi** | Count of doubleton variants for multiallelic variants |
| **HetHom_Multi** | Het/Hom ratio for multiallelic variants |
| **Ti_Multi** | Count of transitions for multiallelic variants (examines each position in equal-length alleles) |
| **Tv_Multi** | Count of transversions for multiallelic variants (examines each position in equal-length alleles) |
| **TiTvRatio_Multi** | Ti/Tv ratio for multiallelic variants |
| **1P_MI** | Count of Mendelian inconsistencies in 1-parent (duo) relationships (requires --fam-file) |
| **2P_MI** | Count of Mendelian inconsistencies in 2-parent (trio) relationships (requires --fam-file) |
| **MI_pairs** | Total number of informative parent-offspring pairs for this sample (requires --fam-file) |
| **Non_Missing_Indels_Bi** | Count of passing, non-reference genotypes for biallelic indels |
| **Non_Missing_Indels_Multi** | Count of passing genotypes at multiallelic variants containing indels (MULTI_INDEL or MULTI_MIX) |

### Per-Allele Genotype Counting

All genotype counts (PassRR, PassRA, PassAA, FailRR, FailRA, FailAA) are **per-allele** and comma-separated.

For **biallelic variants** (one alternate allele):
- Single count for each category (e.g., `PassRR=1234`)

For **multiallelic variants** (multiple alternate alleles):
- One count per alternate allele, comma-separated (e.g., `PassRA=45,12`)

**Counting logic**:
- **RR (0/0)**: Reference homozygotes are counted for **all** alleles (same count repeated)
  - Example for biallelic: `PassRR=100` means 100 samples are 0/0
  - Example for triallelic: `PassRR=100,100` means 100 samples are 0/0 (counted for both alt alleles)

- **RA (0/X)**: Heterozygotes counted **only for the specific allele** involved
  - Example: `PassRA=45,12` means 45 samples are 0/1 and 12 samples are 0/2

- **AA (X/X)**: Alternate homozygotes counted **only for the specific allele**
  - Example: `PassAA=30,5` means 30 samples are 1/1 and 5 samples are 2/2

### AltAF Calculation Details

AltAF (Alternate Allele Frequency) is calculated per-allele as AC/AN using only QC-passing genotypes.

**Formula**: `AltAF = AC / AN` where:
- AC = alternate allele count (number of alt alleles in passing genotypes)
- AN = total allele count (total alleles in passing genotypes, same for all alts)

For **biallelic variants**:
- Single value representing the frequency of the alternate allele

For **multiallelic variants**:
- Calculated **per-allele**, comma-separated (e.g., `0.006245,0.00023,0,0.000009`)
- Each alt allele has its own frequency: AC1/AN, AC2/AN, etc.
- Order matches the AltAllele column order

For **chrX variants** (with `--par-aware`, outside the PARs, or `--chrx`):
- Males contribute 1 allele (hemizygous), females contribute 2 alleles (diploid)
- AN is adjusted accordingly: `AN = (male_count × 1) + (female_count × 2)`

### ABHet Calculation Details

ABHet (Allele Balance for Heterozygotes) measures the proportion of alternate allele reads among heterozygous samples using a **pooled ratio**. An expected value of 0.5 indicates perfect allelic balance.

**Formula**: `ABHet = sum(ALT_AD) / sum(REF_AD + ALT_AD)` across all QC-passing 0/X het samples

The pooled ratio weights each read equally, giving more influence to higher-coverage samples (which provide more confident measurements).

For **biallelic variants**:
- Sums ALT_AD and total depth across all 0/1 heterozygous samples
- Returns single pooled ratio value

For **multiallelic variants**:
- Calculated **per-allele**, comma-separated (e.g., `0.5059,0.5122`)
- Each alt allele's ABHet is computed from only its 0/X heterozygotes
  - Alt1 ABHet: pooled from 0/1 het samples only
  - Alt2 ABHet: pooled from 0/2 het samples only
- Compound heterozygotes (1/2, etc.) are NOT included in per-allele ABHet
- '.' indicates no 0/X het samples with valid AD data for that allele

### RecommendedDrop Logic

A variant is flagged (`RecommendedDrop=1`) if any of the following conditions are met:

1. **No Passing Genotypes**: All samples are missing or failed QC (zero passing genotypes)
2. **Low CallRate**: `CallRate < (1 - max_missing_rate)` (default: 0.8, from max_missing_rate=0.2)
3. **Monomorphic**: All passing genotypes are the same homozygote class
4. **Low QUAL**: `QUAL < 100`
5. **Failed GLNexus**: `GLNexusPass=0`
6. **High Depth**: `MeanDepth > high_dp` (default: 500, configurable via `--high-dp` or config file)
7. **ChrX Excessive Male Hets** (with `--par-aware`, outside the PARs, or `--chrx`): MaleHet count exceeds statistical threshold

#### ChrX Male Het Test

On chrX, males are hemizygous and cannot be heterozygous. A small number of male het calls is expected due to sequencing/mapping/calling errors. The tool uses a binomial test (Poisson approximation) to detect variants with statistically excessive male het counts:

- **Error model**: Each male has 0.01% chance of erroneous het call
- **Threshold**: Calculated as `Poisson.ppf(0.9999, N × 0.0001)` where N = male sample count
- **Example**: For N=35,388 males, threshold = 12. Variants with >12 male hets are flagged.

Possible causes of excessive male hets:
- Pseudoautosomal region (with `--chrx` only; `--par-aware` does not apply the test there)
- Segmental duplication
- Paralogous mapping
- Copy number variation (XXY, mosaic X)

### Monomorphism Detection

**Biallelic variants**: Flagged as monomorphic if:
- No heterozygotes (PassRA = 0 for all alleles) AND
- All passing genotypes are either all RR or all AA

**Multiallelic variants**: Relaxed rule to avoid flagging rare alternate alleles:
- No heterozygotes (PassRA = 0 for all alleles) AND
- No reference homozygotes (PassRR = 0) AND
- At least 2 different alternate alleles have homozygotes (PassAA > 0)
- This allows rare variants in multiallelic sites to not be flagged as monomorphic
- Compound heterozygotes (e.g., 1/2) count as alternate homozygotes for this check

### VCF Output (<input>_masked.vcf.gz)

When VCF output is enabled (default), the tool generates a filtered VCF with:

**Genotype Masking**:
- Genotypes failing DP/GQ thresholds are set to missing (`./.`)
- All other genotypes and FORMAT fields are preserved

**Recalculated INFO Fields**:
- `INFO/AN` - Total number of alleles in called genotypes (after QC filtering)
- `INFO/AC` - Allele count per alternate allele (after QC filtering)
- `INFO/AF` - Allele frequency per alternate allele (after QC filtering)
- All other INFO fields from the input VCF are preserved

**Compression and Indexing**:
- Output is bgzip-compressed for efficient storage and access
- CSI index (.csi) is automatically generated during single-pass writing for rapid region queries
- Compatible with standard tools like `bcftools`, `tabix`, and IGV
- Parallel compression enabled by default (uses all available CPU cores)

**Filename Convention**:
- Output filename uses input filename with `_masked` prefix
- For region-based analysis: `<input>_<region>_masked.vcf.gz`
- Example: `cohort.vcf.gz` → `cohort_masked.vcf.gz`
- Example with region: `cohort.vcf.gz` with `--region chr9:131969269-131970340` → `cohort_chr9_131969269_131970340_masked.vcf.gz`

**Control Compression**:
```bash
# Use 4 compression threads
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --compression-threads 4

# Disable parallel compression (single thread)
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --compression-threads 1

# Generate both full and compact VCF outputs (reduces storage by ~60% for compact file)
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --make-compact

# Generate TSV only (skip VCF output)
./target/release/gcad_vcf_qc_rust --vcf input.vcf.gz --no-output-vcf
```

## Performance

The tool is optimized for large cohorts:

- **mimalloc allocator**: Custom memory allocator provides 6.4% overall speedup
- **libdeflate integration**: Faster gzip decompression for VCF reading
- **Flash reader mode**: Optional ISA-L + SIMD parsing with background-thread decompression for faster VCF reading
- **Optimized FORMAT parsing**: 40% faster genotype field parsing
- **Memory-efficient streaming**: Processes one variant at a time
- **Release mode optimizations**: LTO and aggressive optimization enabled
- **Efficient data structures**: Minimal allocations per variant with memchr optimizations
- **Progress logging**: Optional progress updates every 10,000 variants
- **Parallel compression**: Multi-threaded bgzip compression for faster VCF output
- **S3 optimization**: Direct streaming from S3 without local download
- **Sample filtering**: Process only required samples to reduce memory and CPU usage

For a typical VCF with 50k samples and 100k variants, expect processing times of 5-15 minutes depending on hardware.

**Performance Tips**:
- Use `--flash` for fastest parsing (add `--no-output-vcf` when the VCF output is not needed)
- Use `--flash --region chr:start-end` for efficient targeted analysis on large files (100GB+)
- Use `--sample-list` when analyzing a subset of samples
- Enable `--verbose` or `RUST_LOG=info` to monitor performance and identify bottlenecks
- Increase `--compression-threads` for faster VCF output on multi-core systems
- Use `--region` for targeted analysis to avoid processing the entire genome
- Consider SAV format for repeated analyses of the same cohort

## Example Workflow

```bash
# 1. Build the tool
cargo build --release

# 2. Create a config file (optional)
cat > config.toml << EOF
min_dp = 12
min_gq = 25
high_dp = 500
max_missing_rate = 0.08
EOF

# 3. Run QC analysis with logging
RUST_LOG=info ./target/release/gcad_vcf_qc_rust \
    --vcf my_cohort.vcf.gz \
    --config config.toml \
    --output-dir results \
    --log results/analysis.log

# 4. View TSV results
head results/summary.snv.tsv
column -t results/summary.snv.tsv | less -S

# 5. View per-sample statistics
head results/summary.by-sample.tsv
column -t results/summary.by-sample.tsv | less -S

# 6. Inspect filtered VCF
bcftools view results/my_cohort_masked.vcf.gz | head -100
bcftools stats results/my_cohort_masked.vcf.gz > results/filtered_stats.txt

# 7. Region-specific analysis (example)
./target/release/gcad_vcf_qc_rust \
    --vcf my_cohort.vcf.gz \
    --region chr9:131969269-131970340 \
    --output-dir results/chr9

# 8. S3 example with sample filtering
./target/release/gcad_vcf_qc_rust \
    --vcf s3://my-bucket/vcfs/cohort.vcf.gz \
    --sample-list selected_samples.txt \
    --output-dir s3_results \
    --log s3_results/analysis.log=debug

# 9. Ultra-fast region analysis on large files (100GB+)
./target/release/gcad_vcf_qc_rust \
    --vcf huge_cohort.vcf.gz \
    --flash \
    --region chr9:131969000-131970000 \
    --output-dir results/region \
    --verbose

# 10. Performance profiling with verbose timing breakdown
./target/release/gcad_vcf_qc_rust \
    --vcf my_cohort.vcf.gz \
    --flash \
    --output-dir results \
    --verbose
```

## Filtering Recommendations

After generating the QC summary, you can filter variants using standard tools:

```bash
# Keep only variants with CallRate >= 0.95 and not flagged for dropping
awk -F'\t' 'NR==1 || ($19 >= 0.95 && $24 == 0)' qc_results.tsv > filtered_variants.tsv

# Filter out monomorphic variants
awk -F'\t' 'NR==1 || $18 == 0' qc_results.tsv > polymorphic_variants.tsv

# Keep only SNVs with good quality
awk -F'\t' 'NR==1 || ($14 == "SNV" && $19 >= 0.9 && $17 == 1)' qc_results.tsv > snvs_hq.tsv
```

## Troubleshooting

### Build Fails with hts-sys Error

Make sure all system dependencies are installed:

**Ubuntu/Debian:**
```bash
sudo apt-get install -y libclang-dev clang llvm-dev build-essential \
    zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev \
    libzstd-dev nasm
```

**Fedora/RHEL:**
```bash
sudo dnf install -y clang clang-devel llvm-devel \
    zlib-devel bzip2-devel xz-devel libcurl-devel openssl-devel \
    libzstd-devel nasm glibc-static
```

### Build Fails with ISA-L or nasm Error

The ISA-L library requires NASM (Netwide Assembler) for building optimized assembly code:
```bash
# Ubuntu/Debian
sudo apt-get install -y nasm

# Fedora/RHEL
sudo dnf install -y nasm
```

### Submodule Not Initialized

If you see errors about missing files in `vendor/shrinkwrap`, initialize the git submodules:
```bash
git submodule update --init --recursive
```

### VCF File Not Found

Ensure the VCF file path is correct and the file has a `.vcf.gz` extension (BGZ-compressed).

### Missing FORMAT Fields

The tool expects `DP`, `GQ`, and `AD` fields in the VCF FORMAT column. If these are missing, the tool will use default values (0 for missing data).

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or [MIT license](LICENSE-MIT)
at your option. Unless you explicitly state otherwise, any contribution intentionally submitted for
inclusion in this project by you, as defined in the Apache-2.0 license, shall be dual licensed as
above, without any additional terms or conditions.

Third-party code keeps its own license:

- `vendor/savvy-include/` and `vendor/savvy-src/`: sources of [savvy](https://github.com/statgen/savvy),
  Mozilla Public License 2.0 ([vendor/LICENSE-savvy](vendor/LICENSE-savvy))
- `vendor/shrinkwrap/`: the [shrinkwrap](https://github.com/jonathonl/shrinkwrap) submodule, MIT
  ([vendor/shrinkwrap/LICENSE](https://github.com/jonathonl/shrinkwrap/blob/master/LICENSE))

## Contributing

Contributions are welcome! Please ensure all changes pass `cargo test` and `cargo clippy`.

## Contact

For issues or questions, please open an issue at https://github.com/NIAGADS/gcad_vcf_qc_rust/issues.
