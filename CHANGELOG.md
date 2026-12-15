# Changelog

All notable changes to this project are documented here.

## Unreleased

### License
- Licensed under MIT OR Apache-2.0 (`LICENSE-MIT`, `LICENSE-APACHE`). The vendored savvy sources stay
  under MPL-2.0 (`vendor/LICENSE-savvy`) and the shrinkwrap submodule under MIT.

## v0.6.2 (2026-12-05)

### Fixed
- Memory: `--flash` and split-run jobs used about three times the memory they need. The reader reuses each line's buffer
  for a later line, and a buffer keeps the size of the longest line it held. A site with many alleles can be dozens of
  times longer than a typical line (in a large cohort export, a few MB on average and tens of MB at the longest), so over a run all of the reader's 66
  buffers grew to that size. A buffer larger than 4 times the mean line length so far (at least 4 MiB) is now dropped
  instead; the run log says how many (`line buffer(s) larger than ... not reused`).
- One split job of a large masked chr22 export (the README's benchmark job) on a 16-vCPU host: peak RSS 1.29 GB instead of 4.04 GB, and
  1.12 GB instead of 2.71 GB with `--parse-threads 4`. Wall time the same (777 s against 783 s, 330 s with 4 threads), and
  `summary.snv`, `summary.by-sample`, `mendelian_errors` and `qc_parquet_unexplained` byte-identical. Split runs
  with `-j 10` and v0.5.5 used 38-52 GB of a 61 GB host; they should now need about a third of that.

## v0.6.1 (2026-12-04)

### Fixed
- `--sample-list` with `--fam-file` gave wrong Mendelian results. With `--flash` or `--sav`, children and parents were
  looked up at their positions in the whole file instead of among the listed samples, so genotypes of other samples were
  compared. Without `--flash`, parents that are not on the list were still used. Now `summary.snv`, `mendelian_errors` and
  the listed samples' rows in `summary.by-sample` are those of a VCF that holds only the listed samples. Runs without
  `--sample-list` have the same results as before.

### Changed
- The rows of a site in `mendelian_errors` are in the order of the children in the VCF. The order used to change from run
  to run. The merged file of a split run is now byte-identical to that of a single run.

## v0.6.0 (2026-12-04)

### `--par-aware`: males diploid in the chrX pseudoautosomal regions
- `--chrx` counts males as hemizygous on all of chrX. In PAR1 and PAR2 a male has two copies of the sequence, one on X and one on Y, so his real hets were counted as errors there, and records were recommended for dropping only because of `--chrx`.
- `--par-aware`, used instead of `--chrx`, counts records in the GRCh38 PARs (chrX:10,001-2,781,479 and chrX:155,701,383-156,030,895) exactly like autosomal ones, and the rest of chrX as `--chrx` does. In the PARs the count columns are therefore plain numbers, not `male;female`. It requires `--fam-file` and has no effect on other chromosomes.
- It stops when the VCF header gives chrX a length other than GRCh38's 156,040,895, and logs a warning at the first chrX record when the header gives none.
- `--chrx` gives the same chrX results as before and logs a warning that points to `--par-aware`; `run_split.sh` prints one too, as the jobs' logs go to files.

### Mendelian checks: `--chrx` left out father-son pairs on every chromosome
- A son gets no X from his father, so father-son pairs are left out on chrX. `--chrx` left them out of every record of the file. It now does so on chrX only. For a run with `--chrx`, records on other chromosomes now have the father-son pairs in `Mend_pairs`, `Mend_Incon` and `mendelian_errors`. In the per-sample Mendelian counts, sons with both parents move from the one-parent to the two-parent columns, so `1P_MI` can go down. A chrX-only file gives the same results.

## v0.5.5 (2026-11-24)

### Region reads: a contig's first records could be skipped
- A `--region` starting before the first 16 kb bin of the contig that holds records (part 000 of every whole-contig split run starts at 1) could start reading after the contig's first records. varoco-export's `.csi` (written by noodles' indexer) gives each bin the offset of the first record filed in that bin itself, not of the first record in its range. With no record in the region's first 16 kb bin, the index lookup falls back to a larger bin, whose offset can lie after records of the region, and every index chunk before it was dropped. When a contig's first records lie in the 16 kb bin at 49,152-65,535 and a deletion at 65,535 straddles 65,536, the 0-128 kb bin's offset is the deletion's, so part 000 started there and stopped with a "companion site ... is not in the VCF" error. The reader now takes every index chunk of the region's bins and skips the records before the region start itself. Every build since v0.2.0 had this, and `bcftools view -r` (htslib 1.20) skips the same records with these indexes.
- Only part 000 of a whole-contig split run can be affected (worked out from each `.csi`); later parts start at a record, so their first 16 kb bin holds data. Such a region now reads the records a read from the start of the file finds (v0.5.4 stopped with the companion error; `bcftools view -r` returns fewer). A mid-contig job starts at the same record as before, with identical outputs.
- Tests: the region-seek fixture has a contig shaped like that, with regions before, at and inside its first 16 kb bin.

## v0.5.4 (2026-11-24)

### Masked varoco exports: an unexplained cell is an error when every companion file is empty
- With every companion file empty there is no last companion row, so the check for an unexplained cell after the last companion row never fired: scattered masked cells were counted as Missing, and only 100 consecutive records without companion rows stopped the run. Any unexplained cell is now an error in that case.

### Masked varoco exports: companion files read one row group at a time
- The companion reader fetched every page of a column chunk on its own (a seek and an 8 KB read each), a round trip each on the S3 mount. It now plans the row groups it needs from the files' footers, and a prefetch thread reads each row group's byte range in one read, one row group ahead; the reader decodes it from memory, and the decoded row group's buffer is reused for the next read. Row groups over 256 MB are still decoded from the file, and a footer whose column data runs past the end of the file is an error naming the file.
- First 200 kb of the benchmark job on a 40-core host (S3 mount): 159 s instead of 241 s (165 s instead of 236 s run in the other order), with the main thread waiting 0.6 s for companion rows instead of 44 s; outputs identical. On the full job the companion files were not the limit that day (1,005 s instead of 1,021 s); with `--parse-threads 4` (below) the main thread waited 12.5 s for companion rows in a 400 s run.
- Peak RSS on that slice: 1.67 GB instead of 1.47 GB (three row groups in flight are about 69 MB of it). On the full job the peak did not rise: 4.09 GB, against 4.16 GB for v0.5.3.

### Parsing on several threads: `--parse-threads N`
- With `--flash`, `--parse-threads N` (default 1) parses the records on N threads. The decompression thread deals the lines to the threads in turn and the reader takes the records back in the same turn, so records, parse errors and the end of the file come in file order and the outputs are the same for any N. With the default of 1 the main thread parses, as before.
- The benchmark job on an otherwise idle 40-core host, one run at a time: 983 s with 1 thread, 389 s with 4, 388 s with 8 and 401 s with 16; peak RSS 4.1, 2.6, 3.8 and 5.1 GB. `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` were byte-identical in all four runs and to v0.5.3, and `mendelian_errors` had the same rows. From about 4 threads on, the decompression thread is the limit (busy for about 350 s of each run).
- The sample subset, RNC reporting, dropping the pass-through samples and the thread count must be set before the first record is read; setting them later is now an error (no caller did).
- The timing summary gives the number of parse threads. With more than one, "Parse Variant" is summed over the threads and "Consumer wait time" (and the "VCF Reading" phase) is the time the main thread waited for parsed records.

### Timing summary on region runs
- A `--region` run (every split job) logged "Producer read time 0.000s" and no BGZF timing, because the decompression thread sent them only at the end of the file, which a region run does not read to. The thread now returns them when it stops, and the reader stops it as soon as the region ends.

### Tests
- Records match one thread for 2-5 threads on the varoco and comprehensive fixtures (with and without RNC, a sample subset and pass-through), and end-to-end outputs match for `--parse-threads 1` and `4`; also more threads than records, FORMAT changing between records, a parse error mid-file, region ends, settings after the first record, and `--parse-threads 0`.

## v0.5.3 (2026-11-23)

### Masked varoco exports: every record must be on the companions' chromosome
- Companion mode checks the chromosome of every VCF record; it checked only the first. The companions of a masked export cover one chromosome and their rows are matched to records by position and ALT, not by chromosome, so in a VCF that went on to a second chromosome the masked cells there found no companion row and were counted as Missing. Such a record now stops the run with an error naming both chromosomes and the record's site. When every companion file is empty, all records must be on the first record's chromosome.

### Tests
- End-to-end test of `--chrx` mode on a hand-written VCF with two males and two females: the `male;female` counts, MaleHet, Missing, GT_Failed and AltAF of a chr1 site, a chrX site with male 0/0 and 1/1 calls, a male het and a two-alt site with a female 1/2 call, all checked against values worked out by hand.
- End-to-end test of a masked VCF that runs on into a second chromosome (fails without the fix), and unit tests of the chromosome check.

## v0.5.2 (2026-11-23)

### Faster QC per sample
- Outside `--chrx` mode, QC no longer walks every alt allele for every sample, and the allele balance (ABHet) is pooled in the same pass instead of a second pass over every sample's genotype and AD. A call only touches the alleles it carries, the counts every alt gets alike (0/0 calls, allele totals) are added once per site, and 0/0 calls are counted without branching on the QC outcome. chrX sites with `--chrx`, haploid GT and other unusual record shapes keep the earlier loop. The results are those of v0.5.1 for any input: a property test checks the site records, masked genotypes and every per-sample counter against a copy of the v0.5.1 code, including missing, partial and out-of-range alleles, sample filters, chrX mode and AD shapes.
- The benchmark job run beside v0.5.1 on an otherwise idle 40-core host: QC Computation 125 s instead of 302 s, wall 1,170 s instead of 1,268 s (7.7% faster), 16% fewer instructions and 7.8% less CPU time. Part of the saving went to waiting for the companion files (Companion Restore 128 s instead of 76 s). `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` are byte-identical and `mendelian_errors` has the same rows. On a 16-vCPU host where other jobs started during the run, QC took 179 s instead of 437 s, with identical outputs.
- An unused count of the kept samples, done at every site, is gone.

## v0.5.1 (2026-11-23)

### Masked varoco exports: less time restoring cells, no pass-through copy without VCF output
- Restored cells are counted by `gt_before` in a table instead of a sorted map, and the search of every sample for unexplained cells runs only at records where a count shows some (the cells with GT `./.` and both RNC haplotypes empty outnumber the cells a companion row restored). Checked by a property test against a direct count, including duplicate companion rows. On the benchmark job the restore took 21 s instead of 44 s on a 16-vCPU host and 33 s instead of 68 s of CPU on a 40-core host.
- With `--no-output-vcf`, the flash reader no longer copies each record's samples (megabytes per record in a large cohort) for the VCF pass-through.
- The benchmark job run beside v0.5.0: 734 s instead of 775 s on the 16-vCPU host (5.3% faster) and 1,279 s instead of 1,321 s on the 40-core host (3.2%, 3% fewer instructions); `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` byte-identical, same `mendelian_errors` rows. (That build held 256 companion sites instead of 64; run side by side, 64 took as long, 725 vs 727 s and 1,244 vs 1,244 s, with less waiting for the companion files, so 64 stays.)

### Timing summary
- The summary at the end of a run (`--log-info`, `--verbose`) has two more lines, "Companion Restore" (restoring masked cells, including waiting for the companion files) and "Record Free", and the region seek and companion setup count as Initialization. They were in "Overhead/Other" (about 50 s of the benchmark job). The log also gives how long the main thread waited for the companion files, and where the companion reader thread spent its time.

## v0.5.0 (2026-11-22)

### One flash reader (`--flash`)
- `--flash` always decompresses in a background thread (the reader that `--flash --parallel-io` selected up to v0.4.2); the single-thread flash reader is removed. `--parallel-io` is still accepted with `--flash` so existing commands keep working, does nothing but log a warning that it is no longer needed, and will be removed in a later release.
- The background reader copies each line once, from the decompressed block straight into a buffer that the main thread hands back after parsing; it copied each line into a staging buffer, searched it for the newline with a non-SIMD search, and made a new copy for every line. On a 16-job span of a large chr22 export (`run_split.sh -j 16` on a 16-vCPU host, CPU 98% busy) it took 2,877 s against 3,153 s for the single-thread reader of the same build (9% faster; sum of job walls 45,605 vs 50,035 s); the merged outputs are identical to each other and to a v0.3.0 run of the span.
- `run_split.sh`: `--reader pio` and `--reader flash` both run the jobs with `--flash`. Both values are still accepted, and with a binary before v0.5.0 `pio` still adds `--parallel-io`.
- `split-plan` reads the VCF header with the same reader.

## v0.4.2 (2026-11-22)

### Faster sample parsing (`--flash`, `--flash --parallel-io`)
- The readers parse a record's samples in one pass: the `:` and tab positions are found 64 bytes at a time (SSE2 on x86-64) and only the fields up to the last one used (GT, DP, GQ, AD, RNC) are located, instead of searching for each sample's tab and each field's colon in turn. The values are those of the earlier per-sample parser for any input (checked by a property test against it, including malformed cells). On the benchmark job (`--flash --parallel-io` with companions), run beside v0.4.1 on a 16-vCPU host: 791 s instead of 994 s, parsing 488 s instead of 708 s, CPU time 15% lower; on a 40-core host (Xeon E5-2680 v2) 1,468 s instead of 1,639 s with 20% fewer instructions. `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` are byte-identical and `mendelian_errors` has the same rows.
- A `--sample-list` subset is looked up in a table by sample index; the readers searched the list of kept samples for every sample of every record (with 50,000 of 75,000 samples kept, about 1.9 billion comparisons per record).
- A FORMAT whose GT, DP, GQ, AD or RNC is not among its first 32 fields is an error (the earlier parser stopped with an index error when a sample had more than 16 fields).

## v0.4.1 (2026-11-22)

### Region reads (`--flash`, `--flash --parallel-io`)
- A `--region` run starts at the region's first record. The readers now read the region's index chunks in order and jump over the gaps between them, as htslib does, instead of reading on from the first chunk. With a `.csi` written by noodles (as varoco-export writes it), the first chunk can lie far before the region: noodles stores for each bin the smallest first-record offset of the bin and of every bin containing it, so one short record that straddles a 1 Mb boundary becomes the start of every bin after it up to the next 8 Mb boundary. On a large chr22 export, some split jobs read and parsed tens of GB before their region (up to an hour each). Re-run with the fix, the two slowest jobs reached 10k sites after 58 s instead of 2,289 s and 3,633 s (wall 954 s and 967 s, three jobs at a time; a job without the skip took 1,005 s), with identical `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` and the same `mendelian_errors` rows.
- `--flash` with a region in which no record starts reads nothing (it read the file from the start up to the region, finding nothing).

### Pedigree
- A first line is read as a header row only when it has at least two different names out of `SampleID`, `sex`, `father`, `mother`, `ADSP_FamID`, `FamID`, `FID`, `family_id`. With only one, such as a role column whose first value is `Father`, the line is data, as in v0.3.0 (v0.4.0 stopped with "no 'SampleID' column"). Every misnamed header that v0.4.0 reports still has at least two (`FID IID PAT MAT SEX`, `Gender`, quoted R headers).
- A `--fam-file` over 1 GiB, before or after gzip decompression, is an error ("does not look like a pedigree file"), so a mistaken path such as the VCF stops after 1 GiB instead of being read whole into memory.

### Test data
- The varoco test fixtures (`tests/data/varoco`) are synthetic: `scripts/synth_gvcfs.py` writes seeded GATK-style gVCFs for 300 samples named `SYN0001`..`SYN0300` (with trios that follow inheritance, half-calls and low-quality cells), varoco 0.4.0 ingests them and `varoco-export` exports them, all from `scripts/make_varoco_fixtures.sh`, which refuses a store with other sample names. The earlier fixtures held real sample IDs and genotypes and were removed from the history. v0.3.0 and v0.4.0 give identical outputs on the new fixture.

## v0.4.0 (2026-11-21)

### Pedigree files with a header row
- `--fam-file` accepts a tab-separated file with a header row. It is detected when the first line has any of the names `SampleID`, `sex`, `father`, `mother`, `ADSP_FamID`, `FamID`, `FID`, `family_id` (case-insensitive; whitespace, a BOM and surrounding double quotes ignored), so a header with a misnamed required column is an error instead of being read as data (**behaviour change for headerless files**: a first row with other names, such as `Sample  Family  X  Father  Mother  Sex`, which v0.3.0 skipped as a data row, is now an error; rename the column to `SampleID`). Columns are found by name, in any order: `SampleID`, the family column (first present of `ADSP_FamID`, `FamID`, `FID`, `family_id`), `father`, `mother`, `sex`; other columns are ignored. CRLF and CR line endings are accepted.
- The pedigree file is read once into memory, so a pipe or process substitution such as `<(zcat ped.gz)` works, and gzip-compressed pedigrees (`ped.fam.gz`) are accepted. Other columns may hold non-UTF-8 bytes (only the five used columns must be UTF-8).
- Without a header row the file is read as before (SampleID col 1, family col 2, father col 4, mother col 5, sex col 6; 0=male, 1=female).
- The run logs one line about the pedigree (layout, rows, samples in the VCF with sex counts, children with parents in the VCF).

### Pedigree errors instead of silent defaults
- A sex value other than `0` or `1` for a sample in the VCF is an error listing the first offending lines (**behaviour change for headerless files**: it was silently read as female). Rows of samples not in the VCF are still ignored.
- A sample listed twice with different values is an error (identical repeats are fine).
- A pedigree in which none of the samples is in the VCF is an error (**behaviour change**: it was accepted and the run then had no pedigree effect).
- A header file without a `SampleID` or `sex` column, with a repeated column, or with a short row (the message gives the line number) is an error.
- An `.xlsx` (zip), `.xls` (Excel 97-2003) or UTF-16 file is an error with a hint to export tab-separated UTF-8 text; a file from which no rows can be read is an error.
- A sex value with surrounding spaces is now read (**behaviour change for headerless files**: it was read as female).
- Pedigrees with clean `0`/`1` sex values that read without error give outputs byte-identical to v0.3.0 (`summary.snv`, `summary.by-sample`, `qc_parquet_unexplained`; `mendelian_errors` identical after sorting, because its row order differs between parallel runs), checked on `test_data/comprehensive_test.vcf.gz` (default reader, `--flash`, `--flash --parallel-io`) and on the varoco fixture.
- Validated on a 2.4 Mb slice of a large cohort export: the pedigree with a header row gives outputs identical to the same pedigree without one: `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` byte-identical, `mendelian_errors` identical after sorting (row order differs between parallel runs).

## v0.3.0 (2026-11-20)

### Split runs
- **Run a masked varoco chromosome as parallel region jobs**: one `--region` job per companion shard, then a merge into the files of a single run. A chromosome that takes an estimated 12 h in one process can use the cores of a host instead. See the README section "Splitting a chromosome across parallel jobs".
  - New subcommand `split-plan --vcf <vcf> [--region chr:s-e] [--qc-parquet ...] [-o plan.tsv]`: reads the companion footers and writes `plan.tsv`, the job list (region and companion files per job) tiling the contig (or `--region`) with no gap or overlap. Requires a masked export; a missing `##contig` length asks for `--region`
  - New subcommand `merge --plan <plan.tsv> --parts <dir> -o <out>`: combines the job outputs into `summary.snv`, `summary.by-sample`, `mendelian_errors` and `qc_parquet_unexplained` named as a single run over the span. Refuses a missing or foreign `job.ok`, a missing file, differing headers, sample sets or sexes, a row outside its job's region, a gap or overlap, and count overflow; writes nothing on error
  - New `scripts/run_split.sh` (`--bin`, `--vcf`, `--sample-map`, `-o`, `-j`, `--reader pio|flash`, `--region`, `-- <extra args>`): runs the jobs concurrently, resumable (a re-run skips finished jobs and retries failed ones), merges when all jobs are ok, and writes `split_summary.txt` and `host_stats.log`
- **Guarantees**: merged `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` are byte-identical to a single run over the same span; `mendelian_errors` has the same rows. A run fingerprint (`run.conf`: binary version and sha256, reader, sample map sha256, extra args, sha256 of extra-arg files such as the FAM file, also as `--opt=FILE` or `-cFILE`, size and mtime of the VCF, its index and every companion) makes a re-run with other settings or changed inputs an error, `merge` refuses parts from different fingerprints, and the runner recomputes the fingerprint after the last job and merges nothing if the inputs changed while the jobs ran. A lock on `<out>/.lock` refuses a second runner on the same `-o` (or one started while orphaned jobs of a killed runner are alive).
- **Limits**: masked varoco exports only; summaries only (jobs run with `--no-output-vcf`); one chromosome on one host; `--sample-map` is required by the runner; `-o` must be on a local POSIX filesystem (flock and rename; the S3 mount supports neither); the stop after 100 consecutive unexplained sites restarts in every job, so a damaged stretch split across a job boundary may not stop a split run where a single run would stop (missing shards are still caught at plan time and in the preflight).
- Single-run behaviour and outputs are unchanged (no-change gate on `test_data/comprehensive_test.vcf.gz`: htslib, `--flash` and `--flash --parallel-io` outputs identical to v0.2.0)

### Validation
Run on a 16-vCPU host (8 physical cores, 61 GB, export on an S3 mount) with a large masked chr22 export and its FAM file (`--fam-file`).
- **Correctness**: over the span of three jobs, a single run (`--flash --parallel-io`) and `run_split.sh -j 3` (in less than half the time) give byte-identical `summary.snv`, `summary.by-sample` and `qc_parquet_unexplained` (`cmp`), and `mendelian_errors` with the same rows (sorted compare).
- **Whole chr22**: `run_split.sh -j 10 --reader pio`: about 3.5 times faster than the estimate for one process. CPU 82% busy (94% peak), iowait 0% (2% peak); per-job peak RSS about 1 GB. The merged `summary.snv` has a row for every site and `summary.by-sample` one for every sample.
- **Packing** (16 jobs): `-j 12 --reader pio` and `-j 16 --reader flash` took about as long (`flash` 5% faster): above 10 jobs the host is CPU-bound. `flash` jobs peak at 0.63 GB median RSS, `pio` jobs at 0.91 GB.
- **Startup skip**: a job starts reading at the index offset of its region; where that offset lies far before the region's first record, the job reads and discards tens of GB before its first record. This is why job walls varied by more than 3 times although every job has about the same number of sites (fixed in v0.4.1).

## v0.2.0 (2026-11-20)

### Masked varoco exports (`--enable-qc`)
- **Restore masked genotypes from the companion `qc.parquet` files**: VCFs written by `varoco-export --enable-qc` (detected by the `##varoco_exportQC` header) are read together with their companions (`<vcf>.qc.parquet` or `<vcf>.shard_<i>.qc.parquet`, or `--qc-parquet`), and every masked cell is restored so the QC summaries match those of the unmasked export. Flash readers (`--flash`, `--flash --parallel-io`, with `--region`) only.
  - New options `--qc-parquet` (explicit companion files) and `--sample-map` (`sample_idx` to sample name Parquet, needed when the mapping cannot be inferred, e.g. chrY)
  - `--min-dp` / `--min-gq` lower than the varoco thresholds, a masked VCF without `RNC`, companions for another contig, shard gaps and `--qc-parquet` on an unmasked VCF are errors
  - Cells with no explanation in the companions are counted as missing and listed in `qc_parquet_unexplained[.<region>].tsv`; 100 consecutive affected sites stop the run (missing or truncated shard)
- **The htslib reader refuses masked exports**: plain `--vcf` without `--flash` (including `s3://` URLs) now stops with an error instead of silently computing QC on masked data
- Unmasked VCFs and all existing outputs are unchanged

### Validation on a large masked chr22 export (16-vCPU host, through the S3 mount)
- **Equivalence**: on a small slice, `summary.snv` and `summary.by-sample` from the masked export plus its companions are byte-identical to those from a fresh unmasked varoco-export slice of the same samples (varoco-export 0.4.0), with no unexplained cells. The pre-change binary on the same masked slice differs in almost every SNV row, so the comparison does detect missing restoration.
- **Restored cells over one shard's span**: every companion row restored; 0 unexplained cells (`qc_parquet_unexplained` file is header only).
- **Throughput** (`--flash --parallel-io --no-output-vcf`, second run of each, run order main/branch/main/branch):

  | | wall | variants/s (log) | steady-state variants/s | peak RSS |
  |---|---|---|---|---|
  | before (605fb45) | 13:09 | 228.1 | 228.6 | 792 MB |
  | with companions | 14:29 | 207.0 | 215.6 | 868 MB |

  Per-site time is 1.10x (whole run, log variants/s; target <= 1.10, marginally over), 1.08x excluding fixed startup, 1.06x steady-state (10k-site flush intervals). The first runs gave 1.12x (whole run, 233.3 vs 208.4 variants/s); the baseline itself varied by about 6% between its two runs. CPU time is 6% higher (user 1094 s vs 1030 s) and peak RSS 9.6% higher.
- **Startup** (VCF open, companion footers, `sample_idx` pre-pass, seek to the region start): 11-15 s wall for a 15-site region and about 20 s in one shard's span (the pre-change binary: 1 s and about 4 s); target < 60 s met.

### Build
- **Version string carries the commit in container builds**: `build.rs` takes the commit from `GCAD_GIT_HASH` when set and treats a failed or empty `git rev-parse` as unknown; `scripts/build_rocky9.sh` passes the commit in. Rocky 9 binaries previously reported `0.1.5-` with no commit.

## Recent Changes (2026-04-30)

### Partial-Missing Genotype QC Fixes
- **Apply DP/GQ QC to partial-missing genotypes**: Genotypes like `./1` (one allele missing, one called) were skipping the DP/GQ threshold check entirely and being passed through unchanged. They now go through the same QC path as fully-called genotypes.
  - Failing the threshold: masked to `./.` and counted in `Set_Missing_Bi`/`Set_Missing_Multi` like any other QC failure
  - Passing the threshold: GT remains as-is in the output (e.g., `./1` stays `./1`)
- **Count partial-missing valid alleles in AN/AC**: A partial-missing genotype that passes QC now contributes its one called allele to AN, and to AC if that allele is alt. Previously these genotypes were excluded from AN/AC entirely, slightly under-reporting allele totals at sites with `./0` or `./1` calls.

## Recent Changes (2025-01-14)

### Sample Subsetting for Flash Reader
- **Full --sample-list support for flash reader**: The `--sample-list` argument now efficiently subsets samples at the reader level
  - Only requested samples are parsed from VCF (significant memory and CPU savings)
  - Output VCF contains only filtered samples in header and genotypes
  - AN/AC/AF recalculated for the sample subset
  - ChrX mode correctly handles filtered sample sex indices

### Sample Statistics Improvements
- **Added Non_Missing_Indels_Multi column**: New per-sample metric tracking passing genotypes at multiallelic variants containing indels (MULTI_INDEL or MULTI_MIX variant types)
- **Refined Set_Missing_Bi/Multi semantics**: Now only counts genotypes masked due to QC threshold failures (DP/GQ). Male heterozygous calls on chrX that pass QC thresholds are still masked but no longer counted in Set_Missing, as they represent biological impossibility rather than quality issues.

### chrX Singleton/Doubleton Fix
- **Fixed private doubleton counting for chrX males**: Males on chrX are hemizygous (only one X chromosome), so they can only contribute 1 allele copy, not 2. A male homozygous alt now correctly counts as a singleton contribution rather than a private doubleton.
  - Males on chrX can have singletons but not private doubletons
  - Females on chrX still correctly count as private doubletons when homozygous for a rare allele
  - Added unit tests for chrX singleton/doubleton edge cases

## v0.1.5 (2025-01-10)

### Bug Fixes
- **Fixed missing VCF header in S3 indexed output**: When using `--flash --parallel-io --output-s3`, the VCF header was stored in a buffer that was never flushed before variant data in indexed mode. The header is now correctly written first.

### New Features
- **Auto log level flags**: New convenience flags `--log-info`, `--log-warn`, `--log-debug`, `--log-error`, `--log-trace` automatically create `run.log` in the output directory with the specified log level. These are simpler alternatives to `--log path/to/file=level`.

### Testing
- **Header ordering regression tests**: Added comprehensive tests for VCF header ordering in both indexed and non-indexed modes to prevent future header-related bugs.

## Recent Changes (2025-01-09)

### Pipeline Parallelism for Flash Reader (Performance)
- **New --parallel-io flag**: Overlaps file I/O with parsing for improved throughput
  - Runs BGZF decompression in a background thread
  - Main thread processes parsed lines while next batch is being read
  - ~16% faster processing on large files (benchmark: 72.8s → 61.1s)
  - Requires `--flash` flag (use with: `--flash --parallel-io`)

### CSI Index Format (Breaking Change)
- **Switched from TBI to CSI format**: VCF index output now uses CSI (`.vcf.gz.csi`) instead of TBI (`.vcf.gz.tbi`)
  - CSI supports longer chromosomes and larger files than TBI
  - Compatible with bcftools, tabix, and other standard tools
  - Single-pass index building during VCF output for ~25% faster overall performance

### Single-Pass Indexed BGZF Writer (Performance)
- **New indexed BGZF writer**: Builds CSI index simultaneously while writing VCF output
  - Eliminates separate indexing pass after VCF writing
  - ~25% faster VCF output compared to write-then-index approach
  - Uses ISA-L for high-performance BGZF compression

### chrX Hemizygosity Improvements
- **Binomial test for male het errors**: RecommendedDrop now includes statistical test for excessive male heterozygous calls
  - Uses Poisson approximation with 0.01% error rate model
  - Example: For N=35,388 males, threshold = 12 male hets (p=0.9999)
- **Per-allele ABHet for chrX**: Allele balance calculated separately for each alternate allele
- **chrX-aware AltAF**: Males contribute 1 allele, females contribute 2 alleles to frequency calculations

### Output Format Improvements
- **Collapsed identical count values**: Per-allele counts now collapse when all values are identical
  - Example: `PassRR=100,100,100` becomes `PassRR=100` for cleaner output
  - Only collapses when ALL values in the field are the same

## Recent Changes (2025-01-05)

### SAV Format Support (New Feature)
- **New --sav option**: Native support for SAV (Savvy) file format as an alternative to VCF
  - Uses vendored savvy library with C++ bridge for efficient reading
  - Supports all QC features including pedigree/Mendelian checking
  - Automatically handles sample filtering and region queries
  - TSV output only (no VCF output when reading SAV files)

### Flash Reader Mode (New Feature)
- **New --flash option**: Experimental high-speed VCF parsing mode
  - Uses ISA-L for faster BGZF decompression
  - SIMD-optimized parsing for improved throughput
  - 28% faster VCF parsing compared to standard reader
  - Note: TSV statistics output only, does not support VCF output

### chrX Hemizygosity Mode (New Feature)
- **New --chrx option**: Enable sex chromosome-aware processing
  - Requires FAM file for sex determination
  - Males (sex=1) with heterozygous genotypes are flagged as invalid
  - Invalid male het genotypes are set to missing and excluded from AF calculations
  - Properly handles hemizygous male genotypes on chrX

### Major Performance Optimizations
- **mimalloc allocator**: 6.4% overall performance improvement using jemalloc-alternative allocator
- **libdeflate integration**: Faster gzip decompression for VCF reading
- **FORMAT parsing optimization**: 40% speedup in genotype parsing (456s → 275s on benchmark)
- **memchr optimizations**: Pre-built character finders for ~1% faster field parsing
- **Unified variant processor**: Single code path reduces overhead and improves maintainability

### Bug Fixes
- **Fixed GT parser for double-digit alleles**: Correctly parses genotypes like `10/11` or `0/12`
- **Fixed ABHet calculation in flash path**: Corrected inverted allele balance calculation
- **Fixed sample indexing in Flash path**: Proper sample index mapping for filtered samples
- **Fixed compound heterozygote counting**: Eliminated double-counting in multiallelic variants
- **Fixed Mendelian error detection**: Proper handling of heterozygous parents in SAV path
- **Fixed Ti/Tv counting**: Now requires minimum sample threshold for reliable statistics

### Testing Improvements
- Added comprehensive edge case tests for VCF parsing
- New test VCF generator script (`generate_test_vcf.py`) for controlled testing
- Expanded pedigree and Mendelian error detection test coverage

## Recent Changes (2025-11-15)

### Mendelian Error Checking (New Feature)
- **New --fam-file option**: Enable Mendelian error checking with pedigree information
  - Accepts tab-delimited FAM format files with columns: SampID (col 0), FAMILY_ID (col 1), FATHER (col 3), MOTHER (col 4)
  - Automatically detects parent-offspring trios and duo relationships
  - Generates detailed per-variant and per-sample Mendelian inconsistency statistics

- **New per-variant Mendelian statistics** (in summary.snv.tsv):
  - `Mend_Incon`: Count of Mendelian inconsistencies at this variant across all families
  - `Mend_pairs`: Number of informative parent-offspring pairs evaluated
  - `propMI`: Proportion of Mendelian inconsistencies (Mend_Incon / Mend_pairs)

- **New per-sample Mendelian statistics** (in summary.by-sample.tsv):
  - `1P_MI`: Count of Mendelian inconsistencies in 1-parent (duo) relationships
  - `2P_MI`: Count of Mendelian inconsistencies in 2-parent (trio) relationships
  - `MI_pairs`: Total number of informative parent-offspring pairs for this sample
  - `Sex`: Now populated from pedigree file (1=male, 2=female, 0=unknown)

- **New output file**: `mendelian_errors.tsv` - Detailed per-variant, per-family error report
  - Columns: CHR, POS, FAMILY_ID, ParentType, Offspring_GT, Father_GT, Mother_GT, Is_Inconsistent
  - Useful for investigating specific inheritance pattern violations

### Performance Optimizations
- **Variant processing caching**: Reduced redundant chromosome parsing operations with chromosome cache
- **Allocation improvements**: Minimized per-variant memory allocations in QC processing
- **Optimized genotype operations**: Streamlined variant processing logic to reduce computational overhead

### Bug Fixes
- **Fixed pedigree parsing**: Improved robustness of FAM file parsing with better error handling
- **Fixed MI_pairs overcounting**: Corrected calculation to avoid double-counting parent-offspring pairs in per-variant statistics

## Recent Changes (2025-10-27)

### Compact VCF Output
- **New --make-compact flag**: Generate both full and compact (GT-only) VCFs in parallel
  - Compact VCF contains only FORMAT/GT field, reducing file size by ~60%
  - Uses efficient bcftools pipeline with `tee` for simultaneous output
  - Full VCF: `<input>_masked.vcf.gz` (all FORMAT fields)
  - Compact VCF: `<input>_masked_compact.vcf.gz` (GT only)
  - Both files are automatically indexed with CSI format

### Region-Based Filename Improvements
- **All output files now include region in filename**: When using `--region`, both TSV summaries and VCF outputs include the sanitized region string
  - Example: `--region chr9:131969269-131970340` produces:
    - `summary_chr9_131969269_131970340.snv.tsv`
    - `summary_chr9_131969269_131970340.by-sample.tsv`
    - `cohort_chr9_131969269_131970340_masked.vcf.gz`
  - Previously only the masked VCF included the region; now all outputs are consistently named

## Recent Changes (2025-10-26)

### Per-Sample Statistics Refinements
- **Enhanced Non_Missing_Indels_Bi calculation**: Now includes reference homozygous genotypes (0/0) in addition to heterozygous and alternate homozygous calls
  - Previously only counted RA and AA genotypes; now also includes RR genotypes for more comprehensive indel tracking
- **Improved output formatting**: HetHom and TiTvRatio columns now display with 3 decimal places for better readability

### Ti/Tv Counting Methodology Change
- **Changed Ti/Tv counting from allele copies to variants**: Now counts the number of variants rather than allele copies
  - Heterozygous variants contribute 1 to Ti or Tv (or both for mixed events)
  - Homozygous variants contribute 1 to Ti or Tv (or both for mixed events)
  - Previously: het added 1, hom added 2; Now: both het and hom add 1 per variant

### Singleton/Doubleton Counting Enhancements
- **Exclude failed genotypes**: Singleton and doubleton counts now properly exclude genotypes that failed QC filters
- **Minimum passing samples requirement**: Variants with fewer than 5 passing samples are excluded from singleton/doubleton counting to ensure statistical reliability

## Recent Changes (2025-10-24)

### Ti/Tv Counting Enhancement
- **Enhanced multiallelic Ti/Tv analysis**: Now examines each position in equal-length variants (not just single-bp SNVs)
- Properly handles multi-SNP variants (e.g., REF=AG, ALT=TC)
- Variants with mixed Ti/Tv events at different positions contribute to both Ti and Tv counters
- Example: REF=AG, ALT=GC (Ti at pos 2, Tv at pos 1) → het adds 1 Ti + 1 Tv, hom adds 2 Ti + 2 Tv

### Variant Classification Improvements
- **Fixed VTYPE classification** for complex multiallelic sites with mixed SNVs and indels
- **Fixed MULTI_INDEL detection** to properly identify indels of different lengths
- **Improved compound heterozygote handling** in genotype counts (X/Y where both are alts)

### Per-Sample Statistics Enhancements
- **Added Non_Missing_Indels_Bi column**: Tracks passing, non-reference genotype calls for biallelic indels
- **Reordered columns** to group related metrics (biallelic/multiallelic sections)
- **Fixed genotype counts** to properly exclude failed genotypes from totals

### Quality Control Refinements
- **Enhanced RecommendedDrop logic**: Independent checks for GLNexus pass, high depth, and low QUAL
- **Added zero passing genotypes criterion**: Flags variants where all samples are missing or failed QC
- **Improved formatting**: MeanDepth now displays with one decimal place

### VCF Output Improvements
- **Added program metadata** to VCF header with version and command-line information
