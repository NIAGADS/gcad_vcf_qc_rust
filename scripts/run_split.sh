#!/usr/bin/env bash
# Split-run runner: QC one chromosome of a varoco masked export as parallel --region jobs
# (one per companion shard), then merge the parts into the files of a single run.
#
# Usage:
#   run_split.sh --bin <gcad_vcf_qc_rust> --vcf <vcf.gz> --sample-map <sample_map.parquet> -o <out>
#                [-j <jobs>] [--reader pio|flash] [--region chr:s-e] [-- <extra args for every job>]
#
#   -j        concurrent jobs (default 10; more than the job count is fine)
#   --reader  pio (default) or flash: both run --flash, which reads in a background thread from
#             v0.5.0 (accepted so existing commands keep working); with an older binary pio adds
#             --parallel-io and flash is its single-thread reader
#   --region  restrict to a span of the chromosome (default: the whole contig); must be canonical:
#             chr:start-end, positive decimal integers, no leading zeros or sign
#   --        everything after is passed to every job (e.g. --fam-file F --par-aware --min-dp 15);
#             --region, -o/--output-dir, --qc-parquet, --vcf/-v, --sav, --sample-map are rejected there.
#
# Resume: re-running the same command skips jobs that have parts/<job>/job.ok and retries the rest.
# The settings and the input content of a run are fingerprinted in <out>/run.conf: sha256 of the
# binary, the sample map and every extra arg that is a file (also as --opt=FILE or -cFILE), size and
# mtime of the VCF, its index and the companions. Re-running with anything changed is an error:
# use a new -o. The fingerprint is taken again after the jobs; if it changed while they ran,
# nothing is merged.
#
# Lock: <out>/.lock is held (flock) for the whole run, also by the jobs, so a second runner on the
# same -o is refused. -o must be on a local POSIX filesystem (flock and rename; not an S3 mount).
#
# Outputs in <out>: the merged files, plan.tsv, run.conf, run.conf.sha256, parts/<job>/,
# split_summary.txt, host_stats.log.
set -euo pipefail

usage() { sed -n '2,29p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//' >&2; }
die() { echo "run_split.sh: error: $*" >&2; exit 2; }

if ((BASH_VERSINFO[0] < 4 || (BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 3))); then
  die "bash >= 4.3 is required (wait -n)"
fi

bin="" vcf="" sample_map="" out="" region="" reader="pio" slots=10
extra=()
while (($# > 0)); do
  case "$1" in
    --bin | --vcf | --sample-map | -o | -j | --reader | --region)
      (($# >= 2)) || die "$1 needs a value"
      case "$1" in
        --bin) bin=$2 ;;
        --vcf) vcf=$2 ;;
        --sample-map) sample_map=$2 ;;
        -o) out=$2 ;;
        -j) slots=$2 ;;
        --reader) reader=$2 ;;
        --region) region=$2 ;;
      esac
      shift 2
      ;;
    -h | --help) usage; exit 0 ;;
    --) shift; extra=("$@"); break ;;
    *) usage; die "unknown argument: $1" ;;
  esac
done

[[ -n $bin && -n $vcf && -n $sample_map && -n $out ]] \
  || { usage; die "--bin, --vcf, --sample-map and -o are required"; }
[[ $slots =~ ^[1-9][0-9]*$ ]] || die "-j must be a positive integer, got '$slots'"
case "$reader" in
  pio | flash) ;;
  *) die "--reader must be pio or flash, got '$reader'" ;;
esac

# A region must be canonical so that plan.tsv, resume and the merged file names agree with a single run.
if [[ -n $region ]]; then
  [[ $region =~ ^.+:[1-9][0-9]*-[1-9][0-9]*$ ]] \
    || die "--region '$region' is not canonical: use chr:start-end with positive decimal integers, no leading zeros and no sign"
fi

# Extra args are handed to every job: refuse the ones the runner sets itself (and newlines, which
# would make run.conf ambiguous).
for arg in ${extra[@]+"${extra[@]}"}; do
  case "$arg" in
    --region | --region=* | -o | -o* | --output-dir | --output-dir=* | --qc-parquet | --qc-parquet=* \
      | --vcf | --vcf=* | -v | -v* | --sav | --sav=* | --sample-map | --sample-map=*)
      die "'$arg' is set by the runner and cannot be passed after --" ;;
  esac
  [[ $arg != *$'\n'* ]] || die "extra arguments must not contain newlines"
done
# The jobs log this too, but to files in parts/.
if [[ " ${extra[*]-} " == *" --chrx "* && " ${extra[*]-} " != *" --par-aware "* ]]; then
  echo "run_split.sh: warning: --chrx counts males as hemizygous in the chrX pseudoautosomal" \
    "regions too, where they have two copies; use --par-aware instead of --chrx (v0.6.0 and later)" >&2
fi

# ---- preflight -------------------------------------------------------------------------------
if [[ $bin != */* ]]; then bin=$(command -v "$bin") || die "binary not found on PATH"; fi
[[ -f $bin && -x $bin ]] || die "binary '$bin' is not an executable file"
bin=$(readlink -f "$bin")
bin_version=$("$bin" --version 2>&1) || die "'$bin --version' failed: $bin_version"
# From v0.5.0 --flash always reads in a background thread and --parallel-io is a no-op.
reader_flags=(--flash)
if [[ $reader == pio && $bin_version =~ [[:space:]]0\.([0-4])\.[0-9]+ ]]; then
  reader_flags+=(--parallel-io)
fi

[[ -f $vcf ]] || die "VCF '$vcf' does not exist"
vcf=$(readlink -f "$vcf")
[[ -f $vcf.csi || -f $vcf.tbi ]] || die "no index (.csi or .tbi) next to '$vcf'"
[[ -f $sample_map ]] || die "sample map '$sample_map' does not exist"
sample_map=$(readlink -f "$sample_map")
mkdir -p "$out"
out=$(readlink -f "$out")

# ---- lock ------------------------------------------------------------------------------------
# Held for the whole run on fd 9. Job subshells (and so orphaned jobs of a killed runner) inherit
# it, which blocks a second runner on the same -o until they are gone; vmstat does not (9>&-).
command -v flock >/dev/null 2>&1 || die "flock is required"
exec 9>"$out/.lock"
flock -n 9 || die "another run_split.sh is using $out (lock: $out/.lock)"
# Leftovers of a killed runner or merge.
rm -rf "$out"/.status.* "$out/.run.conf.new" "$out/.run.conf.end" "$out/.plan.tsv.new" "$out"/.merge-tmp.*

# ---- plan ------------------------------------------------------------------------------------
plan=$out/plan.tsv
if [[ -e $plan ]]; then
  plan_vcf=$(sed -n 's/^#vcf=//p' "$plan")
  plan_span=$(sed -n 's/^#span=//p' "$plan")
  plan_whole=$(sed -n 's/^#whole_contig=//p' "$plan")
  [[ $plan_vcf == "$vcf" ]] \
    || die "$plan was made for another VCF ($plan_vcf); use a new -o or delete the plan"
  if [[ -n $region ]]; then
    [[ $plan_span == "$region" ]] \
      || die "$plan covers $plan_span, not $region; use a new -o or delete the plan"
  else
    [[ $plan_whole == true ]] \
      || die "$plan covers only $plan_span, not the whole contig; use a new -o or delete the plan"
  fi
else
  plan_args=(split-plan --vcf "$vcf" -o "$out/.plan.tsv.new")
  [[ -z $region ]] || plan_args+=(--region "$region")
  "$bin" "${plan_args[@]}" || die "split-plan failed"
  mv "$out/.plan.tsv.new" "$plan"
fi
plan_span=$(sed -n 's/^#span=//p' "$plan")
plan_whole=$(sed -n 's/^#whole_contig=//p' "$plan")

jobs_label=() jobs_region=() jobs_companions=()
while IFS=$'\t' read -r label jregion companions; do
  [[ $label == '#'* || $label == job ]] && continue
  [[ -n $label ]] || continue
  jobs_label+=("$label")
  jobs_region+=("$jregion")
  jobs_companions+=("$companions")
done <"$plan"
n_jobs=${#jobs_label[@]}
((n_jobs > 0)) || die "$plan lists no jobs"

# ---- run fingerprint -------------------------------------------------------------------------
# Settings plus input content: sha256 of the binary, the sample map and every extra arg that is a
# regular file (e.g. --fam-file F, --fam-file=F, -cF), size+mtime of the VCF, its index and every companion in the plan (no
# sha256 of the TB-scale files). Compared before any job is skipped or run.
input_line() { # path
  [[ -f $1 ]] || die "input file '$1' does not exist (listed by the plan or the VCF)"
  printf 'input=%s:%s\n' "$(readlink -f "$1")" "$(stat -c '%s:%Y' "$1")"
}
# The file an extra arg refers to, if any: the arg itself, the value of --opt=VALUE, or the rest of
# an attached short option (-cVALUE); empty when none of them is a regular file.
extra_arg_file() {
  if [[ -f $1 ]]; then printf '%s' "$1"
  elif [[ $1 == --*=* && -f ${1#*=} ]]; then printf '%s' "${1#*=}"
  elif [[ $1 == -[!-]?* && -f ${1:2} ]]; then printf '%s' "${1:2}"
  fi
}
write_conf() { # output path
  {
    echo "binary=$bin"
    echo "binary_version=$bin_version"
    echo "binary_sha256=$(sha256sum "$bin" | cut -d' ' -f1)"
    echo "reader=$reader"
    echo "sample_map=$sample_map"
    echo "sample_map_sha256=$(sha256sum "$sample_map" | cut -d' ' -f1)"
    echo "extra_args:"
    for arg in ${extra[@]+"${extra[@]}"}; do printf '%s\n' "$arg"; done
    for arg in ${extra[@]+"${extra[@]}"}; do
      f=$(extra_arg_file "$arg")
      [[ -z $f ]] || echo "file_sha256=$(readlink -f "$f"):$(sha256sum "$f" | cut -d' ' -f1)"
    done
    input_line "$vcf"
    for idx in "$vcf.csi" "$vcf.tbi"; do [[ ! -f $idx ]] || input_line "$idx"; done
    for companions in "${jobs_companions[@]}"; do
      IFS=, read -ra comps <<<"$companions"
      printf '%s\n' "${comps[@]}"
    done | awk '!seen[$0]++' | while IFS= read -r comp; do input_line "$comp"; done
  } >"$1"
}
conf_new=$out/.run.conf.new
write_conf "$conf_new"
if [[ -e $out/run.conf ]]; then
  if ! cmp -s "$conf_new" "$out/run.conf"; then
    diff "$out/run.conf" "$conf_new" >&2 || true
    rm -f "$conf_new"
    die "settings or input files differ from the earlier run recorded in $out/run.conf (diff above); nothing was run or merged. Use a new -o."
  fi
  rm -f "$conf_new"
else
  mv "$conf_new" "$out/run.conf"
fi
conf_sha=$(sha256sum "$out/run.conf" | cut -d' ' -f1)
echo "$conf_sha" >"$out/run.conf.sha256"

# ---- host stats ------------------------------------------------------------------------------
stats_log=$out/host_stats.log
vmstat_pid="" vmstat_start=""
if command -v vmstat >/dev/null 2>&1; then
  # Started in a throwaway shell so it is not our child (a bare `wait -n` below would wait for it),
  # without fd 9 so it can never keep the lock alive.
  vmstat_pid=$(bash -c 'vmstat -t 60 >>"$1" 2>&1 </dev/null & echo $!' _ "$stats_log" 9>&-)
  vmstat_start=$(awk '{print $22}' "/proc/$vmstat_pid/stat" 2>/dev/null || true)
else
  echo "vmstat not found: host stats not collected" | tee -a "$stats_log"
fi

stop_vmstat() {
  if [[ -n $vmstat_pid && -e /proc/$vmstat_pid \
    && $(awk '{print $22}' "/proc/$vmstat_pid/stat" 2>/dev/null) == "$vmstat_start" ]]; then
    kill "$vmstat_pid" 2>/dev/null || true
  fi
  vmstat_pid=""
}

status_dir=$(mktemp -d "$out/.status.XXXXXX")
cleanup() { stop_vmstat; rm -rf "$status_dir"; }
on_signal() {
  echo "run_split.sh: interrupted; stopping jobs (rerun the same command to resume)" >&2
  for p in $(jobs -p); do # live jobs only: a reaped PID may belong to another process by now
    pkill -TERM -P "$p" 2>/dev/null || true
    kill "$p" 2>/dev/null || true
  done
  exit 130
}
trap cleanup EXIT
trap on_signal INT TERM

# ---- jobs ------------------------------------------------------------------------------------
run_job() { # label region companions
  local label=$1 jregion=$2 companions=$3
  local part=$out/parts/$label start rc comp
  local -a comps cmd
  IFS=, read -ra comps <<<"$companions"
  rm -rf "$part"
  mkdir -p "$part"
  cmd=("$bin" --vcf "$vcf" --region "$jregion")
  for comp in "${comps[@]}"; do cmd+=(--qc-parquet "$comp"); done
  cmd+=(--sample-map "$sample_map" "${reader_flags[@]}" --no-output-vcf
    -o "$part" --log-info) # run.log in $part, at info level
  cmd+=(${extra[@]+"${extra[@]}"})
  start=$(date +%s)
  echo "[$(date +%T)] job $label started: $jregion"
  set +e
  "${cmd[@]}" >"$part/stdout.txt" 2>&1
  rc=$?
  set -e
  if ((rc == 0)); then
    local wall=$(($(date +%s) - start))
    printf 'wall_seconds=%s\nrun_conf_sha256=%s\n' "$wall" "$conf_sha" >"$part/job.ok.tmp"
    mv "$part/job.ok.tmp" "$part/job.ok"
    echo "[$(date +%T)] job $label ok in ${wall}s"
  else
    echo "[$(date +%T)] job $label FAILED (exit $rc)"
  fi
  echo "$rc" >"$status_dir/$label"
  return 0
}

job_done() { grep -qx "run_conf_sha256=$conf_sha" "$out/parts/$1/job.ok" 2>/dev/null; }

mkdir -p "$out/parts"
run_start=$(date +%s)
pending=() skipped=0 running=0
for i in "${!jobs_label[@]}"; do
  if job_done "${jobs_label[$i]}"; then skipped=$((skipped + 1)); else pending+=("$i"); fi
done
echo "$skipped jobs skipped (already finished), ${#pending[@]} of $n_jobs to run, up to $slots at a time"
for i in ${pending[@]+"${pending[@]}"}; do
  while ((running >= slots)); do
    wait -n || true
    running=$((running - 1))
  done
  run_job "${jobs_label[$i]}" "${jobs_region[$i]}" "${jobs_companions[$i]}" &
  running=$((running + 1))
done
wait

failed=0
for i in "${!jobs_label[@]}"; do
  label=${jobs_label[$i]}
  job_done "$label" && continue
  failed=$((failed + 1))
  rc=$(cat "$status_dir/$label" 2>/dev/null || echo "not run")
  {
    echo "job $label FAILED: region ${jobs_region[$i]}, exit code $rc"
    echo "  last lines of $out/parts/$label/stdout.txt:"
    tail -n 5 "$out/parts/$label/stdout.txt" 2>/dev/null | sed 's/^/    /'
  } >&2
done
if ((failed > 0)); then
  echo "run_split.sh: $failed of $n_jobs jobs failed; nothing merged. Rerun the same command to retry them." >&2
  exit 1
fi

# ---- inputs unchanged? ------------------------------------------------------------------------
# The fingerprint was taken before the first job; jobs started later read whatever is on disk then.
conf_end=$out/.run.conf.end
write_conf "$conf_end"
if ! cmp -s "$conf_end" "$out/run.conf"; then
  diff "$out/run.conf" "$conf_end" >&2 || true
  rm -f "$conf_end"
  echo "run_split.sh: inputs changed while the jobs ran; nothing merged. Use a new -o." >&2
  exit 1
fi
rm -f "$conf_end"

# ---- merge -----------------------------------------------------------------------------------
"$bin" merge --plan "$plan" --parts "$out/parts" -o "$out" || {
  echo "run_split.sh: merge failed" >&2
  exit 1
}

# ---- summary ---------------------------------------------------------------------------------
wall=$(($(date +%s) - run_start))
job_sum=0
for label in "${jobs_label[@]}"; do
  secs=$(sed -n 's/^wall_seconds=//p' "$out/parts/$label/job.ok")
  job_sum=$((job_sum + secs))
done
if [[ $plan_whole == true ]]; then
  vcf_bytes=$(stat -c %s "$vcf")
  rate=$(awk -v b="$vcf_bytes" -v w="$((wall > 0 ? wall : 1))" 'BEGIN { printf "%.1f MB/s", b / w / 1e6 }')
else
  vcf_bytes="n/a"
  rate="n/a"
fi
if [[ -n $vmstat_start ]]; then stats_note=$stats_log; else stats_note="not collected (no vmstat)"; fi
{
  echo "span: $plan_span"
  echo "jobs: $n_jobs"
  echo "jobs_skipped: $skipped"
  echo "concurrency: $slots"
  echo "reader: $reader"
  echo "wall_seconds: $wall"
  echo "sum_job_wall_seconds: $job_sum"
  echo "vcf_bytes_covered: $vcf_bytes"
  echo "vcf_bytes_per_second: $rate"
  echo "host_stats: $stats_note"
} | tee "$out/split_summary.txt"
