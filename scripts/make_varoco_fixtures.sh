#!/usr/bin/env bash
# Regenerate tests/data/varoco/: small varoco-export outputs used to prove that this tool, run on
# a `--enable-qc` masked export plus its companion Parquet files, reports the same summaries as
# on the unmasked export of the same region and samples.
#
# The data is SYNTHETIC: scripts/synth_gvcfs.py writes seeded GATK-style gVCFs for samples named
# SYN0001.., `varoco` ingests them into a store, and `varoco-export` exports that store, so the
# files are what the real tools write but no real person is in them. These files are committed:
# the script refuses any store whose sample names are not all SYNnnnn.
#
# Usage: scripts/make_varoco_fixtures.sh <glnexus-rust repo> [store=synthetic] [contig=chr19] \
#                                        [region=chr19:100000-160000] [keep_step=3]
#   store=synthetic builds the store from synth_gvcfs.py output (SYNTH_SAMPLES=300,
#   SYNTH_SEED=20261122); a path reuses a store built that way.
#
# The release the fixtures must match (varoco 0.4.0) is built from commit $VAROCO_COMMIT in a
# temporary `git worktree` of <repo> with its own CARGO_TARGET_DIR, so the repo's working tree,
# branch and target/ are never touched. Set FIXTURE_CARGO_TARGET_DIR to reuse a build cache
# between runs, or VAROCO_BIN_DIR to a directory holding varoco and varoco-export already built at
# $VAROCO_COMMIT (checked against `varoco-export --version`). The script is idempotent: it
# recreates tests/data/varoco/ from scratch, and it exits non-zero unless every assertion on its
# own output holds. Reruns are byte-identical except masked.sav and unmasked.sav, whose files
# carry a random 16-byte file ID (their content is identical).
set -euo pipefail

VAROCO_COMMIT=${VAROCO_COMMIT:-39cf50a}
SYNTH_SAMPLES=${SYNTH_SAMPLES:-300}
SYNTH_SEED=${SYNTH_SEED:-20261122}
repo=${1:?usage: $0 <glnexus-rust repo> [store] [contig] [region] [keep_step]}
store=${2:-synthetic}
contig=${3:-chr19}
region=${4:-chr19:100000-160000}
keep_step=${5:-3}

here=$(cd "$(dirname "$0")/.." && pwd)
repo=$(cd "$repo" && pwd)
case $store in synthetic|/*) ;; *) store="$repo/$store" ;; esac
out="$here/tests/data/varoco"
libs=/usr/lib/x86_64-linux-gnu

work=$(mktemp -d)
wt="$work/wt"
cleanup() {
    git -C "$repo" worktree remove --force "$wt" >/dev/null 2>&1 || true
    git -C "$repo" worktree prune >/dev/null 2>&1 || true
    rm -rf "$work"
}
trap cleanup EXIT

# LD_LIBRARY_PATH only on the commands that need it: bcftools dies with `undefined symbol:
# bcf_format_gt_v2` without the multiarch dir, and varoco-export spawns bcftools itself. Never
# export it globally -- it breaks pyarrow/duckdb.
bcf() { LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" bcftools "$@"; }
vex() { LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" "$bin" "$@"; }
py() { uvx --quiet --from duckdb python -I "$@"; }
die() { echo "FAIL: $*" >&2; exit 1; }

# ---- build varoco-export at the pinned commit in a throwaway worktree -----------------------
if [ -n "${VAROCO_BIN_DIR:-}" ]; then
    # Binaries already built at $VAROCO_COMMIT (a path change makes cargo rebuild the workspace).
    bindir=$(cd "$VAROCO_BIN_DIR" && pwd)
    echo "== using varoco and varoco-export from $bindir"
else
    echo "== building varoco and varoco-export at $VAROCO_COMMIT"
    git -C "$repo" worktree add --detach "$wt" "$VAROCO_COMMIT" >/dev/null
    tgt=${FIXTURE_CARGO_TARGET_DIR:-$work/target}
    (cd "$wt" && CARGO_TARGET_DIR="$tgt" cargo build --release -p varoco --bin varoco \
        -p glnexus-export --bin varoco-export 2>&1 | tail -2)
    bindir="$tgt/release"
fi
bin="$bindir/varoco-export"
[ -x "$bin" ] || die "no varoco-export in $bindir"
[ -x "$bindir/varoco" ] || die "no varoco in $bindir"
ver=$(vex --version 2>/dev/null | head -1)
echo "$ver"
[[ $ver == *"($VAROCO_COMMIT "* ]] || die "varoco-export is not built from $VAROCO_COMMIT: $ver"

# ---- synthetic store -------------------------------------------------------------------------
if [ "$store" = synthetic ]; then
    echo "== synthetic gVCFs ($SYNTH_SAMPLES samples, seed $SYNTH_SEED) and store"
    python3 -I "$here/scripts/synth_gvcfs.py" "$work/gvcfs" --samples "$SYNTH_SAMPLES" \
        --seed "$SYNTH_SEED" --keep-step "$keep_step" --contig "$contig"
    LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" xargs -P "$(nproc)" -I{} sh -c 'bgzip -f "$1" && tabix -p vcf "$1.gz"' _ {} \
        < <(sed 's/\.gz$//' "$work/gvcfs/gvcf-list.txt")
    printf '%s\t99000\t161000\n' "$contig" > "$work/store.bed"
    store="$work/store"
    # The flags validate_sharding_5k.sh builds t_base with: --row-group-mib 0 keeps one row
    # group per bucket, so the export below can split the store into 3 shards.
    LD_LIBRARY_PATH="$libs:${LD_LIBRARY_PATH:-}" "$bindir/varoco" \
        --gvcf-list "$work/gvcfs/gvcf-list.txt" --bed "$work/store.bed" --required-dp 1 \
        --genotyper streaming --mem-gbytes 1 --row-group-mib 0 --liftover-fields \
        --output-dir "$store" > "$work/store.log" 2>&1 || { tail -20 "$work/store.log" >&2; die "varoco ingest failed"; }
fi
[ -f "$store/sample_map.parquet" ] || die "no sample_map.parquet in $store"
[ -f "$store/format_fields.parquet" ] || die "no format_fields.parquet in $store"
# The fixtures are committed: never from a store with real sample names in it.
nonsyn=$(py - "$store/sample_map.parquet" <<'PY'
import sys, duckdb
print(duckdb.sql(f"select count(*) from '{sys.argv[1]}' where not regexp_full_match(sample_name, 'SYN[0-9]+')").fetchall()[0][0])
PY
)
[ "$nonsyn" -eq 0 ] || die "$store has $nonsyn sample names that are not SYNnnnn: refusing to write committed fixtures from it"

# ---- inputs ----------------------------------------------------------------------------------
rm -rf "$out"
mkdir -p "$out/wrong_chrom"
printf '%s\t258000000\n' "$contig" > "$work/contig.fai"

# keep.txt: every keep_step-th name in sample_idx order, so sample_idx != VCF column index.
py - "$store/sample_map.parquet" "$out/keep.txt" "$keep_step" <<'PY'
import sys, duckdb
sm, dst, step = sys.argv[1], sys.argv[2], int(sys.argv[3])
names = [r[0] for r in duckdb.sql(f"select sample_name from '{sm}' order by sample_idx").fetchall()]
open(dst, "w").write("\n".join(names[::step]) + "\n")
PY
awk 'NR % 2 == 1' "$out/keep.txt" > "$out/keep_subset.txt"
nkeep=$(wc -l < "$out/keep.txt")
echo "== keep.txt: $nkeep samples (step $keep_step); keep_subset.txt: $(wc -l < "$out/keep_subset.txt")"

# pedigree.fam: 10 trios (child, father, mother) from the first 30 names; every individual has
# its own line, parents with 0/0 parents. Layout is the one src/pedigree.rs parses (as in
# test_data/comprehensive_test.fam), tab-separated, 0-based columns:
#   0 sample id | 1 family id | 2 sample id again | 3 father | 4 mother | 5 sex | 6 phenotype
# i.e. awk column 6 is sex, with this project's convention 0 = male, 1 = female. Children alternate.
[ "$nkeep" -ge 30 ] || die "keep.txt has $nkeep < 30 names, cannot build 10 trios"
head -n 30 "$out/keep.txt" | awk -F'\t' 'BEGIN{OFS="\t"}
    { n[NR-1] = $1 }
    END {
        for (k = 0; k < 10; k++) {
            c = n[3*k]; f = n[3*k+1]; m = n[3*k+2]; fam = "FAM" (k+1)
            print f, fam, f, 0, 0, 0, -9
            print m, fam, m, 0, 0, 1, -9
            print c, fam, c, f, m, (k % 2 == 0 ? 0 : 1), -9
        }
    }' > "$out/pedigree.fam"
# Assertions against what the parser needs: 30 rows x 7 columns, every id (col 1) is a keep.txt
# sample, sex (col 6) in {0,1}, and exactly the 10 expected child-father-mother trios.
[ "$(wc -l < "$out/pedigree.fam")" -eq 30 ] || die "pedigree.fam is not 30 rows"
[ "$(awk -F'\t' '{print NF}' "$out/pedigree.fam" | sort -u | tr '\n' ' ')" = "7 " ] || die "pedigree.fam rows are not all 7 columns"
[ "$(awk -F'\t' '$6 != 0 && $6 != 1' "$out/pedigree.fam" | wc -l)" -eq 0 ] || die "pedigree.fam column 6 (sex) not in {0,1}"
[ "$(awk -F'\t' '$1 != $3' "$out/pedigree.fam" | wc -l)" -eq 0 ] || die "pedigree.fam col 1 != col 3"
[ "$(awk -F'\t' 'NR==FNR{k[$1]=1; next} !($1 in k)' "$out/keep.txt" "$out/pedigree.fam" | wc -l)" -eq 0 ] \
    || die "pedigree.fam has an id (column 1) that is not in keep.txt"
trios=$(awk -F'\t' 'NR==FNR{s[$1]=$6; next} $4 != "0" && $5 != "0" && ($4 in s) && ($5 in s) && s[$4]==0 && s[$5]==1 {n++} END{print n+0}' \
    "$out/pedigree.fam" "$out/pedigree.fam")
[ "$trios" -eq 10 ] || die "pedigree.fam has $trios child-father(male)-mother(female) trios, expected 10"
[ "$(awk -F'\t' '$4 == "0" && $5 == "0"' "$out/pedigree.fam" | wc -l)" -eq 20 ] || die "expected 20 founders (parents) in pedigree.fam"
echo "== pedigree.fam: 30 individuals, $trios trios, sex column 6 in {0,1}"

# ---- exports ---------------------------------------------------------------------------------
common=(-i "$store" --contig "$contig" --format vcf --fai "$work/contig.fai" --liftover-fields
        --regions "$region" --samples-file "$out/keep.txt")

echo "== unmasked export"
vex "${common[@]}" -o "$out/unmasked.vcf.gz"
echo "== masked sharded export (3 shards)"
for i in 0 1 2; do
    vex "${common[@]}" --enable-qc --shards 3 --shard-id "$i" -o "$work/shard_$i.vcf.gz"
    [ -f "$work/shard_$i.vcf.gz.qc.parquet" ] || die "shard $i wrote no companion"
    mv "$work/shard_$i.vcf.gz.qc.parquet" "$out/masked.vcf.gz.shard_$i.qc.parquet"
done
bcf concat --naive -Oz -o "$out/masked.vcf.gz" "$work"/shard_0.vcf.gz "$work"/shard_1.vcf.gz "$work"/shard_2.vcf.gz
echo "== masked single export"
vex "${common[@]}" --enable-qc -o "$out/masked_single.vcf.gz"
[ -f "$out/masked_single.vcf.gz.qc.parquet" ] || die "single export wrote no companion"
echo "== masked, RNC stripped"
bcf annotate --no-version -x FORMAT/RNC -Oz -o "$out/masked_no_rnc.vcf.gz" "$out/masked.vcf.gz"

for f in unmasked masked masked_single masked_no_rnc; do
    bcf index -f "$out/$f.vcf.gz"
done
cp "$store/sample_map.parquet" "$out/sample_map.parquet"
# Header-only SAV files (no records, the keep_subset.txt samples) for the SAV header tests: the
# masked one keeps ##varoco_exportQC, which the SAV path must reject.
for f in masked unmasked; do
    sav import --phasing none -I "$out/keep_subset.txt" -r "$contig:1-2" "$out/$f.vcf.gz" "$out/$f.sav"
done

# ---- VCF-side assertions ---------------------------------------------------------------------
hdr=$(bcf view -h "$out/masked.vcf.gz" | grep -c '^##varoco_exportQC=min_dp=10,min_gq=20$' || true)
[ "$hdr" -eq 1 ] || die "masked.vcf.gz header lacks ##varoco_exportQC=min_dp=10,min_gq=20"
[ "$(bcf view -h "$out/unmasked.vcf.gz" | grep -c '^##varoco_exportQC' || true)" -eq 0 ] \
    || die "unmasked.vcf.gz unexpectedly carries ##varoco_exportQC"
n_unm=$(bcf view -H "$out/unmasked.vcf.gz" | wc -l)
n_msk=$(bcf view -H "$out/masked.vcf.gz" | wc -l)
n_sgl=$(bcf view -H "$out/masked_single.vcf.gz" | wc -l)
[ "$n_unm" -gt 0 ] || die "unmasked export is empty"
[ "$n_unm" -eq "$n_msk" ] || die "record count unmasked=$n_unm masked=$n_msk"
[ "$n_msk" -eq "$n_sgl" ] || die "record count masked=$n_msk masked_single=$n_sgl"
for f in masked masked_single masked_no_rnc; do
    cmp <(bcf query -l "$out/unmasked.vcf.gz") <(bcf query -l "$out/$f.vcf.gz") \
        || die "sample list of $f differs from unmasked"
done
cmp <(bcf query -l "$out/unmasked.vcf.gz") "$out/keep.txt" || die "VCF samples differ from keep.txt"
# (no `grep -q`/`head` on a bcftools pipe: SIGPIPE + pipefail would fail the check spuriously)
fmt_norn=$(bcf query -f '%FORMAT\n' "$out/masked_no_rnc.vcf.gz" | sort -u)
fmt_msk=$(bcf query -f '%FORMAT\n' "$out/masked.vcf.gz" | sort -u)
[[ $fmt_norn != *RNC* ]] || die "masked_no_rnc still has FORMAT/RNC: $fmt_norn"
[[ $fmt_msk == *RNC* ]] || die "masked has no FORMAT/RNC: $fmt_msk"
echo "== records: unmasked=$n_unm masked=$n_msk masked_single=$n_sgl samples=$nkeep"

# Record keys of the masked VCF in file order, for the R2 consecutive-run check.
bcf query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$out/masked.vcf.gz" | awk -F'\t' 'BEGIN{OFS="\t"}{print NR,$0}' > "$work/records.tsv"

# ---- companion-side assertions + derived fixtures -------------------------------------------
cat > "$work/finalize.py" <<'PY'
import sys, duckdb

out, work, contig, nkeep = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
c = duckdb.connect()
KV = ("varoco.version", "varoco.qc.min_dp", "varoco.qc.min_gq")
MIN_SITES = 150      # distinct sites per shard
R2_RUN = 100         # consecutive masked-with-both-alleles-called records in shard 2


def fail(msg):
    print("FAIL: " + msg, file=sys.stderr)
    sys.exit(1)


def kv(path):
    rows = c.execute(f"select key::varchar, value::varchar from parquet_kv_metadata('{path}')").fetchall()
    return {k: v for k, v in rows if k in KV}


def types(path):
    return c.execute(
        f"select name, converted_type, type from parquet_schema('{path}') where type is not null"
    ).fetchall()


def shard(i):
    return f"{out}/masked.vcf.gz.shard_{i}.qc.parquet"


# --- per-shard stats -------------------------------------------------------------------------
stats = []
for i in range(3):
    p = shard(i)
    n, sites, lo, hi, half, mx = c.execute(
        f"select count(*), count(distinct (chrom,pos,ref,alt)), min(pos), max(pos),"
        f" sum((gt_before like '%.%')::int), max(sample_idx) from '{p}'"
    ).fetchone()
    print(f"shard {i}: rows={n} distinct_sites={sites} pos={lo}-{hi} half_calls={half} max_sample_idx={mx}")
    if sites < MIN_SITES:
        fail(f"shard {i} has {sites} < {MIN_SITES} distinct sites")
    if set(kv(p)) != set(KV):
        fail(f"shard {i} companion lacks KV metadata: {kv(p)}")
    stats.append((n, sites, lo, hi, half, mx))
for i in range(2):
    if not stats[i][3] < stats[i + 1][2]:
        fail(f"shard {i} span overlaps shard {i + 1}")
all_rows = f"(select * from '{shard(0)}' union all select * from '{shard(1)}' union all select * from '{shard(2)}')"
half_total = c.execute(f"select count(*) from {all_rows} where gt_before like '%.%'").fetchone()[0]
if half_total < 1:
    fail("no masked half-call (gt_before containing '.')")
max_idx = c.execute(f"select max(sample_idx) from {all_rows}").fetchone()[0]
if not max_idx > nkeep - 1:
    fail(f"max sample_idx {max_idx} is not > {nkeep - 1}: sample_idx would equal the VCF column")
print(f"half_calls_total={half_total} max_sample_idx={max_idx} (> {nkeep - 1})")

# --- single-export companion holds exactly the union of the shard companions ---------------------
single = f"{out}/masked_single.vcf.gz.qc.parquet"
n_single = c.execute(f"select count(*) from '{single}'").fetchone()[0]
n_union = sum(s[0] for s in stats)
diff = c.execute(
    f"select count(*) from ((select * from '{single}' except select * from {all_rows}) "
    f"union all (select * from {all_rows} except select * from '{single}'))"
).fetchone()[0]
if n_single != n_union or diff != 0:
    fail(f"masked_single companion rows={n_single} != shard union rows={n_union} (diff {diff})")
print(f"masked_single companion rows={n_single} == shard union")

# --- R2: >= 100 consecutive masked-VCF records in shard 2's span, each with a masked cell whose
# gt_before has both alleles called (Task 10's "missing last shard" 100-consecutive-sites stop) ---
lo2, hi2 = stats[2][2], stats[2][3]
run = c.execute(
    f"""
    with rec as (
        select * from read_csv('{work}/records.tsv', delim='\t', header=false,
               columns={{'n':'BIGINT','chrom':'VARCHAR','pos':'UINTEGER','ref':'VARCHAR','alt':'VARCHAR'}})
        where pos between {lo2} and {hi2}),
    good as (select distinct chrom, pos, ref, alt from '{shard(2)}' where gt_before not like '%.%'),
    flagged as (
        select rec.n, (good.pos is not null) as ok
        from rec left join good using (chrom, pos, ref, alt)),
    grp as (
        select n, ok, n - row_number() over (partition by ok order by n) as g from flagged)
    select coalesce(max(len), 0) from (select count(*) as len from grp where ok group by g)
    """
).fetchone()[0]
print(f"R2: longest run of consecutive masked records with a both-alleles-called masked cell "
      f"in shard 2 span = {run} (need >= {R2_RUN})")
if run < R2_RUN:
    fail(f"R2 run {run} < {R2_RUN}: enlarge the sample subset or the region")

# --- boundary_region: last masked site of shard 0 .. first of shard 1, +-2 kb -------------------
b_lo, b_hi = stats[0][3] - 2000, stats[1][2] + 2000
with open(f"{out}/boundary_region", "w") as f:
    f.write(f"{contig}:{max(b_lo, 1)}-{b_hi}\n")
print(f"boundary_region: {contig}:{max(b_lo, 1)}-{b_hi}")

# --- derived: wrong_chrom companion (chrom -> chr20), KV metadata + column types preserved -------
src = shard(0)
dst = f"{out}/wrong_chrom/masked.vcf.gz.shard_0.qc.parquet"
wrong = "chr20" if contig != "chr20" else "chr21"
kv_sql = ", ".join(f"'{k}': '{v}'" for k, v in kv(src).items())
c.execute(
    f"copy (select '{wrong}'::varchar as chrom, * exclude (chrom) from '{src}') to '{dst}' "
    f"(format parquet, compression zstd, kv_metadata {{{kv_sql}}})"
)
if kv(dst) != kv(src):
    fail(f"wrong_chrom KV metadata {kv(dst)} != source {kv(src)}")
if types(dst) != types(src):
    # column order must also match the companion schema
    fail(f"wrong_chrom schema {types(dst)} != source {types(src)}")
if c.execute(f"select count(*) from '{dst}' where chrom <> '{wrong}'").fetchone()[0] != 0:
    fail("wrong_chrom still has original chrom values")
if c.execute(f"select count(*) from '{dst}'").fetchone()[0] != stats[0][0]:
    fail("wrong_chrom row count differs from shard 0")
print(f"wrong_chrom: {stats[0][0]} rows, chrom={wrong}, KV keys {sorted(kv(dst))}, schema preserved")

# --- derived: sample_map_shuffled (names permuted; sample_idx kept) ------------------------------
sm = f"{out}/sample_map.parquet"
c.execute(
    f"""copy (
        with m as (select sample_idx, sample_name, row_number() over (order by sample_idx) - 1 as r from '{sm}'),
             n as (select count(*) as c from m)
        select a.sample_idx, b.sample_name from m a, n, m b where b.r = (a.r * 7 + 1) % n.c
        order by a.sample_idx) to '{out}/sample_map_shuffled.parquet' (format parquet, compression zstd)"""
)
total, dist_names, moved = c.execute(
    f"select count(*), count(distinct s.sample_name), sum((s.sample_name <> o.sample_name)::int) "
    f"from '{out}/sample_map_shuffled.parquet' s join '{sm}' o using (sample_idx)"
).fetchone()
if not (total == c.execute(f"select count(*) from '{sm}'").fetchone()[0] == dist_names and moved > 0):
    fail(f"sample_map_shuffled is not a non-trivial permutation (rows={total} distinct={dist_names} moved={moved})")
if [r[:2] for r in types(f"{out}/sample_map_shuffled.parquet")] != [r[:2] for r in types(sm)]:
    fail("sample_map_shuffled column types differ from sample_map")
# wrong_sample_map_fails needs every VCF sample's sample_idx to carry a name outside the VCF,
# whichever companion row the run meets first (7r+1 moves r = 0 mod keep_step off the keep set).
kept_ok = c.execute(
    f"""with keep as (select column0 as name from read_csv('{out}/keep.txt', header=false))
        select count(*), sum((s.sample_name not in (select name from keep))::int)
        from '{sm}' o join '{out}/sample_map_shuffled.parquet' s using (sample_idx)
        where o.sample_name in (select name from keep)"""
).fetchone()
if kept_ok[0] != nkeep or kept_ok[1] != nkeep:
    fail(f"sample_map_shuffled maps {nkeep - (kept_ok[1] or 0)} of {kept_ok[0]} VCF samples onto VCF names")
print(f"sample_map_shuffled: {total} rows, {moved} names moved, all {nkeep} VCF samples renamed outside the VCF")
PY
py "$work/finalize.py" "$out" "$work" "$contig" "$nkeep"

# ---- size budget -----------------------------------------------------------------------------
bytes=$(du -sb "$out" | cut -f1)
echo "== fixture size: $bytes bytes ($(du -sh "$out" | cut -f1))"
[ "$bytes" -lt $((30 * 1024 * 1024)) ] || die "fixtures are $bytes bytes, >= 30 MB: shrink the region"

# Every fixture the brief lists must exist.
for f in unmasked.vcf.gz unmasked.vcf.gz.csi masked.vcf.gz masked.vcf.gz.csi \
         masked.vcf.gz.shard_0.qc.parquet masked.vcf.gz.shard_1.qc.parquet masked.vcf.gz.shard_2.qc.parquet \
         masked_single.vcf.gz masked_single.vcf.gz.csi masked_single.vcf.gz.qc.parquet \
         masked_no_rnc.vcf.gz masked_no_rnc.vcf.gz.csi wrong_chrom/masked.vcf.gz.shard_0.qc.parquet \
         sample_map.parquet sample_map_shuffled.parquet keep.txt keep_subset.txt pedigree.fam boundary_region \
         masked.sav unmasked.sav; do
    [ -s "$out/$f" ] || die "missing fixture $f"
done
echo "== OK: all fixture checks passed"
