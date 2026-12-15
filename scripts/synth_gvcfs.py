#!/usr/bin/env python3
"""Write synthetic GATK HaplotypeCaller-style gVCFs for the varoco test fixtures.

No real person is in the output: the reference sequence, the sites, the allele frequencies, the
genotypes, the depths and the qualities all come from a seeded random generator, and the
samples are named SYN0001, SYN0002, ... The same arguments always write the same files.

The data is shaped to exercise what tests/data/varoco needs from a varoco store:
  * reference blocks (<NON_REF>, END, MIN_DP) between variant records, with a share of
    low-depth and low-GQ blocks, so the export's QC (min_dp 10, min_gq 20) masks 0/0 calls;
  * SNPs, insertions, deletions and two-ALT sites, with each sample listing only the ALT
    alleles it carries, so varoco has to unify alleles;
  * deletions that span a later SNP, so some samples lose an allele (half-calls) and some
    carry both records (overlapping variants);
  * low-depth cells on variant records, so called genotypes are masked as well;
  * trios that follow inheritance, laid out where make_varoco_fixtures.sh picks its pedigree.

Usage: synth_gvcfs.py OUT_DIR [--samples 300] [--seed 20261122] [--keep-step 3] ...
Writes OUT_DIR/SYNnnnn.g.vcf (uncompressed) and OUT_DIR/gvcf-list.txt; the caller bgzips and
indexes them. Standard library only.
"""

import argparse
import math
import os
import random

BASES = "ACGT"
CONTIG_LENGTH = 58617616  # chr19 in GRCh38; only the header uses it


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out_dir")
    p.add_argument("--samples", type=int, default=300)
    p.add_argument("--seed", type=int, default=20261122)
    p.add_argument("--contig", default="chr19")
    p.add_argument("--start", type=int, default=99001, help="first base the gVCFs cover (1-based)")
    p.add_argument("--end", type=int, default=161000, help="last base the gVCFs cover (1-based)")
    p.add_argument("--sites-from", type=int, default=100020, help="first variant site position")
    p.add_argument("--sites-to", type=int, default=159980, help="last variant site position")
    p.add_argument("--mean-gap", type=float, default=30.0, help="mean distance between sites")
    p.add_argument(
        "--keep-step", type=int, default=3,
        help="make_varoco_fixtures.sh keep_step: its 10 trios use keep names 0..29, i.e. "
             "sample_idx (3k)*step (child), (3k+1)*step (father), (3k+2)*step (mother)")
    p.add_argument("--trios", type=int, default=10)
    return p.parse_args()


# ---- sites ---------------------------------------------------------------------------------


def draw_af(rng):
    u = rng.random()
    if u < 0.5:
        return 10 ** rng.uniform(-2.5, -1.3)  # rare: 0.3% .. 5%
    if u < 0.85:
        return rng.uniform(0.05, 0.3)
    return rng.uniform(0.3, 0.8)


def random_seq(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def other_base(rng, b):
    return rng.choice([x for x in BASES if x != b])


def make_sites(rng, ref, args):
    """Returns a sorted list of sites: dict(pos, ref, alts, afs, low, cluster)."""
    def refseq(pos, n):
        return ref[pos - args.start: pos - args.start + n]

    sites = []
    pos = args.sites_from
    while True:
        pos += max(10, int(rng.expovariate(1.0 / args.mean_gap)))
        if pos > args.sites_to:
            break
        low = rng.random() < 0.05  # a poorly covered site: most cells low depth
        u = rng.random()
        if u < 0.03 and pos + 12 <= args.sites_to:
            # Overlap cluster: a deletion at pos and a SNP inside it.
            dlen = rng.randint(6, 10)
            r = refseq(pos, dlen)
            sites.append(dict(pos=pos, ref=r, alts=[r[0]], afs=[rng.uniform(0.05, 0.35)], low=low, cluster=True))
            spos = pos + rng.randint(2, dlen - 2)
            b = refseq(spos, 1)
            sites.append(dict(pos=spos, ref=b, alts=[other_base(rng, b)], afs=[rng.uniform(0.05, 0.35)],
                              low=low, cluster=True))
            pos = pos + dlen
            continue
        if u < 0.78:
            b = refseq(pos, 1)
            sites.append(dict(pos=pos, ref=b, alts=[other_base(rng, b)], afs=[draw_af(rng)], low=low, cluster=False))
        elif u < 0.87:
            b = refseq(pos, 1)
            sites.append(dict(pos=pos, ref=b, alts=[b + random_seq(rng, rng.randint(1, 6))], afs=[draw_af(rng)],
                              low=low, cluster=False))
        elif u < 0.95:
            r = refseq(pos, rng.randint(2, 8))
            sites.append(dict(pos=pos, ref=r, alts=[r[0]], afs=[draw_af(rng)], low=low, cluster=False))
            pos += len(r)
        else:
            b = refseq(pos, 1)
            a1 = other_base(rng, b)
            a2 = rng.choice([x for x in BASES if x not in (b, a1)])
            af1 = draw_af(rng)
            sites.append(dict(pos=pos, ref=b, alts=[a1, a2], afs=[af1, af1 * rng.uniform(0.1, 0.6)], low=low,
                              cluster=False))
    return sites


# ---- genotypes -----------------------------------------------------------------------------


def draw_allele(rng, afs):
    u = rng.random()
    acc = 0.0
    for i, af in enumerate(afs):
        acc += af
        if u < acc:
            return i + 1
    return 0


def make_genotypes(rng, sites, n, trios):
    """genotypes[site][sample] = (a, b) allele indices into [REF] + alts."""
    child_of = {c: (f, m) for c, f, m in trios}
    out = []
    for s in sites:
        g = [None] * n
        for i in range(n):
            if i not in child_of:
                g[i] = (draw_allele(rng, s["afs"]), draw_allele(rng, s["afs"]))
        for c, (f, m) in child_of.items():
            a = g[f][rng.randrange(2)]
            b = g[m][rng.randrange(2)]
            if rng.random() < 0.002:  # a de novo or genotyping error now and then
                a = draw_allele(rng, s["afs"])
            g[c] = (a, b)
        out.append(g)
    return out


# ---- records ---------------------------------------------------------------------------------


def binomial(rng, n, p):
    return sum(rng.random() < p for _ in range(n))


def genotype_order(n_alleles):
    """VCF PL order: (j, k) with j <= k, index k*(k+1)/2 + j."""
    return [(j, k) for k in range(n_alleles) for j in range(k + 1)]


def pls(ad, n_alleles, err=0.01):
    order = genotype_order(n_alleles)
    ll = []
    for j, k in order:
        total = 0.0
        for x, count in enumerate(ad):
            if count == 0:
                continue
            pj = 1 - err if x == j else err / (n_alleles - 1)
            pk = 1 - err if x == k else err / (n_alleles - 1)
            total += count * math.log10(0.5 * (pj + pk))
        ll.append(total)
    best = max(ll)
    return order, [int(round(-10 * (v - best))) for v in ll]


def cell_depth(rng, mean, low_site):
    if low_site and rng.random() < 0.7:
        return rng.randint(2, 9)
    if rng.random() < 0.06:
        return rng.randint(2, 9)
    return max(1, int(round(rng.gauss(mean, mean * 0.25))))


def variant_record(rng, contig, site, gt, mean_depth):
    carried = sorted({a for a in gt if a != 0})
    alleles = [site["ref"]] + [site["alts"][a - 1] for a in carried] + ["<NON_REF>"]
    local = {0: 0}
    for i, a in enumerate(carried):
        local[a] = i + 1
    la, lb = local[gt[0]], local[gt[1]]
    dp = cell_depth(rng, mean_depth, site["low"])
    ad = [0] * len(alleles)
    if la == lb:
        err = binomial(rng, dp, 0.02)
        ad[la] = dp - err
        ad[0 if la != 0 else 1] += err
    else:
        n_a = binomial(rng, dp, rng.uniform(0.35, 0.65))
        ad[la] += n_a
        ad[lb] += dp - n_a
    order, pl = pls(ad, len(alleles))
    best = min(range(len(pl)), key=lambda i: pl[i])
    gq = min(99, sorted(pl)[1])
    if rng.random() < 0.03:  # ambiguous locus: decent depth, poor GQ
        gq = rng.randint(1, 19)
    call = order[best]
    qual = round(max(0.0, pl[0] - 8.4), 2) if call != (0, 0) else 0
    fwd = [binomial(rng, x, 0.5) for x in ad[:2]]
    sb = [fwd[0], ad[0] - fwd[0], fwd[1], ad[1] - fwd[1]]
    mleac = ",".join(["1"] * len(carried) + ["0"])
    info = f"DP={dp};MLEAC={mleac};RAW_MQandDP={dp * 3600},{dp}"
    fmt = f"{call[0]}/{call[1]}:{','.join(map(str, ad))}:{dp}:{gq}:{','.join(map(str, pl))}:{','.join(map(str, sb))}"
    return (f"{contig}\t{site['pos']}\t.\t{site['ref']}\t{','.join(alleles[1:])}\t{qual}\t.\t{info}"
            f"\tGT:AD:DP:GQ:PL:SB\t{fmt}")


def ref_blocks(rng, contig, ref, start_coord, lo, hi, mean_depth, low_positions):
    """Reference blocks covering [lo, hi] (1-based, inclusive), with an occasional gap."""
    lines = []
    pos = lo
    while pos <= hi:
        length = min(hi - pos + 1, max(1, int(rng.expovariate(1 / 25.0))))
        end = pos + length - 1
        if rng.random() < 0.003:  # no coverage at all: a gap, i.e. a missing call
            pos = end + 1
            continue
        low = any(p in low_positions for p in range(pos, end + 1))
        if (low and rng.random() < 0.7) or rng.random() < 0.06:
            min_dp = rng.randint(2, 9)
        else:
            min_dp = max(1, int(round(rng.gauss(mean_depth, mean_depth * 0.25))))
        dp = min_dp + rng.randint(0, 4)
        gq = min(99, max(0, int(3 * min_dp + rng.gauss(0, 4))))
        if rng.random() < 0.03:
            gq = rng.randint(1, 19)
        base = ref[pos - start_coord]
        lines.append(
            f"{contig}\t{pos}\t.\t{base}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL"
            f"\t0/0:{dp}:{gq}:{min_dp}:0,{gq},{gq * 10 + rng.randint(0, 200)}"
        )
        pos = end + 1
    return lines


HEADER = """##fileformat=VCFv4.2
##source=synth_gvcfs.py (synthetic data, no real samples)
##ALT=<ID=NON_REF,Description="Represents any possible alternative allele at this location">
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowQual,Description="Low quality">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">
##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">
##INFO=<ID=MLEAC,Number=A,Type=Integer,Description="Maximum likelihood expectation (MLE) for the allele counts">
##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description="Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation.">
##contig=<ID={contig},length={length}>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}
"""


def main():
    args = parse_args()
    rng = random.Random(args.seed)
    os.makedirs(args.out_dir, exist_ok=True)
    ref = random_seq(rng, args.end - args.start + 1)
    sites = make_sites(rng, ref, args)
    step = args.keep_step
    trios = [(3 * k * step, (3 * k + 1) * step, (3 * k + 2) * step) for k in range(args.trios)]
    if trios and trios[-1][2] >= args.samples:
        raise SystemExit(f"{args.samples} samples are too few for {args.trios} trios at keep step {step}")
    genotypes = make_genotypes(rng, sites, args.samples, trios)
    low_positions = {s["pos"] + i for s in sites if s["low"] for i in range(len(s["ref"]))}

    names = [f"SYN{i + 1:04d}" for i in range(args.samples)]
    paths = []
    for idx, name in enumerate(names):
        srng = random.Random(f"{args.seed}:{name}")
        mean_depth = srng.uniform(18, 45)
        lines = []
        cursor = args.start  # next base that still needs a record
        for s, g in zip(sites, genotypes):
            gt = g[idx]
            end = s["pos"] + len(s["ref"]) - 1
            if gt == (0, 0):
                continue
            if s["pos"] < cursor:
                # Inside this sample's previous deletion: keep both records (overlapping
                # variants) for half of these, drop the second record for the rest (lost allele).
                if srng.random() < 0.5:
                    lines.append(variant_record(srng, args.contig, s, gt, mean_depth))
                continue
            lines.extend(ref_blocks(srng, args.contig, ref, args.start, cursor, s["pos"] - 1, mean_depth, low_positions))
            lines.append(variant_record(srng, args.contig, s, gt, mean_depth))
            cursor = end + 1
        lines.extend(ref_blocks(srng, args.contig, ref, args.start, cursor, args.end, mean_depth, low_positions))
        path = os.path.join(args.out_dir, f"{name}.g.vcf")
        with open(path, "w") as f:
            f.write(HEADER.format(contig=args.contig, length=CONTIG_LENGTH, sample=name))
            f.write("\n".join(lines) + "\n")
        paths.append(path)

    with open(os.path.join(args.out_dir, "gvcf-list.txt"), "w") as f:
        f.write("\n".join(p + ".gz" for p in paths) + "\n")
    n_cluster = sum(s["cluster"] for s in sites)
    print(f"wrote {len(paths)} gVCFs: {len(sites)} sites ({n_cluster} in deletion/SNP overlap clusters), "
          f"{len(trios)} trios, seed {args.seed}")


if __name__ == "__main__":
    main()
