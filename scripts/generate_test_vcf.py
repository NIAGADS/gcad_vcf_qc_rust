#!/usr/bin/env python3
"""
Generate comprehensive test VCF file for gcad_vcf_qc_rust testing.

This script creates a VCF file with all possible variant scenarios that the
QC tool checks, including:
- Variant types (SNV, indel, multiallelic, mixed)
- Depth/quality permutations (pass, fail DP, fail GQ, missing, high depth)
- Mendelian inheritance patterns (trios, duos, errors)
- Singletons, doubletons, private doubletons
- Ti/Tv transitions and transversions
- Call rate scenarios
- Monomorphic variants
- Compound heterozygotes
- Various allele frequencies

Autosomal variants only (chrX is TODO).
"""

import argparse
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from typing import Optional


@dataclass
class Sample:
    """Sample metadata."""
    id: str
    family: str
    father: str
    mother: str
    sex: int  # 0=male, 1=female, -9=unknown
    affected: int  # 1=unaffected, 2=affected


# Define test samples: 2 trios + 2 unrelated
SAMPLES = [
    # Trio 1: FAM001
    Sample("FATHER1", "FAM001", "0", "0", 0, 1),
    Sample("MOTHER1", "FAM001", "0", "0", 1, 1),
    Sample("CHILD1", "FAM001", "FATHER1", "MOTHER1", 0, 2),
    # Trio 2: FAM002
    Sample("FATHER2", "FAM002", "0", "0", 0, 1),
    Sample("MOTHER2", "FAM002", "0", "0", 1, 1),
    Sample("CHILD2", "FAM002", "FATHER2", "MOTHER2", 1, 2),
    # Duo: FAM003 (mother only)
    Sample("MOTHER3", "FAM003", "0", "0", 1, 1),
    Sample("CHILD3", "FAM003", "0", "MOTHER3", 0, 2),
    # Unrelated samples for singleton/doubleton testing
    Sample("UNREL1", "FAM004", "0", "0", 0, 1),
    Sample("UNREL2", "FAM005", "0", "0", 1, 1),
    Sample("UNREL3", "FAM006", "0", "0", 0, 1),
    Sample("UNREL4", "FAM007", "0", "0", 1, 1),
]


def generate_header(samples: list[Sample]) -> str:
    """Generate VCF header."""
    lines = [
        "##fileformat=VCFv4.2",
        "##fileDate=20241222",
        '##source=generate_test_vcf.py',
        '##reference=GRCh38',
        '##contig=<ID=chr1,length=248956422>',
        '##contig=<ID=chr2,length=242193529>',
        '##contig=<ID=chr3,length=198295559>',
        '##contig=<ID=chr22,length=50818468>',
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">',
        '##INFO=<ID=TEST_CASE,Number=1,Type=String,Description="Test case category">',
        '##INFO=<ID=EXPECTED,Number=1,Type=String,Description="Expected behavior">',
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Low quality variant">',
        '##FILTER=<ID=HighDP,Description="High depth variant">',
        '##FILTER=<ID=LowGQ,Description="Low genotype quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
    ]
    sample_ids = [s.id for s in samples]
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_ids))
    return "\n".join(lines)


def gt(allele1: int, allele2: int, dp: int = 30, gq: int = 99,
       ad: Optional[list[int]] = None, missing: bool = False,
       phased: bool = False, half_call: Optional[int] = None,
       missing_ad: bool = False, missing_dp: bool = False,
       missing_gq: bool = False) -> str:
    """Generate a genotype field.

    Args:
        allele1, allele2: Allele indices (0=ref, 1=alt1, 2=alt2, etc.)
        dp: Read depth
        gq: Genotype quality
        ad: Allelic depths (auto-calculated if None)
        missing: If True, return fully missing genotype
        phased: If True, use | separator instead of /
        half_call: If 1, first allele is missing (./X); if 2, second is missing (X/.)
        missing_ad: If True, AD field is "."
        missing_dp: If True, DP field is "."
        missing_gq: If True, GQ field is "."
    """
    if missing:
        return "./.:.:.:."

    # Build genotype string
    sep = "|" if phased else "/"
    if half_call == 1:
        gt_str = f".{sep}{allele2}"
    elif half_call == 2:
        gt_str = f"{allele1}{sep}."
    else:
        gt_str = f"{allele1}{sep}{allele2}"

    # Build DP string
    dp_str = "." if missing_dp else str(dp)

    # Build GQ string
    gq_str = "." if missing_gq else str(gq)

    # Build AD string
    if missing_ad:
        ad_str = "."
    else:
        # Auto-calculate AD if not provided
        if ad is None:
            # For half-calls, use the non-missing allele for calculation
            a1 = allele1 if half_call != 1 else 0
            a2 = allele2 if half_call != 2 else 0
            total_alleles = max(a1, a2) + 1
            ad = [0] * total_alleles
            if a1 == a2:
                # Homozygous
                ad[a1] = dp
            else:
                # Heterozygous - split roughly evenly
                ad[a1] = dp // 2
                ad[a2] = dp - dp // 2
        ad_str = ",".join(str(x) for x in ad)

    return f"{gt_str}:{dp_str}:{gq_str}:{ad_str}"


def calculate_ac_an_af(alt: str, genotypes: list[str]) -> tuple[str, int, str]:
    """Calculate AC, AN, AF from genotypes.

    Args:
        alt: ALT field (comma-separated for multiallelic)
        genotypes: List of genotype strings (GT:DP:GQ:AD format)

    Returns:
        Tuple of (AC string, AN int, AF string) for INFO field
    """
    num_alts = len(alt.split(','))
    allele_counts = [0] * num_alts  # Count for each alt allele (1-indexed in GT)
    total_alleles = 0  # AN

    for gt_field in genotypes:
        # Extract GT from the full genotype string
        gt_str = gt_field.split(':')[0]

        # Parse alleles (handle both / and | separators)
        if '|' in gt_str:
            alleles = gt_str.split('|')
        else:
            alleles = gt_str.split('/')

        for allele in alleles:
            if allele == '.':
                # Missing allele, don't count
                continue
            try:
                allele_idx = int(allele)
                total_alleles += 1
                if allele_idx > 0:  # Alt allele (1, 2, 3, ...)
                    if allele_idx <= num_alts:
                        allele_counts[allele_idx - 1] += 1
            except ValueError:
                # Invalid allele, skip
                continue

    # Format AC as comma-separated counts
    ac_str = ','.join(str(c) for c in allele_counts)

    # Format AF as comma-separated frequencies
    if total_alleles > 0:
        af_list = [f"{c / total_alleles:.6g}" for c in allele_counts]
    else:
        af_list = ['0'] * num_alts
    af_str = ','.join(af_list)

    return ac_str, total_alleles, af_str


def variant(chrom: str, pos: int, id_: str, ref: str, alt: str,
            qual: float, filter_: str, info: str, genotypes: list[str]) -> str:
    """Generate a VCF variant line with accurate AC, AN, AF."""
    # Calculate AC, AN, AF from genotypes
    ac_str, an, af_str = calculate_ac_an_af(alt, genotypes)

    # Prepend AC, AN, AF to INFO field
    info_with_stats = f"AC={ac_str};AN={an};AF={af_str};{info}"

    return f"{chrom}\t{pos}\t{id_}\t{ref}\t{alt}\t{qual}\t{filter_}\t{info_with_stats}\tGT:DP:GQ:AD\t" + "\t".join(genotypes)


def generate_variants(samples: list[Sample], force_gq: Optional[int] = None,
                      force_dp: Optional[int] = None,
                      id_suffix: str = "", info_suffix: str = "",
                      start_pos: int = 10000) -> list[str]:
    """Generate all test variant lines.

    Args:
        samples: List of sample metadata
        force_gq: If set, override all GQ values with this value
        force_dp: If set, override all DP values with this value
        id_suffix: Suffix to append to variant IDs
        info_suffix: Suffix to append to TEST_CASE values
        start_pos: Starting position for variants (default 10000)
    """
    variants = []
    pos = start_pos  # Starting position

    # Create a wrapper for gt() that applies force_gq/force_dp if set
    def gt_wrapper(allele1: int, allele2: int, dp: int = 30, gq: int = 99,
                   ad: Optional[list[int]] = None, missing: bool = False,
                   phased: bool = False, half_call: Optional[int] = None,
                   missing_ad: bool = False, missing_dp: bool = False,
                   missing_gq: bool = False) -> str:
        if force_gq is not None and not missing_gq and not missing:
            gq = force_gq
        if force_dp is not None and not missing_dp and not missing:
            dp = force_dp
            # Also adjust AD to match forced DP if AD wasn't explicitly provided
            if ad is None and not missing_ad:
                ad = None  # Let gt() recalculate based on new dp
        return gt(allele1, allele2, dp=dp, gq=gq, ad=ad, missing=missing,
                  phased=phased, half_call=half_call, missing_ad=missing_ad,
                  missing_dp=missing_dp, missing_gq=missing_gq)

    # Use wrapper throughout
    gtf = gt_wrapper

    # Variant wrapper to apply id_suffix and info_suffix
    def var(chrom: str, pos: int, id_: str, ref: str, alt: str,
            qual: float, filter_: str, info: str, genotypes: list[str]) -> str:
        # Apply ID suffix (but not to "." IDs)
        if id_ != "." and id_suffix:
            id_ = id_ + id_suffix
        # Apply info suffix to TEST_CASE
        if info_suffix and "TEST_CASE=" in info:
            info = info.replace("TEST_CASE=", f"TEST_CASE=")
            # Insert suffix before semicolon
            parts = info.split(";")
            new_parts = []
            for part in parts:
                if part.startswith("TEST_CASE="):
                    new_parts.append(part + info_suffix)
                else:
                    new_parts.append(part)
            info = ";".join(new_parts)
        return variant(chrom, pos, id_, ref, alt, qual, filter_, info, genotypes)

    # Helper to increment position
    def next_pos():
        nonlocal pos
        pos += 1000
        return pos

    # ==========================================================================
    # SECTION 1: VARIANT TYPES
    # ==========================================================================

    # 1.1 Simple SNV (biallelic) - Transition A>G
    variants.append(var(
        "chr1", next_pos(), "snv_ti_ag", "A", "G", 500, "PASS",
        "TEST_CASE=SNV_TRANSITION_AG;EXPECTED=Ti_count",
        [gtf(0, 1) for _ in samples]  # All het
    ))

    # 1.2 SNV Transition C>T
    variants.append(var(
        "chr1", next_pos(), "snv_ti_ct", "C", "T", 500, "PASS",
        "TEST_CASE=SNV_TRANSITION_CT;EXPECTED=Ti_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.3 SNV Transversion A>C
    variants.append(var(
        "chr1", next_pos(), "snv_tv_ac", "A", "C", 500, "PASS",
        "TEST_CASE=SNV_TRANSVERSION_AC;EXPECTED=Tv_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.4 SNV Transversion A>T
    variants.append(var(
        "chr1", next_pos(), "snv_tv_at", "A", "T", 500, "PASS",
        "TEST_CASE=SNV_TRANSVERSION_AT;EXPECTED=Tv_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.5 SNV Transversion G>C
    variants.append(var(
        "chr1", next_pos(), "snv_tv_gc", "G", "C", 500, "PASS",
        "TEST_CASE=SNV_TRANSVERSION_GC;EXPECTED=Tv_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.6 SNV Transversion G>T
    variants.append(var(
        "chr1", next_pos(), "snv_tv_gt", "G", "T", 500, "PASS",
        "TEST_CASE=SNV_TRANSVERSION_GT;EXPECTED=Tv_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.7 Simple Insertion
    variants.append(var(
        "chr1", next_pos(), "ins_1bp", "A", "AT", 500, "PASS",
        "TEST_CASE=INSERTION_1BP;EXPECTED=Indel_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.8 Multi-base Insertion
    variants.append(var(
        "chr1", next_pos(), "ins_5bp", "G", "GCTTAG", 500, "PASS",
        "TEST_CASE=INSERTION_5BP;EXPECTED=Indel_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.9 Simple Deletion
    variants.append(var(
        "chr1", next_pos(), "del_1bp", "AT", "A", 500, "PASS",
        "TEST_CASE=DELETION_1BP;EXPECTED=Indel_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.10 Multi-base Deletion
    variants.append(var(
        "chr1", next_pos(), "del_5bp", "GCTTAG", "G", 500, "PASS",
        "TEST_CASE=DELETION_5BP;EXPECTED=Indel_count",
        [gtf(0, 1) for _ in samples]
    ))

    # 1.11 Multiallelic SNV (MULTI_SNP) - same position, different alts
    variants.append(var(
        "chr1", next_pos(), "multi_snp", "A", "G,C", 500, "PASS",
        "TEST_CASE=MULTI_SNP;EXPECTED=multiallelic_snp",
        [gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(1, 1),
         gtf(0, 0), gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(2, 2), gtf(0, 0)]
    ))

    # 1.12 Multiallelic Indel (MULTI_INDEL) - different length indels
    variants.append(var(
        "chr1", next_pos(), "multi_indel", "AT", "A,ATT,ATTT", 500, "PASS",
        "TEST_CASE=MULTI_INDEL;EXPECTED=multiallelic_indel",
        [gtf(0, 1), gtf(0, 2), gtf(0, 3), gtf(1, 2), gtf(1, 3), gtf(2, 3),
         gtf(0, 0), gtf(0, 1), gtf(1, 1), gtf(2, 2), gtf(3, 3), gtf(0, 0)]
    ))

    # 1.13 Multiallelic Mixed (MULTI_MIX) - SNV + Indel
    variants.append(var(
        "chr1", next_pos(), "multi_mix", "A", "G,AT", 500, "PASS",
        "TEST_CASE=MULTI_MIX;EXPECTED=multiallelic_mixed",
        [gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(1, 2),
         gtf(0, 0), gtf(0, 1), gtf(0, 2), gtf(1, 1), gtf(2, 2), gtf(0, 0)]
    ))

    # 1.14 MNP (multi-nucleotide polymorphism) - equal length ref/alt
    variants.append(var(
        "chr1", next_pos(), "mnp_2bp", "AG", "CT", 500, "PASS",
        "TEST_CASE=MNP_2BP;EXPECTED=multi_snp_equal_length",
        [gtf(0, 1) for _ in samples]
    ))

    # ==========================================================================
    # SECTION 2: DEPTH/QUALITY PERMUTATIONS
    # ==========================================================================

    # 2.1 All passing (DP >= 10, GQ >= 20)
    variants.append(var(
        "chr1", next_pos(), "dq_all_pass", "A", "G", 500, "PASS",
        "TEST_CASE=DP_GQ_ALL_PASS;EXPECTED=all_pass",
        [gtf(0, 1, dp=30, gq=99) for _ in samples]
    ))

    # 2.2 Mix of passing and failing DP
    variants.append(var(
        "chr1", next_pos(), "dq_fail_dp", "A", "G", 500, "PASS",
        "TEST_CASE=DP_FAIL;EXPECTED=some_set_missing",
        [gtf(0, 1, dp=5, gq=99),   # FAIL DP
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=8, gq=99),   # FAIL DP
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=9, gq=99),   # FAIL DP
         gtf(0, 1, dp=10, gq=99),  # PASS (exactly threshold)
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99)]
    ))

    # 2.3 Mix of passing and failing GQ
    variants.append(var(
        "chr1", next_pos(), "dq_fail_gq", "A", "G", 500, "PASS",
        "TEST_CASE=GQ_FAIL;EXPECTED=some_set_missing",
        [gtf(0, 1, dp=30, gq=10),  # FAIL GQ
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=30, gq=15),  # FAIL GQ
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=30, gq=19),  # FAIL GQ
         gtf(0, 1, dp=30, gq=20),  # PASS (exactly threshold)
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99)]
    ))

    # 2.4 Failing both DP and GQ
    variants.append(var(
        "chr1", next_pos(), "dq_fail_both", "A", "G", 500, "PASS",
        "TEST_CASE=DP_GQ_BOTH_FAIL;EXPECTED=set_missing",
        [gtf(0, 1, dp=5, gq=10),   # FAIL both
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=7, gq=15),   # FAIL both
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99)]
    ))

    # 2.5 Missing genotypes
    variants.append(var(
        "chr1", next_pos(), "dq_missing", "A", "G", 500, "PASS",
        "TEST_CASE=MISSING_GT;EXPECTED=missing_counted",
        [gtf(0, 1, missing=True),  # Missing
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, missing=True),  # Missing
         gtf(0, 1, dp=30, gq=99),  # PASS
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99),
         gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99)]
    ))

    # 2.6 High depth variant (mean DP > 500)
    variants.append(var(
        "chr1", next_pos(), "dq_high_dp", "A", "G", 500, "PASS",
        "TEST_CASE=HIGH_DP;EXPECTED=HiDepth_flag",
        [gtf(0, 1, dp=600, gq=99) for _ in samples]
    ))

    # 2.7 Borderline high depth (just under threshold)
    variants.append(var(
        "chr1", next_pos(), "dq_border_dp", "A", "G", 500, "PASS",
        "TEST_CASE=BORDERLINE_DP;EXPECTED=not_HiDepth",
        [gtf(0, 1, dp=499, gq=99) for _ in samples]
    ))

    # 2.8 All missing (should be CallBad)
    variants.append(var(
        "chr1", next_pos(), "dq_all_missing", "A", "G", 500, "PASS",
        "TEST_CASE=ALL_MISSING;EXPECTED=CallBad",
        [gtf(0, 1, missing=True) for _ in samples]
    ))

    # 2.9 Low call rate (high missingness)
    n_samples = len(samples)
    low_cr_gts = [gtf(0, 1, missing=True) for _ in range(n_samples - 2)]
    low_cr_gts.extend([gtf(0, 1, dp=30, gq=99), gtf(0, 1, dp=30, gq=99)])
    variants.append(var(
        "chr1", next_pos(), "dq_low_callrate", "A", "G", 500, "PASS",
        "TEST_CASE=LOW_CALLRATE;EXPECTED=CallBad_possible",
        low_cr_gts
    ))

    # ==========================================================================
    # SECTION 3: QUALITY SCORES AND FILTERS
    # ==========================================================================

    # 3.1 High QUAL (PASS, GLNexusPass)
    variants.append(var(
        "chr1", next_pos(), "qual_high", "A", "G", 500, "PASS",
        "TEST_CASE=HIGH_QUAL;EXPECTED=GLNexusPass=1",
        [gtf(0, 1) for _ in samples]
    ))

    # 3.2 Low QUAL (< 100, GLNexusPass = 0)
    variants.append(var(
        "chr1", next_pos(), "qual_low", "A", "G", 50, "LowQual",
        "TEST_CASE=LOW_QUAL;EXPECTED=GLNexusPass=0",
        [gtf(0, 1) for _ in samples]
    ))

    # 3.3 Borderline QUAL (exactly 100)
    variants.append(var(
        "chr1", next_pos(), "qual_border", "A", "G", 100, "PASS",
        "TEST_CASE=BORDERLINE_QUAL;EXPECTED=GLNexusPass=1",
        [gtf(0, 1) for _ in samples]
    ))

    # 3.4 QUAL just below threshold
    variants.append(var(
        "chr1", next_pos(), "qual_99", "A", "G", 99, "LowQual",
        "TEST_CASE=QUAL_99;EXPECTED=GLNexusPass=0",
        [gtf(0, 1) for _ in samples]
    ))

    # 3.5 Low QUAL but FILTER=PASS (regular variant with low quality score)
    variants.append(var(
        "chr1", next_pos(), "qual_low_pass", "A", "G", 80, "PASS",
        "TEST_CASE=LOW_QUAL_PASS;EXPECTED=GLNexusPass=0_but_filter_pass",
        [gtf(0, 1) for _ in samples]
    ))

    # ==========================================================================
    # SECTION 4: MONOMORPHIC VARIANTS
    # ==========================================================================

    # 4.1 Biallelic monomorphic - all hom ref
    variants.append(var(
        "chr1", next_pos(), "mono_all_rr", "A", "G", 500, "PASS",
        "TEST_CASE=MONO_ALL_RR;EXPECTED=Mono=1",
        [gtf(0, 0) for _ in samples]
    ))

    # 4.2 Biallelic monomorphic - all hom alt
    variants.append(var(
        "chr1", next_pos(), "mono_all_aa", "A", "G", 500, "PASS",
        "TEST_CASE=MONO_ALL_AA;EXPECTED=Mono=1",
        [gtf(1, 1) for _ in samples]
    ))

    # 4.3 Biallelic NOT monomorphic - has hets
    variants.append(var(
        "chr1", next_pos(), "poly_has_het", "A", "G", 500, "PASS",
        "TEST_CASE=POLY_HAS_HET;EXPECTED=Mono=0",
        [gtf(0, 1)] + [gtf(0, 0) for _ in range(len(samples) - 1)]
    ))

    # 4.4 Multiallelic monomorphic (relaxed: needs 2+ alt homs, no hets)
    # All samples are hom for some alt
    variants.append(var(
        "chr1", next_pos(), "mono_multi_hom", "A", "G,C", 500, "PASS",
        "TEST_CASE=MONO_MULTI_HOM;EXPECTED=Mono=1_relaxed",
        [gtf(1, 1), gtf(1, 1), gtf(2, 2), gtf(2, 2), gtf(1, 1), gtf(2, 2),
         gtf(1, 1), gtf(2, 2), gtf(1, 1), gtf(2, 2), gtf(1, 1), gtf(2, 2)]
    ))

    # 4.5 Multiallelic NOT monomorphic - has het
    variants.append(var(
        "chr1", next_pos(), "poly_multi_het", "A", "G,C", 500, "PASS",
        "TEST_CASE=POLY_MULTI_HET;EXPECTED=Mono=0",
        [gtf(0, 1)] + [gtf(1, 1) for _ in range(len(samples) - 1)]
    ))

    # ==========================================================================
    # SECTION 5: MENDELIAN INHERITANCE - BIALLELIC
    # ==========================================================================
    # Trio 1: FATHER1, MOTHER1, CHILD1 (indices 0, 1, 2)
    # Trio 2: FATHER2, MOTHER2, CHILD2 (indices 3, 4, 5)
    # Duo: MOTHER3, CHILD3 (indices 6, 7)

    # Helper for Mendelian variants - set trios and fill others with ref
    def mend_gts(trio1: tuple, trio2: tuple, duo: tuple, fill: str = "ref") -> list[str]:
        """Create genotypes for Mendelian tests.

        trio1: (father_gt, mother_gt, child_gt) as (a1, a2) tuples
        trio2: (father_gt, mother_gt, child_gt)
        duo: (mother_gt, child_gt)
        fill: genotype for unrelated samples ("ref", "het", "alt")
        """
        gts = []
        # Trio 1
        for alleles in trio1:
            gts.append(gt(alleles[0], alleles[1]))
        # Trio 2
        for alleles in trio2:
            gts.append(gt(alleles[0], alleles[1]))
        # Duo
        for alleles in duo:
            gts.append(gt(alleles[0], alleles[1]))
        # Unrelated (4 samples)
        fill_gt = {"ref": (0, 0), "het": (0, 1), "alt": (1, 1)}[fill]
        for _ in range(4):
            gts.append(gt(fill_gt[0], fill_gt[1]))
        return gts

    # 5.1 Mendelian consistent: 0/0 x 0/0 -> 0/0
    variants.append(var(
        "chr1", next_pos(), "mend_rr_rr_rr", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxRR_RR;EXPECTED=no_error",
        mend_gts(((0,0), (0,0), (0,0)), ((0,0), (0,0), (0,0)), ((0,0), (0,0)), fill="het")
    ))

    # 5.2 Mendelian ERROR: 0/0 x 0/0 -> 0/1 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_rr_rr_het", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxRR_HET;EXPECTED=error",
        mend_gts(((0,0), (0,0), (0,1)), ((0,0), (0,0), (0,0)), ((0,0), (0,0)), fill="het")
    ))

    # 5.3 Mendelian ERROR: 0/0 x 0/0 -> 1/1 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_rr_rr_aa", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxRR_AA;EXPECTED=error",
        mend_gts(((0,0), (0,0), (1,1)), ((0,0), (0,0), (0,0)), ((0,0), (0,0)), fill="het")
    ))

    # 5.4 Mendelian consistent: 0/0 x 0/1 -> 0/0
    variants.append(var(
        "chr1", next_pos(), "mend_rr_het_rr", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxHET_RR;EXPECTED=no_error",
        mend_gts(((0,0), (0,1), (0,0)), ((0,0), (0,1), (0,0)), ((0,1), (0,0)), fill="het")
    ))

    # 5.5 Mendelian consistent: 0/0 x 0/1 -> 0/1
    variants.append(var(
        "chr1", next_pos(), "mend_rr_het_het", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxHET_HET;EXPECTED=no_error",
        mend_gts(((0,0), (0,1), (0,1)), ((0,0), (0,1), (0,1)), ((0,1), (0,1)), fill="het")
    ))

    # 5.6 Mendelian ERROR: 0/0 x 0/1 -> 1/1 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_rr_het_aa", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxHET_AA;EXPECTED=error",
        mend_gts(((0,0), (0,1), (1,1)), ((0,0), (0,1), (0,0)), ((0,1), (0,0)), fill="het")
    ))

    # 5.7 Mendelian consistent: 0/0 x 1/1 -> 0/1 (only valid outcome)
    variants.append(var(
        "chr1", next_pos(), "mend_rr_aa_het", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxAA_HET;EXPECTED=no_error",
        mend_gts(((0,0), (1,1), (0,1)), ((0,0), (1,1), (0,1)), ((1,1), (0,1)), fill="het")
    ))

    # 5.8 Mendelian ERROR: 0/0 x 1/1 -> 0/0 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_rr_aa_rr", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxAA_RR;EXPECTED=error",
        mend_gts(((0,0), (1,1), (0,0)), ((0,0), (1,1), (0,1)), ((1,1), (0,1)), fill="het")
    ))

    # 5.9 Mendelian ERROR: 0/0 x 1/1 -> 1/1 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_rr_aa_aa", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_RRxAA_AA;EXPECTED=error",
        mend_gts(((0,0), (1,1), (1,1)), ((0,0), (1,1), (0,1)), ((1,1), (0,1)), fill="het")
    ))

    # 5.10 Mendelian consistent: 0/1 x 0/1 -> any (all valid)
    variants.append(var(
        "chr1", next_pos(), "mend_het_het_any", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_HETxHET_ANY;EXPECTED=no_error",
        mend_gts(((0,1), (0,1), (0,0)), ((0,1), (0,1), (0,1)), ((0,1), (1,1)), fill="het")
    ))

    # 5.11 Mendelian consistent: 0/1 x 1/1 -> 0/1 or 1/1
    variants.append(var(
        "chr1", next_pos(), "mend_het_aa_het", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_HETxAA_HET;EXPECTED=no_error",
        mend_gts(((0,1), (1,1), (0,1)), ((0,1), (1,1), (1,1)), ((1,1), (0,1)), fill="het")
    ))

    # 5.12 Mendelian ERROR: 0/1 x 1/1 -> 0/0 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_het_aa_rr", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_HETxAA_RR;EXPECTED=error",
        mend_gts(((0,1), (1,1), (0,0)), ((0,1), (1,1), (1,1)), ((1,1), (0,1)), fill="het")
    ))

    # 5.13 Mendelian consistent: 1/1 x 1/1 -> 1/1
    variants.append(var(
        "chr1", next_pos(), "mend_aa_aa_aa", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_AAxAA_AA;EXPECTED=no_error",
        mend_gts(((1,1), (1,1), (1,1)), ((1,1), (1,1), (1,1)), ((1,1), (1,1)), fill="het")
    ))

    # 5.14 Mendelian ERROR: 1/1 x 1/1 -> 0/1 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_aa_aa_het", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_AAxAA_HET;EXPECTED=error",
        mend_gts(((1,1), (1,1), (0,1)), ((1,1), (1,1), (1,1)), ((1,1), (1,1)), fill="het")
    ))

    # 5.15 Mendelian ERROR: 1/1 x 1/1 -> 0/0 (impossible)
    variants.append(var(
        "chr1", next_pos(), "mend_aa_aa_rr", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_AAxAA_RR;EXPECTED=error",
        mend_gts(((1,1), (1,1), (0,0)), ((1,1), (1,1), (1,1)), ((1,1), (1,1)), fill="het")
    ))

    # 5.16 Duo inheritance - valid (mother 0/1, child 0/0)
    variants.append(var(
        "chr1", next_pos(), "mend_duo_valid", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_DUO_VALID;EXPECTED=no_error",
        mend_gts(((0,0), (0,0), (0,0)), ((0,0), (0,0), (0,0)), ((0,1), (0,0)), fill="het")
    ))

    # 5.17 Duo inheritance ERROR - mother 0/0, child 1/1
    variants.append(var(
        "chr1", next_pos(), "mend_duo_error", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_DUO_ERROR;EXPECTED=error",
        mend_gts(((0,0), (0,0), (0,0)), ((0,0), (0,0), (0,0)), ((0,0), (1,1)), fill="het")
    ))

    # 5.18 Parent fails QC - should not count Mendelian pair
    variants.append(var(
        "chr1", next_pos(), "mend_parent_fail", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_PARENT_FAIL;EXPECTED=no_pair_counted",
        [gtf(0, 0, dp=5, gq=10),  # Father FAILS DP and GQ
         gtf(0, 0, dp=5, gq=10),  # Mother FAILS
         gtf(1, 1, dp=30, gq=99), # Child passes but parents fail
         gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0),
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # 5.19 One parent fails, one passes - duo-like
    variants.append(var(
        "chr1", next_pos(), "mend_one_parent_fail", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_ONE_PARENT_FAIL;EXPECTED=duo_counted",
        [gtf(0, 0, dp=5, gq=10),  # Father FAILS
         gtf(0, 1, dp=30, gq=99), # Mother passes
         gtf(0, 0, dp=30, gq=99), # Child valid inheritance from mother
         gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0),
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # ==========================================================================
    # SECTION 6: MENDELIAN INHERITANCE - MULTIALLELIC
    # ==========================================================================

    # Helper for multiallelic Mendelian
    def mend_multi_gts(trio1: tuple, trio2: tuple, duo: tuple) -> list[str]:
        """For multiallelic tests with 3 alts."""
        gts = []
        for alleles in trio1:
            gts.append(gt(alleles[0], alleles[1]))
        for alleles in trio2:
            gts.append(gt(alleles[0], alleles[1]))
        for alleles in duo:
            gts.append(gt(alleles[0], alleles[1]))
        # Fill unrelated with various genotypes
        gts.extend([gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 0)])
        return gts

    # 6.1 Multiallelic consistent: father 0/1, mother 0/2 -> child 1/2 (compound het)
    variants.append(var(
        "chr1", next_pos(), "mend_multi_valid", "A", "G,C", 500, "PASS",
        "TEST_CASE=MEND_MULTI_VALID;EXPECTED=no_error",
        mend_multi_gts(((0,1), (0,2), (1,2)), ((0,1), (0,2), (1,2)), ((0,1), (0,1)))
    ))

    # 6.2 Multiallelic consistent: father 1/1, mother 2/2 -> child 1/2
    variants.append(var(
        "chr1", next_pos(), "mend_multi_hom_parents", "A", "G,C", 500, "PASS",
        "TEST_CASE=MEND_MULTI_HOM_PARENTS;EXPECTED=no_error",
        mend_multi_gts(((1,1), (2,2), (1,2)), ((1,1), (2,2), (1,2)), ((2,2), (0,2)))
    ))

    # 6.3 Multiallelic ERROR: father 0/1, mother 0/1 -> child 2/2 (no allele 2 source)
    variants.append(var(
        "chr1", next_pos(), "mend_multi_error", "A", "G,C", 500, "PASS",
        "TEST_CASE=MEND_MULTI_ERROR;EXPECTED=error",
        mend_multi_gts(((0,1), (0,1), (2,2)), ((0,1), (0,2), (1,2)), ((0,1), (0,1)))
    ))

    # 6.4 Multiallelic: child has compound het 1/2, valid from het parents
    variants.append(var(
        "chr1", next_pos(), "mend_multi_compound", "A", "G,C,T", 500, "PASS",
        "TEST_CASE=MEND_MULTI_COMPOUND;EXPECTED=compound_het_valid",
        [gtf(0, 1), gtf(0, 2), gtf(1, 2),  # Trio 1: compound het child
         gtf(0, 3), gtf(0, 1), gtf(1, 3),  # Trio 2: different compound het
         gtf(0, 2), gtf(0, 2),            # Duo
         gtf(0, 1), gtf(0, 2), gtf(0, 3), gtf(1, 2)]
    ))

    # ==========================================================================
    # SECTION 7: SINGLETONS AND DOUBLETONS
    # ==========================================================================
    # Need 10+ alleles to trigger singleton/doubleton counting

    # 7.1 Singleton - one het copy
    variants.append(var(
        "chr1", next_pos(), "singleton", "A", "G", 500, "PASS",
        "TEST_CASE=SINGLETON;EXPECTED=singleton_count",
        [gtf(0, 1)] + [gtf(0, 0) for _ in range(len(samples) - 1)]
    ))

    # 7.2 Private doubleton - hom alt in one sample (AC=2 from one sample)
    variants.append(var(
        "chr1", next_pos(), "private_doubleton", "A", "G", 500, "PASS",
        "TEST_CASE=PRIVATE_DOUBLETON;EXPECTED=private_doubleton_count",
        [gtf(1, 1)] + [gtf(0, 0) for _ in range(len(samples) - 1)]
    ))

    # 7.3 Shared doubleton - two hets (AC=2 from two samples)
    variants.append(var(
        "chr1", next_pos(), "shared_doubleton", "A", "G", 500, "PASS",
        "TEST_CASE=SHARED_DOUBLETON;EXPECTED=doubleton_count",
        [gtf(0, 1), gtf(0, 1)] + [gtf(0, 0) for _ in range(len(samples) - 2)]
    ))

    # 7.4 Not singleton - AC=3
    variants.append(var(
        "chr1", next_pos(), "tripleton", "A", "G", 500, "PASS",
        "TEST_CASE=TRIPLETON;EXPECTED=no_singleton_doubleton",
        [gtf(0, 1), gtf(0, 1), gtf(0, 1)] + [gtf(0, 0) for _ in range(len(samples) - 3)]
    ))

    # 7.5 Multiallelic singleton per allele
    variants.append(var(
        "chr1", next_pos(), "multi_singleton", "A", "G,C", 500, "PASS",
        "TEST_CASE=MULTI_SINGLETON;EXPECTED=singleton_per_allele",
        [gtf(0, 1), gtf(0, 2)] + [gtf(0, 0) for _ in range(len(samples) - 2)]
    ))

    # 7.6 Multiallelic: one singleton, one doubleton
    variants.append(var(
        "chr1", next_pos(), "multi_mixed_ac", "A", "G,C", 500, "PASS",
        "TEST_CASE=MULTI_MIXED_AC;EXPECTED=mixed_counts",
        [gtf(0, 1), gtf(0, 2), gtf(0, 2)] + [gtf(0, 0) for _ in range(len(samples) - 3)]
    ))

    # ==========================================================================
    # SECTION 8: ALLELE FREQUENCY SCENARIOS
    # ==========================================================================

    # 8.1 Rare variant (very low AF)
    variants.append(var(
        "chr1", next_pos(), "af_rare", "A", "G", 500, "PASS",
        "TEST_CASE=AF_RARE;EXPECTED=low_af",
        [gtf(0, 1)] + [gtf(0, 0) for _ in range(len(samples) - 1)]
    ))

    # 8.2 Common variant (high AF)
    variants.append(var(
        "chr1", next_pos(), "af_common", "A", "G", 500, "PASS",
        "TEST_CASE=AF_COMMON;EXPECTED=high_af",
        [gtf(0, 1) for _ in samples]
    ))

    # 8.3 Fixed alt (AF = 1.0)
    variants.append(var(
        "chr1", next_pos(), "af_fixed", "A", "G", 500, "PASS",
        "TEST_CASE=AF_FIXED;EXPECTED=af_1.0",
        [gtf(1, 1) for _ in samples]
    ))

    # 8.4 Multiallelic with different AFs per allele
    variants.append(var(
        "chr1", next_pos(), "af_multi_diff", "A", "G,C,T", 500, "PASS",
        "TEST_CASE=AF_MULTI_DIFF;EXPECTED=different_afs",
        [gtf(0, 1), gtf(0, 1), gtf(0, 1),  # 3x alt1
         gtf(0, 2), gtf(0, 2),            # 2x alt2
         gtf(0, 3),                       # 1x alt3
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # ==========================================================================
    # SECTION 9: GENOTYPE CATEGORIES
    # ==========================================================================

    # 9.1 All hom ref
    variants.append(var(
        "chr1", next_pos(), "gt_all_rr", "A", "G", 500, "PASS",
        "TEST_CASE=GT_ALL_RR;EXPECTED=nRR_max",
        [gtf(0, 0) for _ in samples]
    ))

    # 9.2 All het
    variants.append(var(
        "chr1", next_pos(), "gt_all_het", "A", "G", 500, "PASS",
        "TEST_CASE=GT_ALL_HET;EXPECTED=nRA_max",
        [gtf(0, 1) for _ in samples]
    ))

    # 9.3 All hom alt
    variants.append(var(
        "chr1", next_pos(), "gt_all_aa", "A", "G", 500, "PASS",
        "TEST_CASE=GT_ALL_AA;EXPECTED=nAA_max",
        [gtf(1, 1) for _ in samples]
    ))

    # 9.4 Mix of all three
    variants.append(var(
        "chr1", next_pos(), "gt_mixed", "A", "G", 500, "PASS",
        "TEST_CASE=GT_MIXED;EXPECTED=all_categories",
        [gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1),
         gtf(1, 1), gtf(1, 1), gtf(1, 1), gtf(1, 1)]
    ))

    # 9.5 Compound het (multiallelic 1/2)
    variants.append(var(
        "chr1", next_pos(), "gt_compound_het", "A", "G,C", 500, "PASS",
        "TEST_CASE=GT_COMPOUND_HET;EXPECTED=counted_as_AA",
        [gtf(1, 2) for _ in samples]
    ))

    # ==========================================================================
    # SECTION 10: ALLELE BALANCE (ABHet)
    # ==========================================================================

    # 10.1 Good allele balance (~0.5)
    variants.append(var(
        "chr1", next_pos(), "ab_good", "A", "G", 500, "PASS",
        "TEST_CASE=AB_GOOD;EXPECTED=ABHet_around_0.5",
        [gtf(0, 1, dp=40, ad=[20, 20]) for _ in samples]
    ))

    # 10.2 Skewed allele balance (low alt)
    variants.append(var(
        "chr1", next_pos(), "ab_skewed_low", "A", "G", 500, "PASS",
        "TEST_CASE=AB_SKEWED_LOW;EXPECTED=ABHet_below_0.5",
        [gtf(0, 1, dp=40, ad=[30, 10]) for _ in samples]
    ))

    # 10.3 Skewed allele balance (high alt)
    variants.append(var(
        "chr1", next_pos(), "ab_skewed_high", "A", "G", 500, "PASS",
        "TEST_CASE=AB_SKEWED_HIGH;EXPECTED=ABHet_above_0.5",
        [gtf(0, 1, dp=40, ad=[10, 30]) for _ in samples]
    ))

    # 10.4 Pooled ABHet test - varying AD values across samples
    # Sample 1: AD=[10,11] -> ratio=11/21=0.5238
    # Sample 2: AD=[20,17] -> ratio=17/37=0.4595
    # Mean of ratios: (0.5238 + 0.4595) / 2 = 0.4916
    # Pooled: (11+17) / (21+37) = 28/58 = 0.4828
    # The pooled value weights higher-coverage samples more
    variants.append(var(
        "chr1", next_pos(), "ab_pooled_test", "A", "G", 500, "PASS",
        "TEST_CASE=AB_POOLED;EXPECTED=ABHet_0.4828_pooled",
        [gtf(0, 1, dp=21, ad=[10, 11]),  # Lower coverage, higher ratio
         gtf(0, 1, dp=37, ad=[20, 17]),  # Higher coverage, lower ratio
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # 10.5 Pooled ABHet - extreme coverage difference
    # Sample 1: AD=[5,5] -> ratio=5/10=0.5, low coverage
    # Sample 2: AD=[100,50] -> ratio=50/150=0.333, high coverage
    # Mean of ratios: (0.5 + 0.333) / 2 = 0.4167
    # Pooled: (5+50) / (10+150) = 55/160 = 0.3438
    # Pooled weights the high-coverage sample much more heavily
    variants.append(var(
        "chr1", next_pos(), "ab_pooled_extreme", "A", "G", 500, "PASS",
        "TEST_CASE=AB_POOLED_EXTREME;EXPECTED=ABHet_0.3438_pooled",
        [gtf(0, 1, dp=10, ad=[5, 5]),     # Low coverage, balanced
         gtf(0, 1, dp=150, ad=[100, 50]), # High coverage, skewed low
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # 10.6 Pooled ABHet - three samples with varying coverage
    # Sample 1: AD=[8,12] -> ratio=12/20=0.6
    # Sample 2: AD=[15,15] -> ratio=15/30=0.5
    # Sample 3: AD=[40,10] -> ratio=10/50=0.2
    # Mean of ratios: (0.6 + 0.5 + 0.2) / 3 = 0.4333
    # Pooled: (12+15+10) / (20+30+50) = 37/100 = 0.37
    variants.append(var(
        "chr1", next_pos(), "ab_pooled_three", "A", "G", 500, "PASS",
        "TEST_CASE=AB_POOLED_THREE;EXPECTED=ABHet_0.37_pooled",
        [gtf(0, 1, dp=20, ad=[8, 12]),   # High alt ratio
         gtf(0, 1, dp=30, ad=[15, 15]),  # Balanced
         gtf(0, 1, dp=50, ad=[40, 10]),  # Low alt ratio, highest coverage
         gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # 10.7 Pooled ABHet - only hets counted (mix of genotypes)
    # Only the het samples contribute to ABHet
    # Het 1: AD=[10,20] -> ratio=20/30=0.6667
    # Het 2: AD=[30,10] -> ratio=10/40=0.25
    # Mean of ratios: (0.6667 + 0.25) / 2 = 0.4583
    # Pooled: (20+10) / (30+40) = 30/70 = 0.4286
    variants.append(var(
        "chr1", next_pos(), "ab_pooled_mixed_gt", "A", "G", 500, "PASS",
        "TEST_CASE=AB_POOLED_MIXED_GT;EXPECTED=ABHet_0.4286_pooled",
        [gtf(0, 1, dp=30, ad=[10, 20]),  # Het - counted
         gtf(0, 0, dp=50, ad=[50, 0]),   # Hom ref - NOT counted
         gtf(1, 1, dp=40, ad=[0, 40]),   # Hom alt - NOT counted
         gtf(0, 1, dp=40, ad=[30, 10]),  # Het - counted
         gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # ==========================================================================
    # SECTION 11: RECOMMENDED DROP SCENARIOS
    # ==========================================================================

    # 11.1 Should be dropped - low call rate + monomorphic
    all_missing_but_one = [gtf(0, 0, missing=True) for _ in range(len(samples) - 1)]
    all_missing_but_one.append(gtf(0, 0))
    variants.append(var(
        "chr1", next_pos(), "drop_low_cr_mono", "A", "G", 500, "PASS",
        "TEST_CASE=DROP_LOW_CR_MONO;EXPECTED=RecommendedDrop=1",
        all_missing_but_one
    ))

    # 11.2 Should be dropped - low QUAL
    variants.append(var(
        "chr1", next_pos(), "drop_low_qual", "A", "G", 30, "LowQual",
        "TEST_CASE=DROP_LOW_QUAL;EXPECTED=RecommendedDrop=1",
        [gtf(0, 1) for _ in samples]
    ))

    # 11.3 Should be dropped - high depth
    variants.append(var(
        "chr1", next_pos(), "drop_high_dp", "A", "G", 500, "PASS",
        "TEST_CASE=DROP_HIGH_DP;EXPECTED=RecommendedDrop=1",
        [gtf(0, 1, dp=1000) for _ in samples]
    ))

    # 11.4 Should NOT be dropped - passes all
    variants.append(var(
        "chr1", next_pos(), "keep_passes_all", "A", "G", 500, "PASS",
        "TEST_CASE=KEEP_PASSES_ALL;EXPECTED=RecommendedDrop=0",
        [gtf(0, 1, dp=30, gq=99) for _ in samples]
    ))

    # ==========================================================================
    # SECTION 12: EDGE CASES
    # ==========================================================================

    # 12.1 Very long indel
    variants.append(var(
        "chr1", next_pos(), "long_indel", "A", "A" + "CGATCGATCGATCGATCGATCGATCGATCGAT", 500, "PASS",
        "TEST_CASE=LONG_INDEL;EXPECTED=indel_counted",
        [gtf(0, 1) for _ in samples]
    ))

    # 12.2 Complex indel (insertion + deletion at same time)
    variants.append(var(
        "chr1", next_pos(), "complex_indel", "ACGT", "TGCA", 500, "PASS",
        "TEST_CASE=COMPLEX_INDEL;EXPECTED=mnp_or_indel",
        [gtf(0, 1) for _ in samples]
    ))

    # 12.3 Star allele (spanning deletion)
    variants.append(var(
        "chr1", next_pos(), "star_allele", "A", "G,*", 500, "PASS",
        "TEST_CASE=STAR_ALLELE;EXPECTED=handled_gracefully",
        [gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2),
         gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2),
         gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2)]
    ))

    # 12.4 All samples fail QC at a variant
    variants.append(var(
        "chr1", next_pos(), "all_fail_qc", "A", "G", 500, "PASS",
        "TEST_CASE=ALL_FAIL_QC;EXPECTED=all_set_missing",
        [gtf(0, 1, dp=5, gq=10) for _ in samples]
    ))

    # 12.5 DP = 0 (edge case)
    variants.append(var(
        "chr1", next_pos(), "zero_dp", "A", "G", 500, "PASS",
        "TEST_CASE=ZERO_DP;EXPECTED=fail_qc",
        [gtf(0, 1, dp=0, gq=0, ad=[0, 0])] + [gtf(0, 1) for _ in range(len(samples) - 1)]
    ))

    # 12.6 Double-digit allele indices (>= 10 alts)
    # CRITICAL: Tests GT parser handling of genotypes like "0/10" vs "0/1"
    # A bug was found where "0/10" was incorrectly parsed as (0, 1) by matching
    # the "0/1" prefix. This test ensures allele indices >= 10 are handled correctly.
    alts_12 = ",".join([f"A{'T' * i}" for i in range(1, 13)])  # 12 different alts
    variants.append(var(
        "chr1", next_pos(), "many_alts_12", "A", alts_12, 500, "PASS",
        "TEST_CASE=MANY_ALTS_12;EXPECTED=double_digit_alleles_parsed",
        [gtf(0, 10), gtf(0, 11), gtf(0, 12),  # Double-digit allele indices
         gtf(10, 11), gtf(10, 12), gtf(11, 12),  # Het between double-digit alleles
         gtf(10, 10), gtf(11, 11),  # Hom for double-digit alleles
         gtf(0, 1), gtf(1, 2), gtf(0, 9), gtf(9, 10)]  # Mix of single and double-digit
    ))

    # 12.7 Even more alleles (20+) to test larger indices
    alts_20 = ",".join([f"A{'G' * i}" for i in range(1, 21)])  # 20 different alts
    variants.append(var(
        "chr1", next_pos(), "many_alts_20", "A", alts_20, 500, "PASS",
        "TEST_CASE=MANY_ALTS_20;EXPECTED=large_allele_indices_parsed",
        [gtf(0, 15), gtf(0, 19), gtf(0, 20),  # Large indices
         gtf(15, 20), gtf(10, 15),  # Het between large indices
         gtf(15, 15), gtf(20, 20),  # Hom for large indices
         gtf(0, 1), gtf(1, 10), gtf(9, 10), gtf(0, 0), gtf(0, 0)]
    ))

    # 12.8 Multi-sample variant on different chromosomes for position testing
    variants.append(var(
        "chr2", 10000, "chr2_test", "A", "G", 500, "PASS",
        "TEST_CASE=CHR2;EXPECTED=chr2_processed",
        [gtf(0, 1) for _ in samples]
    ))

    # 12.9 chr3 test
    variants.append(var(
        "chr3", 10000, "chr3_test", "A", "G", 500, "PASS",
        "TEST_CASE=CHR3;EXPECTED=chr3_processed",
        [gtf(0, 1) for _ in samples]
    ))

    # 12.10 chr22 test
    variants.append(var(
        "chr22", 10000, "chr22_test", "A", "G", 500, "PASS",
        "TEST_CASE=CHR22;EXPECTED=chr22_processed",
        [gtf(0, 1) for _ in samples]
    ))

    # ==========================================================================
    # SECTION 13: GENOTYPE FORMAT EDGE CASES
    # ==========================================================================

    # 13.1 Phased genotypes (using | separator)
    variants.append(var(
        "chr1", next_pos(), "phased_het", "A", "G", 500, "PASS",
        "TEST_CASE=PHASED_HET;EXPECTED=parsed_as_het",
        [gtf(0, 1, phased=True) for _ in samples]
    ))

    # 13.2 Phased homozygous
    variants.append(var(
        "chr1", next_pos(), "phased_hom", "A", "G", 500, "PASS",
        "TEST_CASE=PHASED_HOM;EXPECTED=parsed_as_hom",
        [gtf(1, 1, phased=True) for _ in samples]
    ))

    # 13.3 Mixed phased and unphased
    variants.append(var(
        "chr1", next_pos(), "mixed_phase", "A", "G", 500, "PASS",
        "TEST_CASE=MIXED_PHASE;EXPECTED=all_parsed",
        [gtf(0, 1, phased=True), gtf(0, 1, phased=False), gtf(0, 1, phased=True),
         gtf(0, 1, phased=False), gtf(0, 1, phased=True), gtf(0, 1, phased=False),
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # 13.4 Half-call: first allele missing (./1)
    variants.append(var(
        "chr1", next_pos(), "half_call_first", "A", "G", 500, "PASS",
        "TEST_CASE=HALF_CALL_FIRST;EXPECTED=treated_as_missing",
        [gtf(0, 1, half_call=1)] + [gtf(0, 1) for _ in range(len(samples) - 1)]
    ))

    # 13.5 Half-call: second allele missing (0/.)
    variants.append(var(
        "chr1", next_pos(), "half_call_second", "A", "G", 500, "PASS",
        "TEST_CASE=HALF_CALL_SECOND;EXPECTED=treated_as_missing",
        [gtf(0, 1, half_call=2)] + [gtf(0, 1) for _ in range(len(samples) - 1)]
    ))

    # 13.6 Multiple half-calls in variant
    variants.append(var(
        "chr1", next_pos(), "multi_half_call", "A", "G", 500, "PASS",
        "TEST_CASE=MULTI_HALF_CALL;EXPECTED=all_half_calls_missing",
        [gtf(0, 1, half_call=1), gtf(0, 1, half_call=2), gtf(0, 1, half_call=1),
         gtf(0, 1), gtf(0, 1), gtf(0, 1),
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # 13.7 Phased half-call (.|1)
    variants.append(var(
        "chr1", next_pos(), "phased_half_call", "A", "G", 500, "PASS",
        "TEST_CASE=PHASED_HALF_CALL;EXPECTED=treated_as_missing",
        [gtf(0, 1, phased=True, half_call=1)] + [gtf(0, 1) for _ in range(len(samples) - 1)]
    ))

    # ==========================================================================
    # SECTION 14: MISSING FORMAT FIELDS
    # ==========================================================================

    # 14.1 Missing AD field
    variants.append(var(
        "chr1", next_pos(), "missing_ad", "A", "G", 500, "PASS",
        "TEST_CASE=MISSING_AD;EXPECTED=abhet_unavailable",
        [gtf(0, 1, missing_ad=True) for _ in samples]
    ))

    # 14.2 Missing DP field
    variants.append(var(
        "chr1", next_pos(), "missing_dp", "A", "G", 500, "PASS",
        "TEST_CASE=MISSING_DP;EXPECTED=dp_check_skipped_or_fail",
        [gtf(0, 1, missing_dp=True) for _ in samples]
    ))

    # 14.3 Missing GQ field
    variants.append(var(
        "chr1", next_pos(), "missing_gq", "A", "G", 500, "PASS",
        "TEST_CASE=MISSING_GQ;EXPECTED=gq_check_skipped_or_fail",
        [gtf(0, 1, missing_gq=True) for _ in samples]
    ))

    # 14.4 Missing both DP and GQ
    variants.append(var(
        "chr1", next_pos(), "missing_dp_gq", "A", "G", 500, "PASS",
        "TEST_CASE=MISSING_DP_GQ;EXPECTED=both_checks_affected",
        [gtf(0, 1, missing_dp=True, missing_gq=True) for _ in samples]
    ))

    # 14.5 Missing all optional fields (only GT present)
    variants.append(var(
        "chr1", next_pos(), "missing_all_optional", "A", "G", 500, "PASS",
        "TEST_CASE=MISSING_ALL_OPTIONAL;EXPECTED=handled_gracefully",
        [gtf(0, 1, missing_dp=True, missing_gq=True, missing_ad=True) for _ in samples]
    ))

    # 14.6 Mix of present and missing fields across samples
    variants.append(var(
        "chr1", next_pos(), "mixed_missing_fields", "A", "G", 500, "PASS",
        "TEST_CASE=MIXED_MISSING_FIELDS;EXPECTED=per_sample_handling",
        [gtf(0, 1),  # All present
         gtf(0, 1, missing_ad=True),  # Missing AD only
         gtf(0, 1, missing_dp=True),  # Missing DP only
         gtf(0, 1, missing_gq=True),  # Missing GQ only
         gtf(0, 1, missing_dp=True, missing_gq=True),  # Missing DP+GQ
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # ==========================================================================
    # SECTION 15: FILTER EDGE CASES
    # ==========================================================================

    # 15.1 Multiple FILTER values (semicolon-separated)
    variants.append(var(
        "chr1", next_pos(), "multi_filter", "A", "G", 50, "LowQual;HighDP",
        "TEST_CASE=MULTI_FILTER;EXPECTED=not_pass",
        [gtf(0, 1) for _ in samples]
    ))

    # 15.2 Missing FILTER (dot)
    variants.append(var(
        "chr1", next_pos(), "filter_dot", "A", "G", 500, ".",
        "TEST_CASE=FILTER_DOT;EXPECTED=treated_as_not_pass_or_pass",
        [gtf(0, 1) for _ in samples]
    ))

    # 15.3 Three filters combined
    variants.append(var(
        "chr1", next_pos(), "triple_filter", "A", "G", 30, "LowQual;HighDP;LowGQ",
        "TEST_CASE=TRIPLE_FILTER;EXPECTED=not_pass",
        [gtf(0, 1) for _ in samples]
    ))

    # ==========================================================================
    # SECTION 16: MULTIALLELIC Ti/Tv
    # ==========================================================================

    # 16.1 Multiallelic with both Ti and Tv alts (A -> G is Ti, A -> C is Tv)
    variants.append(var(
        "chr1", next_pos(), "multi_ti_tv", "A", "G,C", 500, "PASS",
        "TEST_CASE=MULTI_TI_TV;EXPECTED=both_ti_and_tv_counted",
        [gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2),
         gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2), gtf(0, 1), gtf(0, 2)]
    ))

    # 16.2 Multiallelic with two transitions (A -> G is Ti, later position check)
    variants.append(var(
        "chr1", next_pos(), "multi_ti_only", "C", "T,A", 500, "PASS",
        "TEST_CASE=MULTI_TI_ONLY;EXPECTED=ti_counted_twice",
        [gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(1, 2),
         gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(0, 0)]
    ))

    # 16.3 Multiallelic with two transversions (A -> C is Tv, A -> T is Tv)
    variants.append(var(
        "chr1", next_pos(), "multi_tv_only", "A", "C,T", 500, "PASS",
        "TEST_CASE=MULTI_TV_ONLY;EXPECTED=tv_counted_twice",
        [gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(1, 2),
         gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(0, 0)]
    ))

    # 16.4 Four-allelic with mixed Ti/Tv (A -> G Ti, A -> C Tv, A -> T Tv)
    variants.append(var(
        "chr1", next_pos(), "quad_ti_tv", "A", "G,C,T", 500, "PASS",
        "TEST_CASE=QUAD_TI_TV;EXPECTED=1ti_2tv",
        [gtf(0, 1), gtf(0, 2), gtf(0, 3), gtf(1, 2), gtf(1, 3), gtf(2, 3),
         gtf(0, 1), gtf(0, 2), gtf(0, 3), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # ==========================================================================
    # SECTION 17: MENDELIAN EDGE CASES (ADDITIONAL)
    # ==========================================================================

    # 17.1 Child genotype missing, parents present - should not count pair
    variants.append(var(
        "chr1", next_pos(), "mend_child_missing", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_CHILD_MISSING;EXPECTED=no_pair_counted",
        [gtf(0, 1), gtf(0, 1), gtf(0, 1, missing=True),  # Trio 1: child missing
         gtf(0, 0), gtf(0, 1), gtf(0, 0),  # Trio 2: normal
         gtf(0, 1), gtf(0, 1),  # Duo
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # 17.2 Child fails QC but parents pass - should not count pair
    variants.append(var(
        "chr1", next_pos(), "mend_child_fail_qc", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_CHILD_FAIL_QC;EXPECTED=no_pair_counted",
        [gtf(0, 1), gtf(0, 1), gtf(0, 1, dp=5, gq=10),  # Trio 1: child fails QC
         gtf(0, 0), gtf(0, 1), gtf(0, 0),  # Trio 2: normal
         gtf(0, 1), gtf(0, 1),  # Duo
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # 17.3 All family members fail QC
    variants.append(var(
        "chr1", next_pos(), "mend_all_fail_qc", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_ALL_FAIL_QC;EXPECTED=no_pairs_counted",
        [gtf(0, 1, dp=5, gq=10), gtf(0, 1, dp=5, gq=10), gtf(0, 1, dp=5, gq=10),  # Trio 1 all fail
         gtf(0, 1, dp=5, gq=10), gtf(0, 1, dp=5, gq=10), gtf(0, 1, dp=5, gq=10),  # Trio 2 all fail
         gtf(0, 1, dp=5, gq=10), gtf(0, 1, dp=5, gq=10),  # Duo all fail
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]  # Unrelated pass
    ))

    # 17.4 Half-call in child (should be treated as missing)
    variants.append(var(
        "chr1", next_pos(), "mend_child_half_call", "A", "G", 500, "PASS",
        "TEST_CASE=MEND_CHILD_HALF_CALL;EXPECTED=no_pair_counted",
        [gtf(0, 1), gtf(0, 1), gtf(0, 1, half_call=1),  # Trio 1: child half-call
         gtf(0, 0), gtf(0, 1), gtf(0, 0),  # Trio 2: normal
         gtf(0, 1), gtf(0, 1),  # Duo
         gtf(0, 1), gtf(0, 1), gtf(0, 1), gtf(0, 1)]
    ))

    # ==========================================================================
    # SECTION 18: AC = 0 AFTER QC MASKING
    # ==========================================================================

    # 18.1 All carriers fail QC (AC becomes 0 after masking)
    variants.append(var(
        "chr1", next_pos(), "ac_zero_after_qc", "A", "G", 500, "PASS",
        "TEST_CASE=AC_ZERO_AFTER_QC;EXPECTED=effective_ac_zero",
        [gtf(0, 1, dp=5, gq=10), gtf(0, 1, dp=5, gq=10),  # Two carriers fail QC
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0),
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # 18.2 Only carrier is homozygous alt and fails QC
    variants.append(var(
        "chr1", next_pos(), "ac_zero_hom_fail", "A", "G", 500, "PASS",
        "TEST_CASE=AC_ZERO_HOM_FAIL;EXPECTED=effective_ac_zero",
        [gtf(1, 1, dp=5, gq=10)] + [gtf(0, 0) for _ in range(len(samples) - 1)]
    ))

    # 18.3 Mix: some carriers pass, some fail (AC reduced but not zero)
    variants.append(var(
        "chr1", next_pos(), "ac_reduced_after_qc", "A", "G", 500, "PASS",
        "TEST_CASE=AC_REDUCED_AFTER_QC;EXPECTED=ac_reduced",
        [gtf(0, 1, dp=5, gq=10), gtf(0, 1), gtf(0, 1, dp=5, gq=10), gtf(0, 1),
         gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # ==========================================================================
    # SECTION 19: IDENTICAL REF AND ALT
    # ==========================================================================

    # 19.1 Identical REF and ALT (malformed but seen in wild)
    variants.append(var(
        "chr1", next_pos(), "identical_ref_alt", "A", "A", 500, "PASS",
        "TEST_CASE=IDENTICAL_REF_ALT;EXPECTED=handled_gracefully",
        [gtf(0, 1) for _ in samples]
    ))

    # 19.2 Multiallelic with one identical (A -> A,G)
    variants.append(var(
        "chr1", next_pos(), "multi_one_identical", "A", "A,G", 500, "PASS",
        "TEST_CASE=MULTI_ONE_IDENTICAL;EXPECTED=handled_gracefully",
        [gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 1), gtf(0, 2), gtf(1, 2),
         gtf(0, 1), gtf(0, 2), gtf(1, 2), gtf(0, 0), gtf(0, 0), gtf(0, 0)]
    ))

    # ==========================================================================
    # SECTION 20: EXPLICIT EMPTY/MISSING IDs
    # ==========================================================================

    # 20.1 Empty rsID (explicit dot)
    variants.append(var(
        "chr1", next_pos(), ".", "A", "G", 500, "PASS",
        "TEST_CASE=EMPTY_RSID;EXPECTED=dot_id_handled",
        [gtf(0, 1) for _ in samples]
    ))

    # 20.2 Another variant with dot ID for comparison
    variants.append(var(
        "chr1", next_pos(), ".", "C", "T", 500, "PASS",
        "TEST_CASE=EMPTY_RSID_2;EXPECTED=dot_id_handled",
        [gtf(0, 1) for _ in samples]
    ))

    # 20.3 Contrast: variant with actual rsID
    variants.append(var(
        "chr1", next_pos(), "rs123456789", "A", "G", 500, "PASS",
        "TEST_CASE=REAL_RSID;EXPECTED=rsid_preserved",
        [gtf(0, 1) for _ in samples]
    ))

    # 20.4 Multi-ID (semicolon-separated, seen in some VCFs)
    variants.append(var(
        "chr1", next_pos(), "rs111;rs222;rs333", "A", "G", 500, "PASS",
        "TEST_CASE=MULTI_RSID;EXPECTED=multi_id_handled",
        [gtf(0, 1) for _ in samples]
    ))

    return variants


def generate_pedigree(samples: list[Sample], output_path: str) -> None:
    """Generate pedigree file in gcad_vcf_qc_rust 15-column format.

    Expected format (tab-delimited, no header):
    - Column 0: SampID (sample identifier)
    - Column 1: FamilyID (family identifier)
    - Column 2: SubjID (subject identifier, same as SampID for testing)
    - Column 3: FATHER (father identifier, "0" = none)
    - Column 4: MOTHER (mother identifier, "0" = none)
    - Column 5: SEX (0=male, 1=female, -9=unknown)
    - Column 6: AFFECTED (1=unaffected, 2=affected)
    - Column 7: Has_AD (0=no, 1=yes, derived from affected status)
    - Column 8: AGE (age, placeholder value)
    - Column 9: ADSPWGS (ADSP WGS flag, placeholder)
    - Column 10: Subset (subset identifier, placeholder)
    - Column 11: Subgroup (subgroup identifier, placeholder)
    - Column 12: Race_Ethnicity (race/ethnicity, placeholder)
    - Column 13: SequenceCtr (sequencing center, placeholder)
    - Column 14: ExcludeFromZHet (0=include, 1=exclude)
    """
    with open(output_path, 'w') as f:
        for s in samples:
            # Derive Has_AD from affected status (2=affected -> 1=has AD)
            has_ad = 1 if s.affected == 2 else 0
            # Use placeholder values for fields not in Sample dataclass
            subj_id = s.id  # Same as SampID for testing
            age = 65  # Placeholder age
            adspwgs = 1  # Placeholder: assume WGS
            subset = "TestSubset"
            subgroup = "TestSubgroup"
            race_ethnicity = "Unknown"
            seq_ctr = "TestCenter"
            exclude_zhet = 0  # Include all samples

            f.write(f"{s.id}\t{s.family}\t{subj_id}\t{s.father}\t{s.mother}\t"
                    f"{s.sex}\t{s.affected}\t{has_ad}\t{age}\t{adspwgs}\t"
                    f"{subset}\t{subgroup}\t{race_ethnicity}\t{seq_ctr}\t{exclude_zhet}\n")


def main():
    parser = argparse.ArgumentParser(
        description="Generate comprehensive test VCF for gcad_vcf_qc_rust"
    )
    parser.add_argument(
        "-o", "--output",
        default="test_data/comprehensive_test.vcf.gz",
        help="Output VCF file path (will be gzipped)"
    )
    parser.add_argument(
        "-p", "--pedigree",
        default="test_data/comprehensive_test.ped",
        help="Output pedigree file path"
    )
    parser.add_argument(
        "--index",
        action="store_true",
        help="Create tabix index (.tbi) after generating VCF"
    )
    args = parser.parse_args()

    # Check for required tools
    if not shutil.which('bgzip'):
        print("ERROR: bgzip not found. Install htslib.", file=sys.stderr)
        sys.exit(1)
    if args.index and not shutil.which('tabix'):
        print("ERROR: tabix not found. Install htslib or remove --index", file=sys.stderr)
        sys.exit(1)

    # Create output directory if needed
    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    os.makedirs(os.path.dirname(args.pedigree) or ".", exist_ok=True)

    # Generate content
    header = generate_header(SAMPLES)

    # Generate normal variants
    normal_variants = generate_variants(SAMPLES)

    # Generate low GQ variants (GQ=1, failing threshold)
    # These test how the QC tool handles variants where all samples have failing GQ
    # Use different starting positions to avoid overlapping with normal variants
    lowgq_variants = generate_variants(
        SAMPLES,
        force_gq=1,
        id_suffix="_lowgq",
        info_suffix="_LOWGQ",
        start_pos=200000
    )

    # Generate low DP variants (DP=1, failing threshold)
    # These test how the QC tool handles variants where all samples have failing DP
    lowdp_variants = generate_variants(
        SAMPLES,
        force_dp=1,
        id_suffix="_lowdp",
        info_suffix="_LOWDP",
        start_pos=400000
    )

    # Combine all variants
    variant_lines = normal_variants + lowgq_variants + lowdp_variants

    # Sort variants by chromosome and position for tabix compatibility
    def sort_key(line: str) -> tuple:
        parts = line.split('\t')
        chrom = parts[0]
        pos = int(parts[1])
        # Extract chromosome number for sorting (chr1 -> 1, chr22 -> 22, chrX -> 23, chrY -> 24)
        if chrom.startswith('chr'):
            chrom_num = chrom[3:]
        else:
            chrom_num = chrom
        if chrom_num == 'X':
            chrom_order = 23
        elif chrom_num == 'Y':
            chrom_order = 24
        elif chrom_num == 'M' or chrom_num == 'MT':
            chrom_order = 25
        else:
            try:
                chrom_order = int(chrom_num)
            except ValueError:
                chrom_order = 100  # Unknown chromosomes at the end
        return (chrom_order, pos)

    variant_lines.sort(key=sort_key)

    vcf_content = header + "\n" + "\n".join(variant_lines) + "\n"

    # Write VCF through bgzip for proper BGZF format (required by tabix and htslib)
    with open(args.output, 'wb') as outfile:
        proc = subprocess.Popen(
            ['bgzip', '-c'],
            stdin=subprocess.PIPE,
            stdout=outfile,
            stderr=subprocess.PIPE
        )
        _, stderr = proc.communicate(vcf_content.encode('utf-8'))
        if proc.returncode != 0:
            print(f"ERROR: bgzip failed: {stderr.decode()}", file=sys.stderr)
            sys.exit(1)
    print(f"Generated: {args.output}")

    # Create tabix index if requested
    if args.index:
        result = subprocess.run(
            ['tabix', '-p', 'vcf', args.output],
            capture_output=True, text=True
        )
        if result.returncode != 0:
            print(f"ERROR: tabix failed: {result.stderr}", file=sys.stderr)
            sys.exit(1)
        print(f"Generated: {args.output}.tbi")

    # Generate pedigree
    generate_pedigree(SAMPLES, args.pedigree)
    print(f"Generated: {args.pedigree}")

    # Print summary
    print(f"\nSamples: {len(SAMPLES)}")
    print(f"Variants: {len(variant_lines)} ({len(normal_variants)} normal + {len(lowgq_variants)} low GQ + {len(lowdp_variants)} low DP)")
    print(f"\nSample structure:")
    print(f"  - 2 complete trios (FAM001, FAM002)")
    print(f"  - 1 duo with mother only (FAM003)")
    print(f"  - 4 unrelated individuals (FAM004-007)")
    print(f"\nTest categories covered:")
    print(f"  - Variant types (SNV, indel, multiallelic, MNP)")
    print(f"  - Depth/Quality thresholds")
    print(f"  - Mendelian inheritance (biallelic + multiallelic)")
    print(f"  - Singletons and doubletons")
    print(f"  - Ti/Tv transitions and transversions (including multiallelic)")
    print(f"  - Allele frequencies")
    print(f"  - Monomorphic variants")
    print(f"  - Compound heterozygotes")
    print(f"  - Genotype format edge cases (phased, half-calls)")
    print(f"  - Missing FORMAT fields (AD, DP, GQ)")
    print(f"  - Filter edge cases (multiple filters, missing filter)")
    print(f"  - AC = 0 after QC masking")
    print(f"  - Malformed variants (identical REF/ALT)")
    print(f"  - ID field edge cases (empty, multi-ID)")
    print(f"  - Edge cases (double-digit allele indices, star alleles, etc.)")
    print(f"\nQC failure variants:")
    print(f"  - Low GQ: All test cases duplicated with GQ=1 (failing GQ threshold)")
    print(f"    - Variant IDs have '_lowgq' suffix, TEST_CASE has '_LOWGQ' suffix")
    print(f"  - Low DP: All test cases duplicated with DP=1 (failing DP threshold)")
    print(f"    - Variant IDs have '_lowdp' suffix, TEST_CASE has '_LOWDP' suffix")


if __name__ == "__main__":
    main()
