#!/usr/bin/env python3
"""Build a truth region for accuracy testing.

Extracts a region of the real reference as contig REGION_1, appends an
exact 200 kb duplicate of an internal segment as contig PARALOG_1 (a
constructed zero-mismatch paralog), plants diploid variants, and emits:
  region.fa        REGION_1 (reference) + PARALOG_1
  hap1.fa/hap2.fa  REGION_1 with haplotype-specific variants + PARALOG_1
  truth.vcf        planted variants (REGION_1 coords) with CONTEXT=unique|repeat
  unique.bed / repeat.bed  context spans on REGION_1
GQ semantics: GT 0|1 or 1|0 = het, 1|1 = hom-alt.
"""

import argparse
import random
import subprocess
import sys

ACGT = "ACGT"


def fetch(ref, fai, chrom, start, end):
    out = subprocess.run(
        ["samtools", "faidx", ref, f"{chrom}:{start}-{end}"],
        capture_output=True, text=True, check=True).stdout
    lines = out.splitlines()
    return "".join(lines[1:]).upper()


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def plant(seq, pos1, refb, altb):
    i = pos1 - 1
    assert seq[i:i + len(refb)] == refb, \
        f"ref mismatch at {pos1}: {seq[i:i+len(refb)]} != {refb}"
    return seq[:i] + altb + seq[i + len(refb):]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--dup-start", type=int, required=True,
                    help="start of the 200kb segment to duplicate (region coords, 1-based)")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--n-snps", type=int, default=6000)
    ap.add_argument("--n-indels", type=int, default=600)
    ap.add_argument("--hom-frac", type=float, default=0.30)
    ap.add_argument("--repeat-snps", type=int, default=60,
                    help="SNPs planted inside the duplicated segment's coords")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)

    rnd = random.Random(a.seed)
    seq = fetch(a.ref, a.ref + ".fai", a.chrom, a.start, a.end)
    L = len(seq)
    print(f"region {a.chrom}:{a.start}-{a.end} len={L:,}", file=sys.stderr)

    dup_len = 200_000
    dstart, dend = a.dup_start, a.dup_start + dup_len - 1   # 1-based inclusive
    paralog = seq[dstart - 1: dend]

    # reserved intervals so no two planted variants overlap (or nearly do)
    reserved = []

    def free(lo, hi, gap=12):
        return all(hi + gap < rlo or lo > rhi + gap for rlo, rhi in reserved)

    def reserve(lo, hi):
        reserved.append((lo, hi))

    def sample_positions(n, lo, hi, span=1):
        out, tries = [], 0
        while len(out) < n and tries < n * 500:
            tries += 1
            p = rnd.randint(lo, hi)
            if free(p, p + span - 1):
                reserve(p, p + span - 1)
                out.append(p)
        return sorted(out)

    uniq_pos = sample_positions(a.n_snps * 2, 151, L - 151)[: a.n_snps]
    uniq_pos = [p for p in uniq_pos if not (dstart <= p <= dend)]
    while len(uniq_pos) < a.n_snps:
        for p in sample_positions(a.n_snps, 151, L - 151):
            if not (dstart <= p <= dend) and p not in uniq_pos:
                uniq_pos.append(p)
                if len(uniq_pos) >= a.n_snps:
                    break
    uniq_pos = sorted(set(uniq_pos))[: a.n_snps]
    rep_pos = sample_positions(a.repeat_snps, dstart + 150, dend - 150)

    variants = []   # (pos1, ref, alt, kind, context)
    for p in uniq_pos:
        refb = seq[p - 1]
        alt = rnd.choice([b for b in ACGT if b != refb])
        variants.append((p, refb, alt, "snp", "unique"))
    for p in rep_pos:
        refb = seq[p - 1]
        alt = rnd.choice([b for b in ACGT if b != refb])
        variants.append((p, refb, alt, "snp", "repeat"))

    indels = []
    while len(indels) < a.n_indels:
        p = rnd.randint(400, L - 400)
        if dstart - 50 <= p <= dend + 50:
            continue
        refb = seq[p - 1]
        ln = rnd.randint(1, 10)
        if not free(p - 1, p + ln):
            continue
        reserve(p - 1, p + ln)
        if rnd.random() < 0.5:   # deletion: edit removes the bases at p..p+ln-1;
            # VCF record uses the anchor base at p-1 (REF=anchor+deleted,
            # ALT=anchor) so the truth VCF is valid for vcfeval.
            delseq = seq[p - 1: p - 1 + ln]
            anchor = seq[p - 2]
            indels.append(dict(edit=(p, delseq, ""), pos=p - 1,
                               ref=anchor + delseq, alt=anchor,
                               kind="indel", ctx="unique"))
        else:                    # insertion (REF=anchor, ALT=anchor+ins)
            ins = "".join(rnd.choice(ACGT) for _ in range(ln))
            indels.append(dict(edit=(p, seq[p - 1], seq[p - 1] + ins), pos=p,
                               ref=seq[p - 1], alt=seq[p - 1] + ins,
                               kind="indel", ctx="unique"))

    all_v = [dict(edit=(p, r, al), pos=p, ref=r, alt=al, kind=k, ctx=ctx)
             for p, r, al, k, ctx in variants] + indels
    # assign zygosity and collect per-haplotype edits; edits are applied in
    # DESCENDING position order later, so indel length changes never shift
    # the coordinates of edits still to be applied.
    h1_edits, h2_edits = [], []
    records = []
    ids = iter(range(1, len(all_v) + 1))
    for v in sorted(all_v, key=lambda x: x["pos"]):
        e = v["edit"]
        hom = rnd.random() < a.hom_frac
        if hom:
            h1_edits.append(e)
            h2_edits.append(e)
            gt = "1|1"
        else:
            gt = rnd.choice(("0|1", "1|0"))
            (h2_edits if gt == "0|1" else h1_edits).append(e)
        records.append(dict(id=next(ids), pos=v["pos"], ref=v["ref"],
                            alt=v["alt"], kind=v["kind"], ctx=v["ctx"], gt=gt))

    def apply_edits(seq, edits):
        s = seq
        for p, refb, alt in sorted(edits, key=lambda e: -e[0]):
            s = plant(s, p, refb, alt)
        return s

    h1 = apply_edits(seq, h1_edits)
    h2 = apply_edits(seq, h2_edits)

    import os
    os.makedirs(a.outdir, exist_ok=True)

    def write_fasta(path, name, s):
        with open(path, "w") as fh:
            fh.write(f">{name}\n{wrap(s)}\n")

    # region reference (unmutated REGION_1 + PARALOG_1)
    with open(f"{a.outdir}/region.fa", "w") as fh:
        fh.write(f">REGION_1\n{wrap(seq)}\n")
        fh.write(f">PARALOG_1\n{wrap(paralog)}\n")
    # per-source single-contig FASTAs for ART (fold coverage is per-contig)
    write_fasta(f"{a.outdir}/ref_region.fa", "REGION_1", seq)
    write_fasta(f"{a.outdir}/hap1_region.fa", "REGION_1", h1)
    write_fasta(f"{a.outdir}/hap2_region.fa", "REGION_1", h2)
    write_fasta(f"{a.outdir}/paralog.fa", "PARALOG_1", paralog)

    with open(f"{a.outdir}/truth.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##contig=<ID=REGION_1>\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for r in sorted(records, key=lambda x: x["pos"]):
            fh.write(f"REGION_1\t{r['pos']}\t{r['id']}\t{r['ref']}\t{r['alt']}"
                     f"\t50\t.\tCONTEXT={r['ctx']};TYPE={r['kind']}\tGT\t{r['gt']}\n")

    with open(f"{a.outdir}/unique.bed", "w") as fh:
        fh.write(f"REGION_1\t0\t{dstart - 1}\n")
        fh.write(f"REGION_1\t{dend}\t{L}\n")
    with open(f"{a.outdir}/repeat.bed", "w") as fh:
        fh.write(f"REGION_1\t{dstart - 1}\t{dend}\n")

    n_het = sum(1 for r in records if "|" in r["gt"] and r["gt"] != "1|1")
    n_hom = sum(1 for r in records if r["gt"] == "1|1")
    print(f"planted: {len(records)} variants "
          f"({len(variants)} snps, {len(indels)} indels; {n_het} het, {n_hom} hom; "
          f"{len(rep_pos)} in repeat context) -> {a.outdir}", file=sys.stderr)


if __name__ == "__main__":
    sys.exit(main())
