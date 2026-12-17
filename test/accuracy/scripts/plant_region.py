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
    ap.add_argument("--collapsed-start", type=int, default=0,
                    help="region coords of a segment the SAMPLE carries twice "
                         "but the reference carries once (0 = none): reads from "
                         "an extra unmutated copy are simulated on top of the "
                         "in-place reads, giving ~2x depth there")
    ap.add_argument("--collapsed-len", type=int, default=100_000)
    ap.add_argument("--collapsed-snps", type=int, default=40,
                    help="SNPs planted inside the collapsed segment's coords")
    ap.add_argument("--diverged-start", type=int, default=0,
                    help="region coords of a 100kb source segment whose "
                         "SAMPLE carries near-copies at --diverged-levels "
                         "(reference keeps only the in-place copy; reads "
                         "from the diverged copies map back here with "
                         "mismatches - the controlled model of the natural "
                         "repeat failure; 0 = none)")
    ap.add_argument("--diverged-levels", default="0.005,0.01,0.02",
                    help="comma list of divergence levels for the copies")
    ap.add_argument("--diverged-snps", type=int, default=40,
                    help="SNPs planted inside the diverged source span")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)

    rnd = random.Random(a.seed)
    seq = fetch(a.ref, a.ref + ".fai", a.chrom, a.start, a.end)
    L = len(seq)
    print(f"region {a.chrom}:{a.start}-{a.end} len={L:,}", file=sys.stderr)

    dup_len = 200_000
    dstart, dend = a.dup_start, a.dup_start + dup_len - 1   # 1-based inclusive
    paralog = seq[dstart - 1: dend]

    # collapsed segment: present once in the reference at its coords, but
    # the sample carries a second (unmutated) copy - simulated reads from
    # that copy map back here, so in-place hets see ~2x depth with halved AF.
    # Truth inside is ambiguous by construction: B6 measures how often F1
    # (HIGH_DEPTH) masks the calls there, not accuracy.
    use_collapsed = a.collapsed_start > 0
    cstart, cend = (a.collapsed_start,
                    a.collapsed_start + a.collapsed_len - 1) if use_collapsed \
        else (0, 0)
    if use_collapsed:
        assert not (dstart <= cstart <= dend or dstart <= cend <= dend), \
            "collapsed segment must not overlap the paralog duplicate"
        assert cend < L - 150, "collapsed segment out of range"

    # diverged near-copies: the reference keeps only the in-place segment;
    # the sample carries near-copies at each divergence level. Reads from
    # those copies map back with mismatches, so a planted ALT in the span
    # tends to map uniquely while REF-supporting reads stay ambiguous -
    # the controlled model of v1's natural-repeat zygosity failure.
    div_levels = [float(x) for x in a.diverged_levels.split(",") if x.strip()]
    use_diverged = a.diverged_start > 0
    vstart, vend = (a.diverged_start,
                    a.diverged_start + 100_000 - 1) if use_diverged else (0, 0)
    if use_diverged:
        assert not (dstart <= vstart <= dend or dstart <= vend <= dend), \
            "diverged span must not overlap the paralog duplicate"
        if use_collapsed:
            assert not (cstart <= vstart <= cend or cstart <= vend <= cend), \
                "diverged span must not overlap the collapsed segment"
        assert vend < L - 150, "diverged span out of range"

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

    def in_special(p):
        if dstart <= p <= dend:
            return "repeat"
        if use_collapsed and cstart <= p <= cend:
            return "collapsed"
        if use_diverged and vstart <= p <= vend:
            return "diverged"
        return None

    uniq_pos = sample_positions(a.n_snps * 2, 151, L - 151)[: a.n_snps]
    uniq_pos = [p for p in uniq_pos if in_special(p) is None]
    while len(uniq_pos) < a.n_snps:
        for p in sample_positions(a.n_snps, 151, L - 151):
            if in_special(p) is None and p not in uniq_pos:
                uniq_pos.append(p)
                if len(uniq_pos) >= a.n_snps:
                    break
    uniq_pos = sorted(set(uniq_pos))[: a.n_snps]
    rep_pos = sample_positions(a.repeat_snps, dstart + 150, dend - 150)
    col_pos = (sample_positions(a.collapsed_snps, cstart + 150, cend - 150)
               if use_collapsed and cend - cstart > 300 else [])
    div_pos = (sample_positions(a.diverged_snps, vstart + 150, vend - 150)
               if use_diverged else [])

    variants = []   # (pos1, ref, alt, kind, context)
    for p in uniq_pos:
        refb = seq[p - 1]
        alt = rnd.choice([b for b in ACGT if b != refb])
        variants.append((p, refb, alt, "snp", "unique"))
    for p in rep_pos:
        refb = seq[p - 1]
        alt = rnd.choice([b for b in ACGT if b != refb])
        variants.append((p, refb, alt, "snp", "repeat"))
    for p in col_pos:
        refb = seq[p - 1]
        alt = rnd.choice([b for b in ACGT if b != refb])
        variants.append((p, refb, alt, "snp", "collapsed"))
    for p in div_pos:
        refb = seq[p - 1]
        alt = rnd.choice([b for b in ACGT if b != refb])
        variants.append((p, refb, alt, "snp", "diverged"))

    indels = []
    while len(indels) < a.n_indels:
        p = rnd.randint(400, L - 400)
        if in_special(p) == "repeat" or (use_collapsed and
                                         cstart - 50 <= p <= cend + 50):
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
    # collapsed-copy source: the segment sequence (reference state), emitted
    # only when a collapsed segment is requested; empty file otherwise
    if use_collapsed:
        write_fasta(f"{a.outdir}/collapsed.fa", "COLLAPSED_1",
                    seq[cstart - 1: cend])
    else:
        open(f"{a.outdir}/collapsed.fa", "w").close()
    # diverged near-copies: the source segment (unmutated reference state)
    # with random mismatches at each level - emitted as single-contig
    # read sources; empty files when no diverged span is requested
    if use_diverged:
        for i, lvl in enumerate(div_levels, start=1):
            s = list(seq[vstart - 1: vend])
            n_mm = max(1, int(len(s) * lvl))
            for _ in range(n_mm):
                j = rnd.randrange(len(s))
                s[j] = rnd.choice([b for b in ACGT if b != s[j]])
            write_fasta(f"{a.outdir}/diverged_{i}.fa", f"DIVERGED_{i}",
                        "".join(s))
    else:
        for i in range(1, 4):
            open(f"{a.outdir}/diverged_{i}.fa", "w").close()

    with open(f"{a.outdir}/truth.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##contig=<ID=REGION_1>\n')
        fh.write('##INFO=<ID=CONTEXT,Number=1,Type=String,'
                 'Description="unique|repeat|collapsed|diverged">\n')
        fh.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="snp|indel">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for r in sorted(records, key=lambda x: x["pos"]):
            fh.write(f"REGION_1\t{r['pos']}\t{r['id']}\t{r['ref']}\t{r['alt']}"
                     f"\t50\t.\tCONTEXT={r['ctx']};TYPE={r['kind']}\tGT\t{r['gt']}\n")

    # unique context = the complement of every special span
    special = [(dstart - 1, dend)]
    if use_collapsed:
        special.append((cstart - 1, cend))
    if use_diverged:
        special.append((vstart - 1, vend))
    special.sort()
    with open(f"{a.outdir}/unique.bed", "w") as fh:
        cur = 0
        for lo, hi in special:
            if lo > cur:
                fh.write(f"REGION_1\t{cur}\t{lo}\n")
            cur = max(cur, hi)
        if cur < L:
            fh.write(f"REGION_1\t{cur}\t{L}\n")
    with open(f"{a.outdir}/repeat.bed", "w") as fh:
        fh.write(f"REGION_1\t{dstart - 1}\t{dend}\n")
    with open(f"{a.outdir}/collapsed.bed", "w") as fh:
        if use_collapsed:
            fh.write(f"REGION_1\t{cstart - 1}\t{cend}\n")
    with open(f"{a.outdir}/diverged.bed", "w") as fh:
        if use_diverged:
            fh.write(f"REGION_1\t{vstart - 1}\t{vend}\n")

    n_het = sum(1 for r in records if "|" in r["gt"] and r["gt"] != "1|1")
    n_hom = sum(1 for r in records if r["gt"] == "1|1")
    print(f"planted: {len(records)} variants "
          f"({len(variants)} snps, {len(indels)} indels; {n_het} het, {n_hom} hom; "
          f"{len(rep_pos)} in repeat, {len(col_pos)} in collapsed, "
          f"{len(div_pos)} in diverged context) -> {a.outdir}", file=sys.stderr)


if __name__ == "__main__":
    sys.exit(main())
