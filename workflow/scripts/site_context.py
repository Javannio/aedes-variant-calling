#!/usr/bin/env python3
"""Annotate variant sites with mapping context from the BAM.

For every position in a VCF it reports, from `samtools mpileup`:
  SITE_DP  reads covering the site (same read exclusions as `samtools coverage`:
           UNMAP, SECONDARY, QCFAIL, DUP), so it is comparable to the mean depth
           computed by `mean_depth_covered.sh`.
  MQ0F     fraction of those reads with MAPQ 0.

Why: reads from collapsed or duplicated repeats pile up on one copy. That shows
up as excess depth (SITE_DP) and/or many multi-mapped reads (MQ0F), even when
the caller assigns a confident GQ.

Output: bgzip-ready TSV with columns CHROM POS SITE_DP MQ0F (no header, sorted
in VCF order) -> `bgzip` + `tabix -s1 -b2 -e2` -> `bcftools annotate`.
Sites with no usable reads are omitted (left missing in the VCF).
"""
import argparse
import subprocess
import sys
import tempfile


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--out", required=True, help="output TSV (plain text)")
    ap.add_argument("--max-depth", type=int, default=100000, help="samtools mpileup -d cap")
    a = ap.parse_args()

    # 1. single-base BED of the VCF positions (deduplicated, VCF order)
    q = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\t%POS0\t%POS\n", a.vcf],
        check=True, capture_output=True, text=True,
    )
    seen, lines = set(), []
    for ln in q.stdout.splitlines():
        if ln not in seen:
            seen.add(ln)
            lines.append(ln)
    if not lines:
        open(a.out, "w").close()
        return

    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as bed:
        bed.write("\n".join(lines) + "\n")
        bed_path = bed.name

    # 2. mpileup with all base/mapping qualities kept; -s appends a MAPQ column
    cmd = ["samtools", "mpileup", "-l", bed_path, "-f", a.ref, "-s",
           "-Q", "0", "-q", "0", "-d", str(a.max_depth), a.bam]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    n = 0
    with open(a.out, "w") as out:
        for ln in p.stdout:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            mq = f[6]
            depth = len(mq)
            if depth == 0:
                continue
            mq0 = mq.count("!")          # '!' = chr(33) = MAPQ 0
            out.write(f"{f[0]}\t{f[1]}\t{depth}\t{mq0 / depth:.4f}\n")
            n += 1
    rc = p.wait()
    if rc != 0:
        sys.exit(f"samtools mpileup failed (rc={rc})")
    print(f"site_context: {n} of {len(lines)} sites annotated", file=sys.stderr)


if __name__ == "__main__":
    main()
