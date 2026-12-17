#!/usr/bin/env python3
"""Per-unique-truth-site BAM depth, joined against the F0/F3 call sets.

B3 (recall among callable truth) and B7 (F3 recall loss) support. Depth is
samtools depth at the exact truth position (default read-exclusion flags,
matching samtools coverage conventions); a truth site is callable at
--min-dp (default 10). A truth site counts as found only on an exact
CHROM/POS/REF/ALT match in a PASS call (wrong genotype still counts as
found, matching the B1 allele-level semantics).
"""

import argparse
import gzip
import json
import os
import subprocess
import sys
import tempfile


def read_truth_unique(path):
    op = gzip.open if path.endswith(".gz") else open
    out = {}
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10 or "," in p[4]:
                continue
            if "CONTEXT=" in p[7] and "CONTEXT=unique" not in p[7]:
                continue
            out[(p[0], int(p[1]))] = (p[3], p[4])
    return out


def found_alleles(vcf):
    v = subprocess.Popen(["bcftools", "view", "-f", "PASS", vcf],
                         stdout=subprocess.PIPE, text=True)
    q = subprocess.run(["bcftools", "query", "-f",
                        "%CHROM\t%POS\t%REF\t%ALT\n"],
                       stdin=v.stdout, capture_output=True, text=True).stdout
    v.stdout.close()
    v.wait()
    out = set()
    for line in q.splitlines():
        p = line.split("\t")
        if len(p) >= 4:
            out.add((p[0], int(p[1]), p[2], p[3]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--calls", required=True, help="F0 (unfiltered) VCF")
    ap.add_argument("--calls-f3", default=None, help="context-filtered VCF")
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    truth = read_truth_unique(a.truth)
    with tempfile.NamedTemporaryFile("wt", suffix=".bed", delete=False) as tf:
        for (chrom, pos) in truth:
            tf.write(f"{chrom}\t{pos - 1}\t{pos}\n")
        bed = tf.name
    try:
        d = subprocess.run(["samtools", "depth", "-a", "-b", bed, a.bam],
                           capture_output=True, text=True, check=True).stdout
    finally:
        os.unlink(bed)
    depth = {}
    for line in d.splitlines():
        p = line.split("\t")
        if len(p) >= 3:
            depth[(p[0], int(p[1]))] = int(p[2])

    truth_alleles = {k + v for k, v in truth.items()}
    callable_pos = {k for k in truth if depth.get(k, 0) >= a.min_dp}
    f0 = found_alleles(a.calls)
    f3 = found_alleles(a.calls_f3) if a.calls_f3 else set()

    def count_found(calls):
        return sum(1 for x in calls
                   if x in truth_alleles and (x[0], x[1]) in callable_pos)

    found0, found3 = count_found(f0), count_found(f3)
    res = dict(
        n_truth_unique=len(truth), n_callable=len(callable_pos), min_dp=a.min_dp,
        found_f0=found0, found_f3=found3,
        recall_callable_f0=(found0 / len(callable_pos)) if callable_pos else None,
        recall_callable_f3=(found3 / len(callable_pos)) if callable_pos else None,
    )
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
