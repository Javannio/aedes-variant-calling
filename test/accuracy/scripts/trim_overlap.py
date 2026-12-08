#!/usr/bin/env python3
"""FASTQ-level overlap trimmer (bamUtil clipOverlap-equivalent, no deps).

For each pair, detects a suffix(R1) ~ revcomp(prefix(R2)) overlap >= 20 bp
(hamming <= 10%) and clips the overlapping segment off the 3' ends so each
genomic base is counted once. Streams gzip; preserves order, names and the
original quality strings.
"""

import argparse
import gzip
import sys

MIN_OVERLAP = 20
MAX_MM_RATE = 0.10
RC = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(RC)[::-1]


def find_overlap(r1, r2):
    r2rc = revcomp(r2)
    limit = min(len(r1), len(r2))
    for k in range(limit, MIN_OVERLAP - 1, -1):
        a, b = r1[-k:], r2rc[:k]
        if sum(x != y for x, y in zip(a, b)) <= MAX_MM_RATE * k:
            return k
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2", required=True)
    ap.add_argument("--out1", required=True)
    ap.add_argument("--out2", required=True)
    a = ap.parse_args(argv)

    op = gzip.open if a.r1.endswith(".gz") else open
    n = trimmed = dropped = 0
    with op(a.r1, "rt") as f1, op(a.r2, "rt") as f2, \
            gzip.open(a.out1, "wt") as o1, gzip.open(a.out2, "wt") as o2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().strip()
            p1 = f1.readline()
            q1 = f1.readline().rstrip("\n")
            h2 = f2.readline()
            s2 = f2.readline().strip()
            p2 = f2.readline()
            q2 = f2.readline().rstrip("\n")
            n += 1
            k = find_overlap(s1, s2)
            if k:
                trimmed += 1
                cut2 = min(k, len(s2))
                s2n, q2n = s2[: len(s2) - cut2], q2[: len(q2) - cut2]
                excess = k - cut2
                s1n, q1n = s1, q1
                if excess:
                    s1n, q1n = s1[: len(s1) - excess], q1[: len(q1) - excess]
                # a fully-overlapping pair has almost no unique sequence:
                # honest clipping leaves <15bp on either read - drop the pair
                # (parity kept: both files skip the same record index).
                if len(s1n) < 15 or len(s2n) < 15:
                    dropped += 1
                    continue
                s1, s2, q1, q2 = s1n, s2n, q1n, q2n
            o1.write(f"{h1}{s1}\n{p1}{q1}\n")
            o2.write(f"{h2}{s2}\n{p2}{q2}\n")
    print(f"[trim_overlap] {n:,} pairs, {trimmed:,} trimmed "
          f"({100 * trimmed / max(n, 1):.1f}%), "
          f"{dropped:,} pairs dropped (<15bp after clip)", file=sys.stderr)


if __name__ == "__main__":
    sys.exit(main())
