#!/usr/bin/env python3
"""Annotate a filtered VCF with per-site context (SITE_DP, MQ0F) from a
site_context.py TSV, without applying any filter (tuning evidence).

Keeps every existing FILTER value; adds INFO/SITE_DP and INFO/MQ0F so the
offline tuner can evaluate the whole threshold grid from one annotated VCF.
"""

import argparse
import gzip
import sys


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--ctx", required=True, help="site_context TSV (gz or plain)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    op = gzip.open if a.ctx.endswith(".gz") else open
    ctx = {}
    with op(a.ctx, "rt") as fh:
        header = None
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if header is None:
                header = p
                continue
            row = dict(zip(header, p))
            key = (row.get("chrom", row.get("#chrom")), int(row["pos"]))
            ctx[key] = (row.get("site_dp", row.get("SITE_DP")),
                        row.get("mq0f", row.get("MQ0F")))

    with gzip.open(a.vcf, "rt") as fin, gzip.open(a.out, "wt") as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
                continue
            if line.startswith("#CHROM"):
                fout.write('##INFO=<ID=SITE_DP,Number=1,Type=Integer,'
                           'Description="Reads covering site (mpileup, '
                           'DUP/secondary excluded)">\n')
                fout.write('##INFO=<ID=MQ0F,Number=1,Type=Float,'
                           'Description="Fraction of covering reads with '
                           'MAPQ 0">\n')
                fout.write(line)
                continue
            p = line.rstrip("\n").split("\t")
            key = (p[0], int(p[1]))
            if key in ctx:
                sdp, mq0f = ctx[key]
                info = p[7]
                if sdp not in (None, "", "."):
                    info += f";SITE_DP={sdp}"
                if mq0f not in (None, "", "."):
                    info += f";MQ0F={mq0f}"
                p[7] = info
            fout.write("\t".join(p) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
