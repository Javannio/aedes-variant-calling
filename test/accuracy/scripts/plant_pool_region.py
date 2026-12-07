#!/usr/bin/env python3
"""Build the pool-layer truth region.

REGION_1 = the real 600 kb VGSC segment (NC_035109.1:315.9-316.5 Mb,
containing the three kdr codons at their real offsets); PARALOG_1 = the
real NW_018735214.1 (the actual 0-mismatch paralog of the F1534C window).
Also writes the all-alt haplotype (all three codon alts planted) for
pool-mixture simulation, and a targets YAML fragment with REGION_1 coords.
"""

import argparse
import subprocess
import sys

CODES = {"V410L": ("C", "A"), "V1016I": ("C", "T"), "F1534C": ("A", "C")}


def fetch(ref, spec):
    out = subprocess.run(["samtools", "faidx", ref, spec],
                         capture_output=True, text=True, check=True).stdout
    lines = out.splitlines()
    return "".join(lines[1:]).upper()


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--chrom", default="NC_035109.1")
    ap.add_argument("--start", type=int, default=315_900_000)
    ap.add_argument("--end", type=int, default=316_500_000)
    ap.add_argument("--paralog", default="NW_018735214.1")
    ap.add_argument("--paralog-len", type=int, default=20_000)
    ap.add_argument("--codons", required=True,
                    help="name:pos:ref:alt comma list (absolute coords)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)

    import os
    os.makedirs(a.outdir, exist_ok=True)
    seg = fetch(a.ref, f"{a.chrom}:{a.start}-{a.end}")
    par = fetch(a.ref, f"{a.paralog}:1-{a.paralog_len}")
    print(f"VGSC segment {len(seg):,} bp; paralog {a.paralog} first "
          f"{len(par):,} bp", file=sys.stderr)

    with open(f"{a.outdir}/region.fa", "w") as fh:
        fh.write(f">REGION_1\n{wrap(seg)}\n>PARALOG_1\n{wrap(par)}\n")
    with open(f"{a.outdir}/ref_region.fa", "w") as fh:
        fh.write(f">REGION_1\n{wrap(seg)}\n")
    with open(f"{a.outdir}/paralog.fa", "w") as fh:
        fh.write(f">PARALOG_1\n{wrap(par)}\n")

    alt = list(seg)
    targets = []
    for spec in a.codons.split(","):
        name, pos, refb, altb = spec.split(":")
        off = int(pos) - a.start          # 0-based offset in REGION_1
        assert seg[off] == refb, f"{name}: ref {seg[off]} != {refb}"
        alt[off] = altb
        targets.append((name, off + 1, refb, altb))   # 1-based for VCF/BED
        print(f"{name}: REGION_1:{off+1} {refb}>{altb}", file=sys.stderr)
    with open(f"{a.outdir}/althap_region.fa", "w") as fh:
        fh.write(f">REGION_1\n{wrap(''.join(alt))}\n")

    with open(f"{a.outdir}/pool_targets.yaml", "w") as fh:
        fh.write("reporting:\n  targets:\n")
        for name, p, refb, altb in targets:
            fh.write(f"    - {{name: {name}, chrom: REGION_1, pos: {p}, "
                     f"ref: {refb}, alt: {altb}}}\n")
    with open(f"{a.outdir}/codons.tsv", "w") as fh:
        fh.write("name\tregion_pos\tref\talt\n")
        for name, p, refb, altb in targets:
            fh.write(f"{name}\t{p}\t{refb}\t{altb}\n")


if __name__ == "__main__":
    sys.exit(main())
