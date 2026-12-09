#!/usr/bin/env python3
"""Pick genome blocks for the accuracy suite and split them into TUNE and TEST.

Why: the v1 suite used one clean TUNE block and one repeat-collapsed TEST block, so
filters that only matter in repeats could not be tuned (TUNE had nothing to tune
against) and the TEST result was one block, not a distribution. Here blocks are
sampled across the chromosomes, scored for repeat content, divided into repeat
tertiles, and each tertile is split half/half into TUNE and TEST with a fixed seed.
Both roles therefore contain clean AND repeat-rich DNA.

Repeat content = soft-masked (lowercase) fraction of the reference FASTA, or the
overlap with --repeat-bed if given. If every block comes out ~0 the reference is not
soft-masked: supply --repeat-bed (RepeatMasker) instead.

Commit the output TSV and its SHA-256 BEFORE running any cell, and do not edit it.
"""
import argparse
import hashlib
import random
import subprocess
import sys


def read_fai(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path)}


def load_bed(path):
    iv = {}
    for l in open(path):
        f = l.split("\t")
        if len(f) >= 3:
            iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for k in iv:
        iv[k].sort()
    return iv


def bed_fraction(iv, chrom, s, e):
    cov = 0
    for a, b in iv.get(chrom, []):
        if b <= s:
            continue
        if a >= e:
            break
        cov += min(b, e) - max(a, s)
    return cov / (e - s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chroms", required=True, help="comma-separated, e.g. NC_035107.1,NC_035108.1,NC_035109.1")
    ap.add_argument("--block-bp", type=int, default=5_000_000)
    ap.add_argument("--n-blocks", type=int, default=24, help="even number; split evenly across 3 repeat tertiles")
    ap.add_argument("--max-n-frac", type=float, default=0.2)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--repeat-bed")
    ap.add_argument("--tune-seed-start", type=int, default=100)
    ap.add_argument("--test-seed-start", type=int, default=300)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.n_blocks % 6:
        sys.exit("--n-blocks must be a multiple of 6 (3 tertiles x TUNE/TEST)")

    lens = read_fai(a.fasta + ".fai")
    chroms = a.chroms.split(",")
    rng = random.Random(a.seed)
    iv = load_bed(a.repeat_bed) if a.repeat_bed else None

    blocks, tries = [], 0
    while len(blocks) < a.n_blocks and tries < 5000:
        tries += 1
        c = rng.choice(chroms)
        if lens[c] <= a.block_bp:
            continue
        s = rng.randrange(0, lens[c] - a.block_bp)
        e = s + a.block_bp
        if any(b["chrom"] == c and not (e <= b["start"] or s >= b["end"]) for b in blocks):
            continue
        seq = subprocess.run(["samtools", "faidx", a.fasta, f"{c}:{s + 1}-{e}"],
                             check=True, capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "")
        n_frac = seq.upper().count("N") / len(seq)
        if n_frac > a.max_n_frac:
            continue
        rep = bed_fraction(iv, c, s, e) if iv else sum(ch.islower() for ch in seq) / len(seq)
        blocks.append(dict(chrom=c, start=s, end=e, repeat_frac=rep, n_frac=n_frac))
    if len(blocks) < a.n_blocks:
        sys.exit(f"only found {len(blocks)} usable blocks")
    if max(b["repeat_frac"] for b in blocks) < 0.01:
        print("WARNING: repeat fraction ~0 everywhere - reference is not soft-masked; use --repeat-bed", file=sys.stderr)

    blocks.sort(key=lambda b: b["repeat_frac"])
    per = a.n_blocks // 3
    nt = {"TUNE": 0, "TEST": 0}
    for t in range(3):
        grp = blocks[t * per:(t + 1) * per]
        rng.shuffle(grp)
        for i, b in enumerate(grp):
            b["tertile"] = ["low", "mid", "high"][t]
            b["role"] = "TUNE" if i < per // 2 else "TEST"
    for b in blocks:
        base = a.tune_seed_start if b["role"] == "TUNE" else a.test_seed_start
        b["seed"] = base + nt[b["role"]]
        nt[b["role"]] += 1
    blocks.sort(key=lambda b: (b["role"], b["chrom"], b["start"]))

    cols = ["block_id", "role", "tertile", "chrom", "start", "end", "repeat_frac", "n_frac", "seed"]
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for i, b in enumerate(blocks, 1):
            b["block_id"] = f"B{i:02d}"
            out.write("\t".join(f"{b[c]:.4f}" if isinstance(b[c], float) else str(b[c]) for c in cols) + "\n")
    print("sha256", hashlib.sha256(open(a.out, "rb").read()).hexdigest(), a.out)


if __name__ == "__main__":
    main()
