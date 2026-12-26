#!/usr/bin/env python3
"""Two-contig decoy regression test: MAPQ0_ONLY -> OK when the decoy is masked.

Reproduces the F1534C paralog mechanism in miniature: a contig plus an
identical reverse-complement decoy contig in the same reference force every
read over the target to MAPQ 0 (targeted-sites status MAPQ0_ONLY). N-masking
the decoy and realigning the SAME reads must flip the report to OK with the
planted allele fraction intact. Exercises the real production path:
bwa mem -> samtools sort -> samtools mpileup (-x -B, two passes) ->
pileup_report.py targets.

    python tests/test_paralog_decoy.py
"""

import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
COMP = str.maketrans("ACGTN", "TGCAN")

N_READS = 40
READ_LEN = 60
TARGET_POS = 501          # 1-based on chrK (0-based 500)
CONTIG_LEN = 1000


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"command failed: {' '.join(map(str, cmd))}\n{r.stderr[-1500:]}")
    return r


def build_reference(tmp, name, mask_decoy):
    """chrK plus decoy_contig = revcomp(chrK), or N-masked if mask_decoy."""
    rng = random.Random(7)
    chrk = [rng.choice("ACGT") for _ in range(CONTIG_LEN)]
    chrk[TARGET_POS - 1] = "A"
    chrk = "".join(chrk)
    decoy = "N" * CONTIG_LEN if mask_decoy else chrk.translate(COMP)[::-1]
    fa = Path(tmp) / f"{name}.fa"
    with open(fa, "w") as fh:
        fh.write(">chrK\n")
        for i in range(0, CONTIG_LEN, 60):
            fh.write(chrk[i:i + 60] + "\n")
        fh.write(">decoy_contig\n")
        for i in range(0, CONTIG_LEN, 60):
            fh.write(decoy[i:i + 60] + "\n")
    run(["bwa", "index", str(fa)])
    run(["samtools", "faidx", str(fa)])
    return fa, chrk


def build_fastq(tmp, chrk):
    """N_READS single-end reads, all covering TARGET_POS; 16 carry the C alt."""
    fq = Path(tmp) / "reads.fq"
    n_alt = 0
    with open(fq, "w") as fh:
        for i in range(N_READS):
            start = 442 + i                      # all reads cover position 501
            seq = list(chrk[start:start + READ_LEN])
            is_alt = (i % 5) in (0, 1)
            if is_alt:
                seq[TARGET_POS - 1 - start] = "C"
                n_alt += 1
            fh.write(f"@read_{i}\n{''.join(seq)}\n+\n{'I' * READ_LEN}\n")
    assert n_alt == 16, n_alt
    return fq


def align(fq, ref, tmp, name):
    bam = Path(tmp) / f"{name}.bam"
    sam = subprocess.run(
        ["bwa", "mem", str(ref), str(fq)],
        capture_output=True, text=True, check=True).stdout
    sort = subprocess.run(["samtools", "sort", "-o", str(bam), "-"],
                          input=sam, capture_output=True, text=True, check=True)
    run(["samtools", "index", str(bam)])
    return bam


def targeted_report(bam, ref, tmp, name):
    out = Path(tmp) / f"{name}.tsv"
    targets = Path(tmp) / "targets.json"
    if not targets.exists():
        targets.write_text(json.dumps(
            [{"name": "tgt", "chrom": "chrK", "pos": TARGET_POS,
              "ref": "A", "alt": "C"}]))
    run([sys.executable, str(REPO / "workflow" / "scripts" / "pileup_report.py"),
         "targets", "--sample", "s1", "--bam", str(bam), "--ref", str(ref),
         "--fai", str(ref) + ".fai", "--targets", str(targets),
         "--out", str(out)])
    with open(out) as fh:
        lines = fh.read().strip().split("\n")
    header = lines[0].split("\t")
    return dict(zip(header, lines[1].split("\t")))


def main():
    tmp = tempfile.mkdtemp(prefix="paralog_decoy_")

    raw_ref, chrk = build_reference(tmp, "raw", mask_decoy=False)
    masked_ref, _ = build_reference(tmp, "masked", mask_decoy=True)
    fq = build_fastq(tmp, chrk)

    # 1. raw reference (decoy present): every target read is MAPQ 0
    raw_bam = align(fq, raw_ref, tmp, "raw")
    row = targeted_report(raw_bam, raw_ref, tmp, "raw_report")
    assert row["status"] == "MAPQ0_ONLY", row
    assert float(row["mapq0_fraction"]) == 1.0, row
    acgt = int(row["depth_acgt"])
    assert 0 < acgt <= N_READS, row          # primaries split between copies
    print(f"ok: raw reference -> MAPQ0_ONLY "
          f"(acgt={acgt}, mapq0_fraction={row['mapq0_fraction']})")

    # 2. masked decoy, SAME reads realigned: unique mapping, OK, AF intact
    masked_bam = align(fq, masked_ref, tmp, "masked")
    row = targeted_report(masked_bam, masked_ref, tmp, "masked_report")
    assert row["status"] == "OK", row
    assert float(row["mapq0_fraction"]) == 0.0, row
    assert int(row["depth_acgt"]) == N_READS, row
    assert int(row["ref_count"]) == 24 and int(row["alt_count"]) == 16, row
    assert abs(float(row["af_alt"]) - 0.4) < 1e-6, row
    print(f"ok: masked decoy -> OK (depth={row['depth_acgt']}, "
          f"ref={row['ref_count']}, alt={row['alt_count']}, "
          f"af_alt={row['af_alt']})")

    print("\nParalog-decoy regression test passed: MAPQ0_ONLY -> OK on masking.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
