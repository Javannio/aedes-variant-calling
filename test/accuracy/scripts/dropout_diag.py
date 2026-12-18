#!/usr/bin/env python3
"""MQ0F dropout diagnostic (pre-declared report-only; plan section 3).

For every dip cell with retained evidence: classify unique-context truth
hets by the F0 call genotype (correct het / het->hom-alt / missed), then
measure SITE_DP and MQ0F at those sites from the retained truth-sites BAM
slice, using the same mpileup logic as site_context.py. The v1 evidence
predicted dropout sites ~0.2-0.5 MQ0F and correct hets ~0; the plan says
to treat that prediction as unresolved until measured on natural blocks.
Calls whose ALT differs from truth are false positives, not zygosity
errors, and are excluded from the het->hom class.
"""

import argparse
import glob
import gzip
import os
import statistics
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SITE_CONTEXT = os.path.join(HERE, "..", "..", "..", "workflow", "scripts",
                            "site_context.py")


def read_truth_hets(path):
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
            gt = p[9].split(":")[0].replace("|", "/")
            if sorted(gt.split("/")) != ["0", "1"]:
                continue
            out[(p[0], int(p[1]))] = (p[3], p[4])
    return out


def read_calls(path):
    v = subprocess.Popen(["bcftools", "view", "-f", "PASS", path],
                         stdout=subprocess.PIPE, text=True)
    q = subprocess.run(["bcftools", "query", "-f",
                        "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"],
                       stdin=v.stdout, capture_output=True, text=True).stdout
    v.stdout.close()
    v.wait()
    out = {}
    for line in q.splitlines():
        p = line.split("\t")
        if len(p) < 5:
            continue
        out[(p[0], int(p[1]))] = (p[2], p[3], p[4].replace("|", "/"))
    return out


def site_ctx(bam, ref, vcf):
    fd, out = tempfile.mkstemp(suffix=".tsv")
    os.close(fd)
    subprocess.run([sys.executable, SITE_CONTEXT, "--bam", bam,
                    "--ref", ref, "--vcf", vcf, "--out", out],
                   check=True, capture_output=True, text=True)
    d = {}
    with open(out) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                d[(p[0], int(p[1]))] = (int(p[2]), float(p[3]))
    os.unlink(out)
    return d


def summarise(vals):
    if not vals:
        return dict(n=0, mean_mq0f=None, median_mq0f=None,
                    frac_gt02=None, mean_sitedp=None)
    mq = [v[1] for v in vals]
    return dict(n=len(vals),
                mean_mq0f=round(statistics.fmean(mq), 4),
                median_mq0f=round(statistics.median(mq), 4),
                frac_gt02=round(sum(1 for x in mq if x > 0.2) / len(mq), 4),
                mean_sitedp=round(statistics.fmean(v[0] for v in vals), 1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", required=True, help="accuracy outdir")
    ap.add_argument("--lib", default="normal")
    ap.add_argument("--min-depth", type=int, default=10)
    a = ap.parse_args(argv)

    pools = {"correct_het": [], "het_to_hom": [], "missed_het": []}
    print("cell\tclass\tn\tmean_mq0f\tmedian_mq0f\tfrac_mq0f>0.2\t"
          "mean_SITE_DP")
    for bam in sorted(glob.glob(os.path.join(
            a.runs, "*", f"dip_*x_{a.lib}_*", "evidence",
            "truth_sites.bam"))):
        cell = os.path.dirname(os.path.dirname(bam))
        region = cell.split(os.sep)[-2]
        truth_p = os.path.join(a.runs, region, "prep", "truth.vcf.gz")
        ref = os.path.join(a.runs, region, "prep", "region.fa")
        calls_p = os.path.join(cell, "variants", "cohort.filtered.vcf.gz")
        if not (os.path.exists(truth_p) and os.path.exists(calls_p)
                and os.path.exists(ref)):
            continue
        name = f"{region}/{os.path.basename(cell)}"
        hets = read_truth_hets(truth_p)
        calls = read_calls(calls_p)
        ctx = site_ctx(bam, ref, calls_p)
        cls = {"correct_het": [], "het_to_hom": [], "missed_het": []}
        for key, (tref, talt) in hets.items():
            c = calls.get(key)
            if c is None or c[0] == "." or c[1] == ".":
                cls["missed_het"].append(key)
                continue
            if c[0] != tref or c[1] != talt:
                continue
            gt = sorted(c[2].split("/"))
            if gt == ["0", "1"]:
                cls["correct_het"].append(key)
            elif gt == ["1", "1"]:
                cls["het_to_hom"].append(key)
        for k, keys in cls.items():
            vals = [ctx[key] for key in keys if key in ctx]
            pools[k].extend(vals)
            s = summarise(vals)
            print(f"{name}\t{k}\t{s['n']}\t{s['mean_mq0f']}\t"
                  f"{s['median_mq0f']}\t{s['frac_gt02']}\t"
                  f"{s['mean_sitedp']}")

    print("\n# pooled (all cells, {} library)".format(a.lib))
    for k, vals in pools.items():
        s = summarise(vals)
        print(f"POOLED\t{k}\t{s['n']}\t{s['mean_mq0f']}\t{s['median_mq0f']}"
              f"\t{s['frac_gt02']}\t{s['mean_sitedp']}")
    print("# report-only; v1 prediction: dropout ~0.2-0.5 MQ0F, "
          "correct hets ~0. Mechanism stated unresolved in the plan.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
