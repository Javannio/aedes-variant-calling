#!/usr/bin/env python3
"""Choose context-filter thresholds (SITE_DP multiple, MQ0F cutoff) on TUNE data.

Objective (predeclare it before running; it is a command-line argument on purpose):
  maximise recall  s.t.  Wilson 95% LOWER bound of genotype precision >= --target
                         and retained calls >= --min-calls.
  Ties (within 1e-4 recall) -> the LEAST aggressive filter (largest multiple, then
  largest MQ0F cutoff). If nothing is feasible the script says so and reports the
  best Wilson-bound setting as "least bad" -- it does not quietly relax the target.

Inputs (repeat --pair for several TUNE cells; counts are summed before choosing):
  --pair TRUTH.vcf.gz QUERY.vcf.gz MEAN_DEPTH
    TRUTH  normalised truth VCF, one sample (phased/unphased GT)
    QUERY  per-sample pipeline VCF that ALREADY carries INFO/SITE_DP and INFO/MQ0F
           (annotate it, but do NOT apply the context filters yet)
    MEAN_DEPTH  output of mean_depth_covered.sh for that cell

Scoring is exact match on (CHROM,POS,REF,ALT): normalise both VCFs first with
`bcftools norm -f ref.fa -m -any`. Allele precision counts a wrong-genotype call as
found; genotype precision does not.

Outputs: <prefix>.grid.tsv (every grid point, includes the single-filter ablations
and the no-filter baseline) and <prefix>.chosen.json.
"""
import argparse
import gzip
import json
import math
import sys


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def vtype(ref, alt):
    return "snp" if len(ref) == 1 and len(alt) == 1 else "indel"


def dosage(gt_field):
    g = gt_field.replace("|", "/").split("/")
    if len(g) != 2 or "." in g:
        return None
    return sum(1 for x in g if x != "0")


def read_truth(path, want):
    d = {}
    for ln in opener(path):
        if ln[0] == "#":
            continue
        f = ln.rstrip("\n").split("\t")
        if "," in f[4]:
            continue
        if want != "all" and vtype(f[3], f[4]) != want:
            continue
        dos = dosage(f[9].split(":")[0])
        if dos:
            d[(f[0], int(f[1]), f[3], f[4])] = dos
    return d


def read_calls(path, want):
    out = []
    for ln in opener(path):
        if ln[0] == "#":
            continue
        f = ln.rstrip("\n").split("\t")
        if f[6] not in ("PASS", ".") or "," in f[4]:
            continue
        if want != "all" and vtype(f[3], f[4]) != want:
            continue
        fmt, vals = f[8].split(":"), f[9].split(":")
        dos = dosage(dict(zip(fmt, vals)).get("GT", "./."))
        if not dos:
            continue
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        sdp = float(info["SITE_DP"]) if "SITE_DP" in info else None
        mq0 = float(info["MQ0F"]) if "MQ0F" in info else None
        out.append(((f[0], int(f[1]), f[3], f[4]), dos, sdp, mq0))
    return out


def wilson_lower(k, n, z=1.96):
    if n == 0:
        return 0.0
    p = k / n
    den = 1 + z * z / n
    centre = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (centre - half) / den


def parse_grid(s):
    return [None if x.strip().lower() == "none" else float(x) for x in s.split(",")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pair", nargs=3, action="append", metavar=("TRUTH", "QUERY", "MEAN_DEPTH"), required=True)
    ap.add_argument("--mult", default="none,1.5,2,2.5,3", help="SITE_DP <= mult x mean depth; 'none' = off")
    ap.add_argument("--mq0", default="none,0.05,0.1,0.2,0.3,0.4,0.5", help="MQ0F <= cutoff; 'none' = off")
    ap.add_argument("--vtype", default="all", choices=["all", "snp", "indel"])
    ap.add_argument("--target", type=float, default=0.99, help="required Wilson lower bound of genotype precision")
    ap.add_argument("--min-calls", type=int, default=1000)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    mults, mq0s = parse_grid(a.mult), parse_grid(a.mq0)
    points = [(m, q) for m in mults for q in mq0s]
    tot = {p: dict(ntruth=0, found=0, correct=0, fp=0, ncalls=0) for p in points}

    for truth_p, query_p, md in a.pair:
        md = float(md)
        truth = read_truth(truth_p, a.vtype)
        calls = read_calls(query_p, a.vtype)
        if not any(c[2] is not None for c in calls):
            sys.exit(f"{query_p}: no SITE_DP annotations found - run annotate first")
        for (m, q) in points:
            t = tot[(m, q)]
            t["ntruth"] += len(truth)
            for key, dos, sdp, mq0 in calls:
                if m is not None and sdp is not None and sdp > m * md:
                    continue
                if q is not None and mq0 is not None and mq0 > q:
                    continue
                t["ncalls"] += 1
                td = truth.get(key)
                if td is None:
                    t["fp"] += 1
                else:
                    t["found"] += 1
                    if td == dos:
                        t["correct"] += 1

    rows = []
    for (m, q), t in tot.items():
        called = t["found"] + t["fp"]
        r = dict(mult="none" if m is None else m, mq0f="none" if q is None else q, **t)
        r["allele_precision"] = t["found"] / called if called else float("nan")
        r["gt_precision"] = t["correct"] / called if called else float("nan")
        r["gt_precision_wilson_lo"] = wilson_lower(t["correct"], called)
        r["recall"] = t["found"] / t["ntruth"] if t["ntruth"] else float("nan")
        r["gt_recall"] = t["correct"] / t["ntruth"] if t["ntruth"] else float("nan")
        r["feasible"] = (r["gt_precision_wilson_lo"] >= a.target) and (t["ncalls"] >= a.min_calls)
        rows.append(r)

    cols = ["mult", "mq0f", "ntruth", "ncalls", "found", "correct", "fp",
            "allele_precision", "gt_precision", "gt_precision_wilson_lo", "recall", "gt_recall", "feasible"]
    with open(a.out_prefix + ".grid.tsv", "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

    def aggressiveness(r):  # smaller = less aggressive
        m = math.inf if r["mult"] == "none" else r["mult"]
        q = math.inf if r["mq0f"] == "none" else r["mq0f"]
        return (-m, -q)

    feas = [r for r in rows if r["feasible"]]
    if feas:
        best = max(r["recall"] for r in feas)
        cand = [r for r in feas if best - r["recall"] <= 1e-4]
        pick = sorted(cand, key=aggressiveness)[0]
        status = "FEASIBLE"
    else:
        pick = max(rows, key=lambda r: r["gt_precision_wilson_lo"])
        status = "NONE_FEASIBLE"
    json.dump(dict(status=status, objective=dict(target=a.target, min_calls=a.min_calls, vtype=a.vtype),
                   chosen=pick), open(a.out_prefix + ".chosen.json", "w"), indent=2)
    print(f"{status}: mult={pick['mult']} mq0f={pick['mq0f']} recall={pick['recall']:.4f} "
          f"gt_precision={pick['gt_precision']:.4f} (Wilson lo {pick['gt_precision_wilson_lo']:.4f}) "
          f"calls={pick['ncalls']}")


if __name__ == "__main__":
    main()
