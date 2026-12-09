#!/usr/bin/env python3
"""Score one accuracy cell against its truth VCF.

Two independent measurements:
  1. rtg vcfeval precision/recall/F1 for SNPs and indels, separately for
     the unique and the repeat (paralog) context BEDs.
  2. A direct genotype join: TP / het-sensitivity / het->hom dropout /
     GQ-binned empirical error rates. Null cells count raw false positives.

Claim thresholds are the ones pre-declared in test/accuracy/README.md
(evaluated here per cell; the grid summary aggregates across seeds).
"""

import argparse
import json
import os
import subprocess
import sys


def rtg_vcfeval(truth, calls, sdf, bed, out):
    import shutil
    shutil.rmtree(out, ignore_errors=True)
    name = subprocess.run(["bcftools", "query", "-l", calls],
                          capture_output=True, text=True, check=True).stdout.strip()
    r = subprocess.run(
        ["rtg", "vcfeval", "-b", truth, "-c", calls, "-t", sdf,
         "--evaluation-regions", bed, "-o", out, "--sample", f"SAMPLE,{name}"],
        capture_output=True, text=True)
    if not os.path.exists(os.path.join(out, "summary.txt")):
        sys.stderr.write(r.stderr[-1500:] + "\n")
        return None
    res = {}
    spath = os.path.join(out, "summary.txt")
    if not os.path.exists(spath):
        sys.stderr.write(r.stderr[-1500:] + "\n")
        return None
    with open(spath) as fh:
        lines = [l for l in fh.read().splitlines() if l.strip("-")]
    # format: Threshold True-pos-baseline True-pos-call False-pos False-neg
    #         Precision Sensitivity F-measure
    for line in lines[1:]:
        parts = line.split()
        if len(parts) >= 8 and parts[0] == "None":
            res["all"] = dict(tp=int(parts[1]), fp=int(parts[3]), fn=int(parts[4]),
                              prec=parts[5], rec=parts[6], f1=parts[7])
    # per-type counts straight from the emitted vcfeval VCFs
    for typ, fname in (("snp", None),):
        pass
    def count_types(path):
        n = dict(snp=0, indel=0)
        if not os.path.exists(path):
            return None
        q = subprocess.run(["bcftools", "query", "-f", "%REF\t%ALT\n", path],
                           capture_output=True, text=True).stdout
        for line in q.splitlines():
            r, al = line.split("\t")[:2]
            n["snp" if len(r) == 1 and len(al) == 1 else "indel"] += 1
        return n
    tp = count_types(os.path.join(out, "tp-baseline.vcf.gz"))
    fp = count_types(os.path.join(out, "fp.vcf.gz"))
    fn = count_types(os.path.join(out, "fn.vcf.gz"))
    if tp and fp and fn:
        for t in ("snp", "indel"):
            p, f = tp[t] + fp[t], tp[t] + fn[t]
            res[t] = dict(tp=tp[t], fp=fp[t], fn=fn[t],
                           prec=round(tp[t] / p, 4) if p else None,
                           rec=round(tp[t] / f, 4) if f else None,
                           f1=round(2 * tp[t] / (2 * tp[t] + fp[t] + fn[t]), 4)
                           if (2 * tp[t] + fp[t] + fn[t]) else None)
    return res


def load_truth(path):
    import gzip
    truth = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            if "CONTEXT=repeat" in p[7]:
                ctx = "repeat"
            elif "CONTEXT=collapsed" in p[7]:
                ctx = "collapsed"      # ambiguous: excluded from scored stats
            elif "CONTEXT=diverged" in p[7]:
                ctx = "diverged"       # report-only regime (see plan doc)
            else:
                ctx = "unique"
            truth[(p[0], p[1])] = dict(ref=p[3], alt=p[4], gt=p[9], ctx=ctx,
                                       kind="indel" if "TYPE=indel" in p[7] else "snp")
    return truth


def load_calls(path, pass_only=True):
    calls = []
    cmd = ["bcftools", "view", "-f", "PASS", path] if pass_only else ["bcftools", "view", path]
    v = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    q = subprocess.run(["bcftools", "query", "-f",
                        "%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%GQ\t%DP]\n"],
                       stdin=v.stdout, capture_output=True, text=True, check=True).stdout
    v.stdout.close()
    v.wait()
    for line in q.splitlines():
        p = line.split("\t")
        if len(p) < 7:
            continue
        chrom, pos, ref, alt, gt, gq, dp = p[:7]
        gq = int(gq) if gq not in (".", "") else -1
        calls.append(dict(chrom=chrom, pos=pos, ref=ref, alt=alt, gt=gt,
                          gq=gq, dp=int(dp) if dp not in (".", "") else -1))
    return calls


def is_snv(ref, alt):
    return len(ref) == 1 and len(alt) == 1 and alt in "ACGT" and ref in "ACGT"


def gt_hom_alt(gt):
    a = gt.replace("|", "/").split("/")
    return len(a) == 2 and a == ["1", "1"]


def gt_het(gt):
    a = gt.replace("|", "/").split("/")
    return len(a) == 2 and sorted(a) == ["0", "1"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--unique-bed", required=True)
    ap.add_argument("--repeat-bed", required=True)
    ap.add_argument("--collapsed-bed", default=None,
                    help="optional collapsed-segment bed: truth inside is "
                         "ambiguous by construction; reported, never scored "
                         "(B6 measures the HIGH_DEPTH mask rate there)")
    ap.add_argument("--region", required=True)
    ap.add_argument("--kind", required=True)     # dip | null
    ap.add_argument("--depth", type=int, required=True)
    ap.add_argument("--lib", required=True)      # normal | short
    ap.add_argument("--clip", required=True)     # off | on
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--vcfeval-out", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    res = dict(region=a.region, kind=a.kind, depth=a.depth, lib=a.lib,
               clip=a.clip, seed=a.seed, claims={})

    # ---- 1. rtg vcfeval, stratified by context
    evdir = a.vcfeval_out or os.path.join(os.path.dirname(a.out),
                                          f"vcfeval_{a.region}_{a.kind}")
    for ctx, bed in (("unique", a.unique_bed), ("repeat", a.repeat_bed)):
        out = os.path.join(evdir, ctx)
        r = rtg_vcfeval(a.truth, a.calls, a.sdf, bed, out)
        res[ctx] = r or {}

    # ---- 1b. collapsed segment (report-only; accuracy there is undefined)
    if a.collapsed_bed and os.path.exists(a.collapsed_bed) \
            and os.path.getsize(a.collapsed_bed) > 0:
        span = []
        with open(a.collapsed_bed) as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) >= 3:
                    span.append((int(p[1]), int(p[2])))
        n_in = n_hd = 0
        dps = []
        q = subprocess.run(["bcftools", "query", "-f",
                            "%POS\t%FILTER\t%REF\t%ALT[\t%DP]\n", a.calls],
                           capture_output=True, text=True, check=True).stdout
        for line in q.splitlines():
            p = line.split("\t")
            if len(p) < 5:
                continue
            pos = int(p[0])
            if not any(lo <= pos <= hi for lo, hi in span):
                continue
            n_in += 1
            if "HIGH_DEPTH" in p[1]:
                n_hd += 1
            if p[4] not in (".", ""):
                dps.append(int(p[4]))
        res["collapsed"] = dict(calls_in_segment=n_in,
                                high_depth_masked=n_hd,
                                mean_dp=(sum(dps) / len(dps) if dps else None),
                                note="report-only: accuracy inside a "
                                     "collapsed segment is undefined; B6 "
                                     "metric = masked/calls (requires the "
                                     "context_filter rule to have run)")

    # ---- 2. genotype join (calls vs truth, position+allele exact)
    truth = load_truth(a.truth)
    tpos = {k for k, v in truth.items() if v["ctx"] == "unique"}
    calls = load_calls(a.calls)

    n_tp = n_gtwrong = n_fp = n_masked = 0
    het_truth = het_ok = het_hom = 0
    hom_truth = hom_ok = 0
    gq_bins = {10: [0, 0], 20: [0, 0], 30: [0, 0], 999: [0, 0]}
    called_pos = set()
    for c in calls:
        key = (c["chrom"], c["pos"])
        called_pos.add(key)
        inb = key in tpos and truth[key]["ref"] == c["ref"] and truth[key]["alt"] == c["alt"]
        gq_bin = 10 if c["gq"] < 10 else (20 if c["gq"] < 20 else (30 if c["gq"] < 30 else 999))
        masked = c["gt"].replace("|", "/").split("/")[0] == "."
        if masked:
            # genotype masked by the pipeline's DP/GQ/VAF filter: a no-call,
            # not an error - excluded from GT error and GQ calibration stats
            if inb:
                n_masked += 1
            continue
        if inb:
            t = truth[key]
            tnorm = sorted(t["gt"].replace("|", "/").split("/"))
            cnorm = sorted(c["gt"].replace("|", "/").split("/"))
            if tnorm == cnorm:
                n_tp += 1
                ok = True
            else:
                n_gtwrong += 1
                ok = False
            if gt_het(t["gt"]):
                het_truth += 1
                if gt_het(c["gt"]):
                    het_ok += 1
                elif gt_hom_alt(c["gt"]):
                    het_hom += 1
            elif gt_hom_alt(t["gt"]):
                hom_truth += 1
                hom_ok += 1 if ok else 0
            gq_bins[gq_bin][0] += 1
            gq_bins[gq_bin][1] += 0 if ok else 1
        else:
            n_fp += 1
            gq_bins[gq_bin][0] += 1
            gq_bins[gq_bin][1] += 1

    n_fn = len([k for k in tpos if k not in called_pos])

    res["genotypes"] = dict(
        called=len(calls), tp_gt=n_tp, gt_wrong=n_gtwrong, fp=n_fp, fn=n_fn,
        masked_in_truth=n_masked,
        het_truth=het_truth, het_ok=het_ok, het_to_hom=het_hom,
        hom_truth=hom_truth, hom_ok=hom_ok,
        gq_err={f"ge{b}": dict(n=v[0], err=(v[1] / v[0] if v[0] else None))
                for b, v in gq_bins.items()})

    # ---- 3. claim verdicts (thresholds pre-declared in README)
    cl = {}
    if a.kind == "null":
        cl["A6_null_fp_unique"] = ("PASS" if res["genotypes"]["fp"] <= 10 else
                                   "FAIL")
    else:
        u = res.get("unique", {})
        snp = u.get("snp", {})
        if a.depth >= 10 and a.lib == "normal" and a.clip == "off":
            thr = (0.995, 0.995) if a.depth >= 20 else (0.99, 0.99)
            try:
                cl["A1_snp_PR"] = "PASS" if (snp["prec"] is not None
                                             and snp["rec"] is not None
                                             and snp["prec"] >= thr[0]
                                             and snp["rec"] >= thr[1]) else "FAIL"
            except (KeyError, ValueError):
                cl["A1_snp_PR"] = "NO_DATA"
            try:
                ind = u.get("indel", {})
                f1 = ind["f1"] if ind and ind["f1"] is not None else 0.0
                cl["A3_indel_F1"] = "PASS" if f1 >= 0.90 else "FAIL"
            except (KeyError, ValueError, TypeError):
                cl["A3_indel_F1"] = "NO_DATA"
            e20 = res["genotypes"]["gq_err"]["ge20"]
            if e20["n"]:
                cl["A4_gq20_err"] = "PASS" if e20["err"] <= 0.01 else "FAIL"
            e30 = res["genotypes"]["gq_err"]["ge30"]
            if e30["n"]:
                cl["A4_gq30_err"] = "PASS" if e30["err"] <= 0.001 else "FAIL"
        if a.depth in (4, 5) and a.clip == "off":
            g = res["genotypes"]
            denom = g["tp_gt"] + g["gt_wrong"]
            cl["A2_gq20_call_concord"] = ("PASS" if denom and
                                          g["tp_gt"] / denom >= 0.95 else "FAIL")
        rp = res.get("repeat", {}).get("snp")
        if rp:
            try:
                cl["A7_repeat_precision"] = f"{rp['prec']} (report-only)"
            except KeyError:
                pass
    res["claims"] = cl

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"[score] {a.region}/{a.kind}/{a.depth}x/{a.lib}/clip{a.clip}/s{a.seed}: "
          f"{json.dumps(cl)}")


if __name__ == "__main__":
    sys.exit(main())
