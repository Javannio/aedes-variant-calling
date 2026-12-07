#!/usr/bin/env python3
"""Aggregate accuracy-cell (or pool-cell) JSONs into TSV summaries with
claim verdicts. Reads pre-declared thresholds from the cell JSONs; a claim
passes a cell-set only if every seed passes (README honesty rule 3)."""

import argparse
import glob
import json
import os
import sys


def load(path):
    with open(path) as fh:
        return json.load(fh)


def grid(runs):
    cells = sorted(glob.glob(os.path.join(runs, "summary", "cells", "*.json")))
    if not cells:
        print("(no cells scored yet)")
        return
    rows = []
    print("region\tkind\tdepth\tlib\tclip\tseed\t"
          "snp_P\tsnp_R\tindel_F1\tgt_tp\tgt_wrong\tmasked\tFP\tFN\t"
          "het_ok/het_truth\thet->hom\tgq20_err\tn_gq20\tclaims")
    for p in cells:
        d = load(p)
        u = d.get("unique", {})
        snp, ind = u.get("snp", {}), u.get("indel", {})
        g = d.get("genotypes", {})
        het = f"{g['het_ok']}/{g['het_truth']}" if g else ""
        e20 = g["gq_err"]["ge20"] if g else {}
        print("\t".join(str(x) for x in [
            d["region"], d["kind"], d["depth"], d["lib"], d["clip"], d["seed"],
            snp.get("prec", "."), snp.get("rec", "."),
            ind.get("f1", "."),
            g.get("tp_gt", "."), g.get("gt_wrong", "."), g.get("masked_in_truth", "."),
            g.get("fp", "."), g.get("fn", "."),
            het, g.get("het_to_hom", "."),
            (round(e20.get("err", -1), 5) if e20.get("err") is not None else "."),
            e20.get("n", "."),
            json.dumps(d.get("claims", {}))]))
        rows.append(d)
    # aggregated claim verdicts: PASS only if evaluated seeds all PASS
    print("\n=== claim rollup (PASS requires all evaluated seeds to pass) ===")
    agg = {}
    for d in rows:
        for k, v in d.get("claims", {}).items():
            if v in ("PASS", "FAIL"):
                agg.setdefault((d["region"], d["kind"], d["depth"],
                                d["lib"], d["clip"], k), []).append(v)
    for (region, kind, depth, lib, clip, k), vs in sorted(agg.items()):
        verdict = "PASS" if all(v == "PASS" for v in vs) else "FAIL"
        print(f"{region}\t{kind}\t{depth}x\t{lib}\tclip{clip}\t{k}\t"
              f"{verdict}\t({sum(1 for v in vs if v == 'PASS')}/{len(vs)} seeds)")


def pools(runs):
    cells = sorted(glob.glob(os.path.join(runs, "summary", "pools", "*.json")))
    if not cells:
        print("(no pool cells scored yet)")
        return
    print("af\tdepth\tseed\t"
          "V410L_est\tV410L_err\tV1016I_est\tV1016I_err\t"
          "F1534C_status\tF1534C_mapq0\tclaims")
    for p in cells:
        d = load(p)
        s = d["sites"]
        v4, v10, f15 = s.get("V410L", {}), s.get("V1016I", {}), s.get("F1534C", {})
        print("\t".join(str(x) for x in [
            d["af"], d["depth"], d["seed"],
            v4.get("af_alt", "."), v4.get("abs_err", "."),
            v10.get("af_alt", "."), v10.get("abs_err", "."),
            f15.get("status", "."), f15.get("mapq0_fraction", "."),
            json.dumps(d.get("claims", {}))]))
    print("\n=== pool claim rollup ===")
    agg = {}
    for p in cells:
        d = load(p)
        for k, v in d.get("claims", {}).items():
            if v in ("PASS", "FAIL"):
                agg.setdefault((d["af"], d["depth"], k), []).append(v)
    for (af, depth, k), vs in sorted(agg.items()):
        verdict = "PASS" if all(v == "PASS" for v in vs) else "FAIL"
        print(f"af={af}\t{depth}x\t{k}\t{verdict}\t"
              f"({sum(1 for v in vs if v == 'PASS')}/{len(vs)} seeds)")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--pools", action="store_true")
    a = ap.parse_args(argv)
    pools(a.runs) if a.pools else grid(a.runs)


if __name__ == "__main__":
    sys.exit(main())
