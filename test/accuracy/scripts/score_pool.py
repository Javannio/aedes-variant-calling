#!/usr/bin/env python3
"""Score one pool cell: read-level kdr AF estimates vs known truth."""

import argparse
import csv
import json
import os
import sys


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", required=True)
    ap.add_argument("--codons", required=True)
    ap.add_argument("--af", type=float, required=True)
    ap.add_argument("--depth", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    codons = {row["name"]: row for row in
              csv.DictReader(open(a.codons), delimiter="\t")}
    res = dict(af=a.af, depth=a.depth, seed=a.seed, sites={})
    with open(a.report) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = row.get("target")
            if name not in codons:
                continue
            est = float(row["af_alt"])
            est_all = float(row["af_alt_incl_ambiguous"])
            true_af = a.af if name != "F1534C" else None
            site = dict(status=row["status"], af_alt=est,
                        af_alt_incl_ambiguous=est_all,
                        depth=int(row["depth_total"]),
                        mapq0_fraction=float(row["mapq0_fraction"]))
            if true_af is not None:
                site["truth_af"] = true_af
                site["abs_err"] = round(abs(est - true_af), 4)
            res["sites"][name] = site

    # claim verdicts (P1/P2 thresholds pre-declared in README)
    cl = {}
    for name in ("V410L", "V1016I"):
        s = res["sites"].get(name)
        if not s or "abs_err" not in s:
            continue
        thr = 0.05 if a.af >= 0.10 else (0.10 if a.af == 0.05 else None)
        if thr is not None:
            cl[f"P1_{name}_abs_err"] = "PASS" if s["abs_err"] <= thr else "FAIL"
    f = res["sites"].get("F1534C")
    if f:
        cl["P3_F1534C_status"] = "PASS" if f["status"] in ("MAPQ0_ONLY",
                                                           "NO_COVERAGE") else "FAIL"
    res["claims"] = cl

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"[pool] af={a.af} d={a.depth} s={a.seed}: {json.dumps(cl)}")


if __name__ == "__main__":
    sys.exit(main())
