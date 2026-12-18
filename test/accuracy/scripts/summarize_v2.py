#!/usr/bin/env python3
"""v2 B-claims summary (pre-declared in docs/accuracy_v2_plan.md section 5).

Reads F0 cell JSONs (summary/cells), F3 cell JSONs (summary/cells_f3) and
truth-depth JSONs (summary/depths) from an accuracy run directory, joins
them per block/tertile and writes the claim table to stdout.

Declared rules implemented here:
  - a claim passes only if every block in scope passes it;
  - a scope with fewer than --min-calls scored calls is NOT_RESOLVABLE,
    never pass or fail;
  - intervals are Wilson 95%.

Metric definitions (genotype join over unique-context truth, per cell JSON):
  allele_precision = (tp_gt + gt_wrong) / (tp_gt + gt_wrong + fp)
  gt_precision     = tp_gt / (tp_gt + gt_wrong + fp)
  recall           = (tp_gt + gt_wrong) / (tp_gt + gt_wrong + fn)
  gq20_error_rate  = errors / calls with GQ >= 20 = score_cell bins
                     ge30 (GQ 20-29) + ge999 (GQ >= 30); the ge20 bin is
                     GQ 10-19 (score_cell names bins by their upper edge)
  het_hom_rate     = het_to_hom / het_truth
B1/B2 verdicts use the Wilson LOWER bound as declared; B3/B4/B5 verdicts use
the point estimate (the declarations state the bound only for B1/B2).
B6/B7 pair F3 against F0 on the normal library; B3 uses the truth-depth
JSONs (BAM depth >= 10 at the truth site, exact-allele match).
Claim scope is blocks present in the run (TEST blocks in phase=test).
"""

import argparse
import glob
import json
import math
import os
import sys


def wilson(k, n, z=1.96):
    if not n:
        return None, None
    p = k / n
    den = 1 + z * z / n
    centre = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (centre - half) / den, (centre + half) / den


def load_json(p):
    with open(p) as fh:
        return json.load(fh)


def cell_metrics(d, blocks):
    g = d.get("genotypes") or {}
    tp = g.get("tp_gt", 0)
    gw = g.get("gt_wrong", 0)
    fp = g.get("fp", 0)
    fn = g.get("fn", 0)
    ge = g.get("gq_err") or {}
    n20 = e20 = 0
    for b in ("ge30", "ge999"):
        x = ge.get(b) or {}
        n20 += x.get("n", 0) or 0
        if x.get("n") and x.get("err") is not None:
            e20 += int(round(x["err"] * x["n"]))
    return dict(region=d["region"], tertile=blocks.get(d["region"], "?"),
                kind=d["kind"], depth=d["depth"], lib=d["lib"],
                clip=d["clip"], seed=d["seed"],
                n_calls=tp + gw + fp, allele_tp=tp + gw, gt_tp=tp,
                n_truth=tp + gw + fn, het_truth=g.get("het_truth", 0),
                het_hom=g.get("het_to_hom", 0), gq20_n=n20, gq20_err=e20)


def sel(cells, **kw):
    out = []
    for c in cells:
        if "lib" in kw and c["lib"] != kw["lib"]:
            continue
        if "clip" in kw and c["clip"] != kw["clip"]:
            continue
        if "depths" in kw and c["depth"] not in kw["depths"]:
            continue
        if "tertiles" in kw and c["tertile"] not in kw["tertiles"]:
            continue
        if "blocks" in kw and c["region"] not in kw["blocks"]:
            continue
        out.append(c)
    return out


def pool(cells, num, den):
    return sum(num(c) for c in cells), sum(den(c) for c in cells)


def rate_row(scope, k, n, target, cmp, min_calls, verdict_on="est"):
    if not n:
        return dict(scope=scope, n=n, est=None, lo=None, hi=None,
                    verdict="NO_DATA")
    est = k / n
    lo, hi = wilson(k, n)
    if n < min_calls:
        v = "NOT_RESOLVABLE"
    elif verdict_on == "lo":
        v = "PASS" if (lo is not None and cmp(lo, target)) else "FAIL"
    else:
        v = "PASS" if cmp(est, target) else "FAIL"
    return dict(scope=scope, n=n, est=est, lo=lo, hi=hi, verdict=v)


def overall(rows):
    if not rows:
        return "NO_DATA", ""
    if any(r["verdict"] == "NO_DATA" for r in rows):
        return "NO_DATA", ""
    if any(r["verdict"] == "NOT_RESOLVABLE" for r in rows):
        nr = [r["scope"] for r in rows if r["verdict"] == "NOT_RESOLVABLE"]
        return "NOT_RESOLVABLE", ",".join(nr)
    fails = [r["scope"] for r in rows if r["verdict"] == "FAIL"]
    return ("PASS", "") if not fails else ("FAIL", ",".join(fails))


def show(claim, rows, extra_row=None):
    for r in rows:
        print_row(claim, r, "")
    if extra_row:
        print_row(claim, extra_row, "POOLED (context)")
    v, note = overall(rows)
    print_row(claim, dict(scope="OVERALL", n="", est="", lo="", hi="",
                          verdict=v), note)


def print_row(claim, r, notes):
    f = lambda x: f"{x:.4f}" if isinstance(x, float) else ("" if x is None else str(x))
    print(f"{claim}\t{r['scope']}\t{r['n']}\t{f(r['est'])}\t{f(r['lo'])}"
          f"\t{f(r['hi'])}\t{r['verdict']}\t{notes}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--blocks", required=True, help="blocks_v2.tsv")
    ap.add_argument("--min-calls", type=int, default=2000)
    a = ap.parse_args(argv)

    blocks = {}
    with open(a.blocks) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = dict(zip(hdr, line.rstrip("\n").split("\t")))
            blocks[p["block_id"]] = p["tertile"]
    tertile_blocks = {}
    for b, t in blocks.items():
        tertile_blocks.setdefault(t, []).append(b)

    f0 = [cell_metrics(load_json(p), blocks)
          for p in sorted(glob.glob(os.path.join(a.runs, "summary",
                                                 "cells", "*.json")))]
    f3 = {}
    for p in sorted(glob.glob(os.path.join(a.runs, "summary",
                                           "cells_f3", "*.json"))):
        d = cell_metrics(load_json(p), blocks)
        f3[(d["region"], d["depth"], d["lib"], d["clip"], d["seed"])] = d
    depths = {}
    for p in sorted(glob.glob(os.path.join(a.runs, "summary",
                                           "depths", "*.json"))):
        r, _k, dep, lib, clip, seed = os.path.basename(p)[:-5].split("__")
        depths[(r, int(dep), lib, clip, int(seed))] = load_json(p)

    dip = [c for c in f0 if c["kind"] == "dip"]
    nulls = [c for c in f0 if c["kind"] == "null"]
    ge20 = dict(lib="normal", clip="off", depths=[20, 30])
    print("claim\tscope\tn\testimate\twilson_lo\twilson_hi\tverdict\tnotes")

    # B1: allele precision >=20x normal; low+mid per block; high report-only
    cells = sel(dip, tertiles=["low", "mid"], **ge20)
    rows = []
    for b in sorted({c["region"] for c in cells}):
        k, n = pool([c for c in cells if c["region"] == b],
                    lambda c: c["allele_tp"], lambda c: c["n_calls"])
        rows.append(rate_row(f"block {b}", k, n, 0.99,
                             lambda e, t: e >= t, a.min_calls, verdict_on="lo"))
    pk, pn = pool(cells, lambda c: c["allele_tp"], lambda c: c["n_calls"])
    show("B1", rows, rate_row("low+mid pooled", pk, pn, 0.99,
                              lambda e, t: e >= t, a.min_calls))
    hcells = sel(dip, tertiles=["high"], **ge20)
    hk, hn = pool(hcells, lambda c: c["allele_tp"], lambda c: c["n_calls"])
    hr = rate_row("high tertile", hk, hn, 0.99,
                  lambda e, t: e >= t, a.min_calls)
    hr["verdict"] = "REPORT"
    print_row("B1", hr, "sanity claim, report-only in high")

    # B2: genotype precision >=20x normal, low+mid
    cells = sel(dip, tertiles=["low", "mid"], **ge20)
    rows = []
    for b in sorted({c["region"] for c in cells}):
        k, n = pool([c for c in cells if c["region"] == b],
                    lambda c: c["gt_tp"], lambda c: c["n_calls"])
        rows.append(rate_row(f"block {b}", k, n, 0.98,
                             lambda e, t: e >= t, a.min_calls, verdict_on="lo"))
    pk, pn = pool(cells, lambda c: c["gt_tp"], lambda c: c["n_calls"])
    show("B2", rows, rate_row("low+mid pooled", pk, pn, 0.98,
                              lambda e, t: e >= t, a.min_calls))

    # B3: recall among callable truth (BAM depth >= 10), >=20x normal, low
    rows, pk, pn, fk, fn_ = [], 0, 0, 0, 0
    for b in sorted({k[0] for k in depths if blocks.get(k[0]) == "low"}):
        keys = [k for k in depths
                if k[0] == b and k[1] in (20, 30) and k[2] == "normal"
                and k[3] == "off"]
        k = sum(depths[key]["found_f0"] for key in keys)
        n = sum(depths[key]["n_callable"] for key in keys)
        fk += sum(depths[key]["found_f3"] for key in keys)
        fn_ += n
        pk += k
        pn += n
        rows.append(rate_row(f"block {b}", k, n, 0.95,
                             lambda e, t: e >= t, a.min_calls))
    note = (f"F3 callable recall {fk / fn_:.4f} vs F0 {pk / fn_:.4f}"
            if fn_ else "")
    show("B3", rows, rate_row("low tertile pooled", pk, pn, 0.95,
                              lambda e, t: e >= t, a.min_calls))
    if note:
        print(f"# B3 F3 comparison: {note}")

    # B4: GQ>=20 error rate, >=20x normal, low+mid (upper bound reported)
    cells = sel(dip, tertiles=["low", "mid"], **ge20)
    rows = []
    for b in sorted({c["region"] for c in cells}):
        k, n = pool([c for c in cells if c["region"] == b],
                    lambda c: c["gq20_err"], lambda c: c["gq20_n"])
        rows.append(rate_row(f"block {b}", k, n, 0.01,
                             lambda e, t: e <= t, a.min_calls))
    pk, pn = pool(cells, lambda c: c["gq20_err"], lambda c: c["gq20_n"])
    show("B4", rows, rate_row("low+mid pooled", pk, pn, 0.01,
                              lambda e, t: e <= t, a.min_calls))

    # B5: het->hom rate, normal lib, low+mid (high report-only)
    cells = sel(dip, lib="normal", clip="off", tertiles=["low", "mid"])
    rows = []
    for b in sorted({c["region"] for c in cells}):
        k, n = pool([c for c in cells if c["region"] == b],
                    lambda c: c["het_hom"], lambda c: c["het_truth"])
        rows.append(rate_row(f"block {b}", k, n, 0.05,
                             lambda e, t: e <= t, a.min_calls))
    pk, pn = pool(cells, lambda c: c["het_hom"], lambda c: c["het_truth"])
    show("B5", rows, rate_row("low+mid pooled", pk, pn, 0.05,
                              lambda e, t: e <= t, a.min_calls))
    hcells = sel(dip, lib="normal", clip="off", tertiles=["high"])
    hk, hn = pool(hcells, lambda c: c["het_hom"], lambda c: c["het_truth"])
    hr = rate_row("high tertile", hk, hn, 0.05,
                  lambda e, t: e <= t, a.min_calls)
    hr["verdict"] = "REPORT"
    print_row("B5", hr, "report-only in high")

    # B6: gt precision F3 >= F0 per high-tertile block present in the run
    rows = []
    hblocks = sorted({c["region"] for c in
                      sel(dip, lib="normal", clip="off", tertiles=["high"])})
    for b in hblocks:
        bc = sel(dip, lib="normal", clip="off", blocks=[b])
        keys = [(c["region"], c["depth"], c["lib"], c["clip"], c["seed"])
                for c in bc]
        f3c = [f3[key] for key in keys if key in f3]
        if not bc or len(f3c) != len(bc):
            rows.append(dict(scope=f"block {b}", n="", est=None, lo=None,
                             hi=None, verdict="NO_DATA"))
            continue
        k0, n0 = pool(bc, lambda c: c["gt_tp"], lambda c: c["n_calls"])
        k3, n3 = pool(f3c, lambda c: c["gt_tp"], lambda c: c["n_calls"])
        if not n0 or not n3:
            rows.append(dict(scope=f"block {b}", n=n3, est=None, lo=None,
                             hi=None, verdict="NO_DATA"))
            continue
        e0, e3 = k0 / n0, k3 / n3
        r = rate_row(f"block {b}", k3, n3, e0,
                     lambda e, t: e >= t, a.min_calls)
        r["scope"] = f"block {b} (F0 gt_prec {e0:.4f})"
        rows.append(r)
    show("B6", rows)

    # B7: recall loss F3 vs F0, low tertile, normal lib, all depths
    cells = sel(dip, lib="normal", clip="off", tertiles=["low"])
    keys = [(c["region"], c["depth"], c["lib"], c["clip"], c["seed"])
            for c in cells]
    f3c = [f3[key] for key in keys if key in f3]
    rows = []
    if cells and len(f3c) == len(cells):
        for b in sorted({c["region"] for c in cells}):
            b0 = [c for c in cells if c["region"] == b]
            b3 = [f3[(c["region"], c["depth"], c["lib"], c["clip"],
                      c["seed"])] for c in b0]
            k0, n0 = pool(b0, lambda c: c["allele_tp"], lambda c: c["n_truth"])
            k3, n3 = pool(b3, lambda c: c["allele_tp"], lambda c: c["n_truth"])
            if n0 and n3:
                loss = k0 / n0 - k3 / n3
                rows.append(dict(scope=f"block {b}", n=n3,
                                 est=loss, lo=None, hi=None,
                                 verdict=("PASS" if loss <= 0.02 else "FAIL")))
        k0, n0 = pool(cells, lambda c: c["allele_tp"], lambda c: c["n_truth"])
        k3, n3 = pool(f3c, lambda c: c["allele_tp"], lambda c: c["n_truth"])
        loss = k0 / n0 - k3 / n3 if (n0 and n3) else None
        pr = dict(scope="low tertile pooled", n=n3, est=loss, lo=None,
                  hi=None,
                  verdict=("PASS" if loss is not None and loss <= 0.02
                           else "FAIL"))
        show("B7", rows, pr)
    else:
        show("B7", [dict(scope="low tertile pooled", n="", est=None,
                         lo=None, hi=None, verdict="NO_DATA")])

    # B8: short library, 10x, clip off vs on (report-only)
    for clip in ("off", "on"):
        cells = sel(dip, lib="short", clip=clip, depths=[10])
        k, n = pool(cells, lambda c: c["gq20_err"], lambda c: c["gq20_n"])
        r = rate_row(f"short 10x clip{clip}", k, n, 0.01,
                     lambda e, t: e <= t, a.min_calls)
        r["verdict"] = "REPORT"
        print_row("B8", r, "report-only (clip comparison collapses, v1)")

    # B9: null control (report-only)
    for c in sorted(nulls, key=lambda x: (x["region"], x["depth"],
                                          x["lib"], x["clip"], x["seed"])):
        fp = c["n_calls"] - c["allele_tp"]
        r = dict(scope=f"{c['region']} {c['depth']}x {c['lib']} "
                       f"clip{c['clip']} s{c['seed']}", n=c["n_calls"],
                 est=fp, lo=None, hi=None, verdict="REPORT")
        print_row("B9", r, "report-only; raw FP from variant-free reads")

    print(f"\n# min-calls resolvability threshold: {a.min_calls}")
    print("# claim passes only if every block in scope passes (plan sec 5)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
