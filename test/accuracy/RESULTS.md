# Results (2026-12-08, full grid: 264 dip/null cells + 72 pool cells, 759 jobs)

**Scored against the declaration at tag `accuracy-claims-v1` (commit 0ec08ae).**
TEST region quoted per honesty rule 2; TUNE numbers appear explicitly as "for contrast".

## Reading notes added after the run (labelled post-hoc — see RESULTS amendments)

- vcfeval is genotype-aware by default: a call with the right alleles but the
  wrong zygosity counts as both a false positive and a false negative. The
  precision column below therefore mixes zygosity errors with false variants;
  an allele-level pass (`--squash-ploidy`) is reported alongside for the
  headline cells.
- A1's recall criterion and P1's ±0.05-at-20× criterion could not have been
  met by design (the DP<10 mask; binomial sampling noise). Those FAILs
  measure the rule, not only the pipeline. The v2 declaration replaces them.
- A6 is trivially satisfiable by construction (reads from an unmutated
  reference leave nothing to miscall); the planted-region false-positive
  counts are the real FP measure.

## Claim verdicts (TEST region, 5 seeds, per honesty rule 2)

| Claim | Verdict | Numbers |
|---|---|---|
| A1 SNP P/R ≥0.99 at ≥10× (unique ctx) | **FAIL** | P=0.63 at 10–30× (see below: zygosity in natural repeats dominates the TEST block); recall 0.27/0.55/0.58 at 10/20/30× (DP<10 mask). TUNE (for contrast only): P=0.9995–1.0000 at every depth, recall 0.43/0.86/0.89 |
| A2 GQ≥20 concordance ≥0.95 at 4–5× | **FAIL** | test 0.71–0.79 over ~40 surviving calls (n too small for the threshold — a v2 rule adds minimum n); TUNE (for contrast): PASS ≥0.97 |
| A3 indel F1 ≥0.90 at ≥10× | **FAIL** | test F1 0.40–0.48; TUNE (for contrast) at 20×/30×: PASS |
| A4 err(GQ≥30) ≤0.001 | **FAIL** | false-positive calls carry GQ≥30 (confident wrong calls) |
| A5 short-insert GQ inflation | **report-only** | direction visible in the test region (gt err 0.47 short vs 0.39 normal at 10×) but confounded by the repeat structure; the clip-on comparison collapsed as logged in the declaration |
| A6 null FP ≤10 per 30 Mb | **PASS 24/24 cells** | zero false positives at every depth/library/region — but see reading note: trivially satisfiable by construction |
| A7 paralog context (report-only) | **no confident calls inside the constructed 200 kb duplicate** | the pipeline stays silent where it cannot map uniquely |
| P1 pool AF ±0.05 | mixed | af 0.0/0.05: PASS everywhere; af ≥0.1 at 20×: FAIL — errors match binomial sampling noise (sd = √(af(1−af)/depth) ≈ 0.11 at af 0.5, 20×); at 100× mostly PASS; the estimator is near-unbiased |
| P2 depth drift ≤0.05 | **4/8 site×af cells** | the "drift" is sampling noise (err at 20× noisy-high, at 100× tight) |
| P3 paralog flagged, never mis-called | **PASS 72/72** | `MAPQ0_ONLY`, mapq0_fraction=1.0 in every pool cell, every AF, every depth |

## Finding 1 — accuracy is block-dependent (the headline; n=2 blocks, so a distribution is not established)

| region | 10× precision | het→hom dropouts | character |
|---|---|---|---|
| chr1:30–60 Mb (TUNE, for contrast) | 0.9995 | ~1 per cell | clean, unique-mappable DNA |
| chr2:20–50 Mb (TEST) | 0.63 | ~570 per cell, in 73 clusters | natural-repeat-rich DNA |

Planted heterozygotes inside natural collapsed repeats of the TEST block
are called homozygous (allele-specific mapping bias); dropouts cluster
(worst island: 36 dropouts in 647 kb). Null cells produce zero false
positivities in both blocks — the failure mode is zygosity in repeats, not
phantom variants. Two blocks support "accuracy is block-dependent"; they
cannot show a distribution. The v2 design sweeps many blocks against
repeat content.

## Finding 2 — the DP<10 genotype mask caps recall by design

Recall in the clean block tracks the fraction of truth sites with
post-filter depth ≥10: 2× → 0.0001, 5× → 0.026, 10× → 0.43, 20× → 0.86,
30× → 0.89. A1's recall thresholds are unreachable under the mask at any
depth — the mask trades recall for precision. This quantifies the trade.

## Finding 3 — confident false positives

Null controls: no calls from variant-free reads. But in the planted region
the ~175 false-positive calls per 10× cell carry GQ≥30 — DeepVariant
assigns high confidence to some wrong calls, so **GQ alone is not a
sufficient accuracy filter** (A4 fails for that reason).

## Reproducibility notes

- The TEST truth VCF was regenerated after the deletion-format incident;
  positional identity with the original planting was verified (all 6,660
  positions identical, same seed) before rescoring — logged in the
  declaration's change log.
- TEST cells were rescored against the fixed truth using the kept
  `cohort.filtered.vcf.gz` files; no cell was re-run on the GPU.
- Full per-cell data: `/home/romar/accuracy-runs/summary/grid.tsv` and
  `pools.tsv`; per-cell JSONs under `summary/cells/`, `summary/pools/`.
