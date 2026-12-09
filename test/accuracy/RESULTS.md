# Results (2026-12-08, full grid: 264 dip/null cells + 72 pool cells, 759 jobs)

**Scored against the declaration at tag `accuracy-claims-v1` (commit 0ec08ae).**
TEST region quoted per honesty rule 2; TUNE numbers appear explicitly as "for contrast".

## Post-hoc notes (recorded here so the declaration file stays byte-identical to its tag)

- **Declaration-file amendments live here, not in the README.** TUNE numbers
  in this file are always labelled "for contrast"; they are never claimed as
  results. Rule 2 of the declaration is read to require that labelling.
- **Truth-regeneration incident (2026-12-08, logged per rule 1):** the TEST
  region was first prepped 2026-12-07 ~12:45 by a mis-launched grid run using
  an intermediate uncommitted version of the truth planter whose deletion
  records had an empty ALT field (invalid VCF; rtg vcfeval returned no data
  for all TEST cells). The deletion-anchor fix and scoring fixes were in
  place by the suite's first commit (0ec08ae). After the grid completed, the
  TEST truth was regenerated with the committed script — **positional
  identity verified: all 6,660 planted positions identical to the original
  planting (same seed 777)** — and every TEST cell was rescored against it
  using the kept per-cell `cohort.filtered.vcf.gz`. No cell was re-run on
  the GPU; no positions changed; only the deletion-record representation
  was corrected.
- **Harness commit after results (d219901, 2026-12-08 19:24):** the sim-slot
  throttle limits ART-job concurrency to one at a time and adds log
  directives. It changes scheduling only; all scoring in this file comes
  from grid runs under the pre-throttle DAG, and the throttle cannot alter
  any cell's outputs (it was added for disk-space bounding during runs).
- **Declared-definition limitation (read before quoting "unique context"):**
  the declaration defines unique context as everything outside the
  constructed PARALOG_1 duplicate. That includes the *natural* repeats of
  AaegL5 inside each block — the chr2:20-50 Mb TEST block carries
  substantial natural-repeat content, so v1 "unique context" conflates
  clean DNA with natural repeats. The v1 numbers are reported as declared;
  the stratification fix is a v2 design change, not a re-scoring.
- **Initial reporting error, corrected (2026-12-08):** the first version of
  these results reported "~175 false-positive calls per 10× cell" from a
  genotype-join script with a field-count bug (it skipped every record, so
  the join silently matched nothing and miscounted both FP and TP
  categories). The corrected per-cell breakdown is below; the headline
  decomposition (allele precision vs genotype precision) comes from rtg
  vcfeval and was unaffected.

## Reading notes (post-hoc, labelled)

- vcfeval is genotype-aware by default: a call with the right alleles but
  wrong zygosity counts as both a false positive and a false negative. The
  precision column below therefore mixes zygosity errors with false
  variants; the allele-level (`--squash-ploidy`) decomposition is reported
  alongside.
- A1's recall criterion and P1's ±0.05-at-20× criterion could not have been
  met by design (the DP<10 mask; binomial sampling noise). Those FAILs
  measure the rule, not only the pipeline. The v2 declaration replaces
  them.
- A6 is trivially satisfiable by construction (reads from an unmutated
  reference leave nothing to miscall); the planted-region breakdown below is
  the real FP measure.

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

## Finding 3 — confident wrong genotypes, mostly zygosity errors in repeats (corrected 2026-12-08)

Two statements, kept separate:

1. **Genotype-level (as A4 declared it): FAIL stands.** The genotype-aware
   callset carries wrong-genotype calls with high GQ — overwhelmingly
   zygosity errors on repeat-associated sites (Finding 1), with only 1–3
   genuine allele-level false-positive events per cell. GQ alone is not a
   sufficient correctness filter for genotypes.
2. **Allele-level: ~100× smaller than the erroneous first report** —
   1–3 variant-level FPs per 10× cell across all five TEST seeds, versus
   the "~175" first quoted from the broken join. Zero SNP-level false
   positives in any seed.

Multi-seed decomposition (TEST 10× normal, seeds 200–204), allele level
(`--squash-ploidy`) vs exact position+allele join:

| seed | PASS calls | allele TP | allele FP | allele P | exact-join unmatched (all indels) |
|---|---|---|---|---|---|
| 200 | 5,123 | 2,855 | 3 | 0.9990 | 113 |
| 201 | 5,134 | 2,892 | 3 | 0.9990 | 132 |
| 202 | 5,105 | 2,926 | 1 | 0.9997 | 120 |
| 203 | 5,067 | 2,825 | 3 | 0.9989 | 124 |
| 204 | 5,106 | 2,875 | 2 | 0.9993 | 122 |

- The exact-join "unmatched" records are **all indels and zero SNPs**;
  they are left-alignment representation variants of *true* planted indels
  (e.g. truth `51325 CTTTTC>C` called as `51322 CTTCTT>C`). rtg vcfeval,
  which normalizes internally, counts only 1–3 genuine allele-level FPs
  per cell.
- **No SNP-level variant leakage exists in any seed** — the earlier
  "~175 FPs per cell" was the reporting error described in the post-hoc
  notes.
- A4's verdict (genotype-level FAIL, as declared) stands on the
  wrong-genotype calls carrying GQ≥30 — the *direction* of the calibration
  finding is unchanged; the allele-level FP magnitude is ~10² smaller than
  the erroneous first report, but that is a separate statement from A4.
- v2 declares truth normalization (`bcftools norm -f ref -m -any`) at prep
  time to remove the representation component.

## Reproducibility notes

- The TEST truth VCF was regenerated after the deletion-format incident;
  positional identity with the original planting was verified (all 6,660
  positions identical, same seed) before rescoring — logged in the
  declaration's change log.
- TEST cells were rescored against the fixed truth using the kept
  `cohort.filtered.vcf.gz` files; no cell was re-run on the GPU.
- Full per-cell data: `/home/romar/accuracy-runs/summary/grid.tsv` and
  `pools.tsv`; per-cell JSONs under `summary/cells/`, `summary/pools/`.
