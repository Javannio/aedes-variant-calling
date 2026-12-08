# Accuracy claims — pre-declared before any run

**Status: DECLARED 2026-12-07, before the first accuracy cell was executed.**
These thresholds were fixed before running. Any threshold change after seeing
results must be logged in "Threshold changes" at the bottom of this file,
justified, and re-scored on the tuning region only.

The December 2026 random-public-data exercise verified the machinery ran
correctly; it did not measure accuracy. This suite measures accuracy against
constructed truth.

## Regions (tuning/test split)

| Role | Region | Seeds |
|---|---|---|
| TUNE (calibration only — never quoted as results) | NC_035109.1:30,000,000-60,000,000 (30 Mb) | 100-104 |
| TEST (reported results) | NC_035108.1:20,000,000-50,000,000 (30 Mb) | 200-204 |

Both regions additionally contain an **exact 200 kb duplicate** of an
internal segment as an extra contig (`PARALOG_1`) — a constructed
zero-mismatch paralog. Planted variants inside the duplicated segment's
original coordinates are the known "repeat/low-mappability context";
everything else is "unique context." This recreates the F1534C situation
with controlled truth instead of a RepeatMasker BED (a RepeatMasker BED can
be dropped in later to re-stratify; the constructed paralog has the
advantage of being exactly 0-mismatch).

## Claims and pass criteria

Each claim names its truth source, metric and threshold. A cell "passes a
claim" only if all its seeds pass. Failures are reported as failures.

| ID | Claim | Truth | Metric | PASS if |
|---|---|---|---|---|
| A1 | At ≥10×, normal library, unique context, SNPs are near-perfect | simulated region (ART, HiSeq-like errors) | rtg vcfeval SNP precision / recall | depth 10×: P ≥ 0.99 and R ≥ 0.99; depth 20× and 30×: P ≥ 0.995 and R ≥ 0.995 |
| A2 | At low depth, surviving GQ≥20 calls are mostly right | simulated region | genotype concordance among GQ≥20 variant calls, unique context | 4× and 5×: ≥ 0.95; 2×: no threshold (exploratory — expected to fail, failure is a finding) |
| A3 | Indels are recoverable at depth | simulated region | indel F1 (vcfeval), unique context | ≥ 0.90 at ≥10× |
| A4 | GQ≥20 means ~99% (calibration) | simulated region | empirical genotype error rate per GQ bin, ≥10×, normal library, unique context | err(GQ≥20) ≤ 0.01 and err(GQ≥30) ≤ 0.001 |
| A5 | Short-insert libraries inflate GQ (v0.1.3 has no overlap clipping) | simulated 61 bp-insert / 95 bp-read library | err(GQ≥20) at 10×, unique context | **expected FAIL** without clipping: declared as a finding either way; with harness clipping ON: err(GQ≥20) within 2× of the normal library's |
| A6 | Null control — no false positives from nothing | reads simulated from the unmutated region | variant calls in unique context, ≥10× | ≤ 10 per 30 Mb region (direct FP rate) |
| A7 | Paralog context honesty | planted variants inside the 200 kb duplicated segment | precision + MAPQ0 fraction | **report-only**, no threshold — expected to collapse like F1534C; the pass condition is that the pipeline does not emit confident wrong calls there: ≤ 10 PASS calls inside the duplicate context |
| P1 | Pool read-level kdr fractions survive the paralog | simulated pools, AF ∈ {0, 0.05, 0.1, 0.25, 0.5, 0.9}, depths {20×, 40×, 70×, 100×}, VGSC segment + real NW_018735214.1 paralog contig | \|af_alt − truth\| from the targeted-sites report (mpileup machinery) at V410L and V1016I | AF ≥ 0.10: ≤ 0.05 at all depths; AF 0.05: ≤ 0.10 |
| P2 | Pool estimates do not drift with depth | same | \|err(100×) − err(20×)\| | ≤ 0.05 for AF ≥ 0.10 (V410L, V1016I) |
| P3 | The paralog is flagged, not confidently mis-called | same, F1534C codon inside the duplicated/paralog context | report status + mapq0_fraction | status must be `MAPQ0_ONLY` (or NO_COVERAGE), never a confident OK with wrong AF |

Orthogonal real-world check (not part of the grid): the published
phenotype-contrast numbers at V410L/V1016I for the PRJNA731165 pools
(docs/validation.md) — the only real-data anchor; three loci, no statistics.

## Grid

- Depths: 2, 4, 5, 10, 20, 30×
- Libraries: normal (350 bp insert, 151 bp reads), short (61 bp insert,
  95 bp reads — the real short-insert case measured in the random draw)
- Overlap clipping (harness-level, bamUtil clipOverlap): OFF everywhere;
  ON additionally for the short library (A5)
- Replicates: 3 seeds per TUNE cell, 5 seeds per TEST cell
- Null control: unmutated region at every (depth, library), 2 seeds
- Pool grid: AF {0, 0.05, 0.1, 0.25, 0.5, 0.9} × depth {20, 40, 70, 100} ×
  3 seeds, one pool cell plants all three codons at once

## Truth-source limits (declared, not discovered)

- **Simulation is optimistic**: ART's HiSeq-like error model has no
  context-specific artifacts, no oxidation damage, no hospital-library
  weirdness. A1-A5 numbers are upper bounds on real-world accuracy.
- **ART constraints force two declared deviations**: reads are 150 bp (the
  HS25 profile cap; the real NovaSeq data is 151 bp), and the short-insert
  library is simulated as 60 bp reads on 61 bp inserts (ART requires reads
  shorter than the insert; the fully-overlapping mechanics of the real
  95 bp-read/61 bp-insert case are preserved, though adapter read-through
  is not simulated — ART emits no adapters).
- **The pool layer is the strongest part** because its truth is exact and
  its machinery (mpileup) is simple.
- **Downsampled-deep and bamsurgeon layers are deferred** (v2 candidates);
  downsampling shares the truth caller's biases, bamsurgeon is
  type-limited — both would triangulate, neither is in v1.
- The orthogonal Sanger layer belongs to the MSc data, not this suite.

## Honesty rules

1. Thresholds above were fixed before the first run. Any later change goes
   in "Threshold changes" with a one-line justification.
2. Reported results come from the TEST region/seeds only. TUNE cells exist
   to absorb any threshold revision honestly.
3. Every cell reports all seeds (spread, not cherry-picked means).
4. A claim that fails is reported as a failure in the summary table with
   its numbers.

## Threshold changes

- **2026-12-07 (before full-grid launch, during smoke):** the `trim_overlap`
  clipper now drops pairs whose clipped reads are <15 bp. With the simulated
  short-insert profile (60 bp reads on 61±10 bp inserts) nearly every pair
  fully overlaps, so honest clipping leaves ~1 bp per read — **clip-on cells
  for the short library will lose most/all pairs** (coverage collapse), and
  A5's "clip-on error within 2× of normal" criterion will read NO_DATA.
  This is the truthful behavior: a real fully-overlapping library has the
  same property (the real 95/61 case survives only via adapter read-through
  and insert-size spread). A5 is therefore reported as-is, with the clip-on
  cells marked as a coverage-collapse finding rather than a comparison.

# Results (2026-12-08, full grid: 264 dip/null cells + 72 pool cells, 759 jobs)

## Claim verdicts (TEST region, 5 seeds, per honesty rule 2)

| Claim | Verdict | Numbers |
|---|---|---|
| A1 SNP P/R ≥0.99 at ≥10× (unique ctx) | **FAIL** | P=0.63 at 10–30× (repeat-collapse, finding 1); recall 0.27/0.55/0.58 at 10/20/30× (mask, finding 2). TUNE region for contrast: **P=0.9995–1.0000 at every depth**, recall 0.43/0.86/0.89 |
| A2 GQ≥20 concordance ≥0.95 at 4–5× | **FAIL** | test 0.71–0.79 over the ~40 surviving calls (the mask leaves almost nothing at 4×). TUNE: **PASS** ≥0.97 |
| A3 indel F1 ≥0.90 at ≥10× | **FAIL** | test F1 0.40–0.48; TUNE at 20×/30×: **PASS** |
| A4 err(GQ≥30) ≤0.001 | **FAIL** | false-positive calls carry GQ≥30 (confident wrong calls) — finding 3 |
| A5 short-insert GQ inflation | **report-only** | direction visible in the test region (gt err 0.47 short vs 0.39 normal) but confounded by finding 1; TUNE cells show a selected-subset effect (0.014 vs 0.025). The declared clip-on comparison collapsed as logged above |
| A6 null FP ≤10 per 30 Mb | **PASS 24/24 cells** | zero false positives at every depth/library/region |
| A7 paralog context (report-only) | **no confident calls inside the constructed 200 kb duplicate** | the pipeline stays silent where it cannot map uniquely |
| P1 pool AF ±0.05 | mixed | af 0.0/0.05: PASS everywhere; af ≥0.1 at 20×: FAIL — errors match binomial sampling noise (sd = √(af(1-af)/depth)); at 100× mostly PASS; the estimator is near-unbiased |
| P2 depth drift ≤0.05 | **4/8 site×af cells** | the "drift" is sampling noise (err at 20× noisy-high, at 100× tight) |
| P3 paralog flagged, never mis-called | **PASS 72/72** | `MAPQ0_ONLY`, mapq0_fraction=1.0 in every pool cell, every AF, every depth |

## Finding 1 — accuracy is region-dependent (the headline)

The two randomly chosen 30 Mb blocks behave completely differently:

| region | 10× precision | het→hom dropouts | character |
|---|---|---|---|
| chr1:30–60 Mb (TUNE) | 0.9995 | ~1 per cell | clean, unique-mappable DNA |
| chr2:20–50 Mb (TEST) | 0.63 | ~570 per cell, in 73 clusters | repeat-collapsed DNA |

In the test region, planted heterozygotes inside collapsed repeats are
called homozygous (allele-specific mapping bias collapses the haplotypes);
the dropouts cluster (worst island: 36 dropouts in 647 kb). Reads with no
planted variants (null cells) still produce **zero** false positives in
both regions — the failure mode is zygosity in repeats, not phantom
variants. Any real-sample genotype interpretation must be region-
stratified; a single genome-wide "accuracy" number would have hidden this.

## Finding 2 — the DP<10 genotype mask caps recall by design

Recall in the clean region tracks the fraction of truth sites with
post-filter depth ≥10: 2× → 0.0001, 5× → 0.026, 10× → 0.43, 20× → 0.86,
30× → 0.89. The A1 recall thresholds (0.99/0.995) are unreachable under
the pipeline's own `FMT/DP<10` mask at any depth — the mask trades recall
for the near-perfect precision the same table shows. This quantifies the
design trade; it does not contradict it.

## Finding 3 — confident false positives

Null controls: no calls from variant-free reads. But in the planted
region the ~175 false-positive calls per 10× cell carry GQ≥30 —
DeepVariant assigns high confidence to some wrong calls, so **GQ alone is
not a sufficient accuracy filter** (A4 fails for that reason).

## Reproducibility notes

- The test-region truth VCF was regenerated after the deletion-format
  fix; positional identity with the original planting was verified (all
  6,660 positions identical, same seed) before rescoring.
- Test cells were rescored against the fixed truth using the kept
  `cohort.filtered.vcf.gz` files; no cell was re-run on the GPU.
- Full per-cell data: `/home/romar/accuracy-runs/summary/grid.tsv` and
  `pools.tsv`; per-cell JSONs under `summary/cells/`, `summary/pools/`.
