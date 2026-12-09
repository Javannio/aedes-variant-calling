# Accuracy claims — pre-declared before any run

**Status: DECLARED 2026-12-07, before the first accuracy cell was executed.**
Frozen at tag `accuracy-claims-v1` (commit 0ec08ae). These thresholds were
fixed before running. Any threshold change after seeing results must be
logged in "Threshold changes" at the bottom of this file, justified, and
re-scored on the tuning region only.

**Results live in a separate file — `test/accuracy/RESULTS.md` — so this
declaration stays exactly as tagged.**

The December 2026 random-public-data exercise verified the machinery ran
correctly; it did not measure accuracy. This suite measures accuracy
against constructed truth.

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

**Declared limitation (noted after v1, for v2):** "unique context" as
defined here includes the *natural* repeats of AaegL5 inside each block —
chr2:20-50 Mb carries substantial natural collapsed-repeat content, and
v1 results conflate the constructed paralog context with natural repeats.
v1 numbers are reported as declared; the stratification fix is a v2 design
change, not a re-scoring of v1.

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
- Downsampling-deep and bamsurgeon layers are deferred (v2 candidates);
  downsampling shares the truth caller's biases, bamsurgeon is
  type-limited — both would triangulate, neither is in v1.
- The orthogonal Sanger layer belongs to the MSc data, not this suite.

## Honesty rules

1. Thresholds above were fixed before the first run. Any later change goes
   in "Threshold changes" with a one-line justification.
2. **Reported results come from the TEST region/seeds only.** TUNE cells
   exist to absorb any threshold revision honestly. TUNE numbers may
   appear *only* explicitly labelled "for contrast" — they are never
   claimed as results.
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
- **2026-12-08 (after the full grid, before reporting):** results were
  moved to a separate file (`RESULTS.md`) so this declaration remains
  exactly as tagged (`accuracy-claims-v1`, commit 0ec08ae).
- **2026-12-08 (logging a runtime incident, not a threshold change):** the
  TEST region was first prepped at 12:45 on 2026-12-07 by a mis-launched
  grid run using an intermediate, uncommitted version of the truth planter
  whose deletion records had an empty ALT field (invalid VCF; rtg vcfeval
  returned no data for all TEST cells). The deletion-anchor fix and the
  scoring fixes were all in place by the suite's first commit (0ec08ae).
  After the grid completed, the TEST truth was regenerated with the
  committed script — **positional identity verified (all 6,660 planted
  positions identical to the original planting, same seed 777)** — and
  every TEST cell was rescored against it using the kept per-cell
  `cohort.filtered.vcf.gz`. No cell was re-run on the GPU; no positions
  changed; only the deletion-record representation was corrected.
