# Accuracy suite v2 — plan and pre-declared rules

**Status: ACCEPTED.** The PROPOSED thresholds in sections 4 and 5 were accepted
by the repository owner on 2026-12-08 ("proceed"). Frozen at tag
`accuracy-claims-v2` before any v2 cell was run. No v2 results exist; every
results cell below is `TBD`.

> **Note (2026-12-24):** the separate low-coverage clip/mask track from
> 2026-11-14–16 (post-split genotype mask, callable-GQ stats + missingness
> gate, insert-peak gate, and a planned `bamutil clipOverlap` end-to-end
> rerun of SRR28244592/SRR17521326) was **superseded by this v2 campaign**:
> overlap handling lives in the test harness (`trim_overlap`, the A5
> clip-on coverage-collapse expectation), and the frozen thresholds were
> tuned against the main-line (cohort-level) genotype filter, which that
> track would have changed. The unmerged work is preserved at local branch
> `wip/nov16-lowcov` (commit `ee369c5`, "WIP snapshot ... local only, do
> not push"). v2 results are in `test/accuracy/RESULTS-v2.md`.

## 1. What v1 taught us (and why v2 changes the design)

1. Accuracy depended on the block: clean TUNE block precision ≈ 0.9995, repeat-collapsed TEST block 0.63.
   One TUNE + one TEST block cannot show a distribution.
2. The TUNE block was clean, so a repeat filter could not have been tuned on it. v2 tunes on blocks that
   contain repeat-rich DNA.
3. Several v1 thresholds were unreachable by design (recall ≥ 0.99 under a DP<10 mask; pool error ±0.05 at 20×
   where binomial noise alone is ~0.11). v2 states claims the pipeline could in principle meet.
4. The v1 TEST region has been inspected. **It is retired.** v1 numbers may be quoted only as "v1 (inspected) results".

## 2. Design

- 24 blocks × 5 Mb on NC_035107.1 / NC_035108.1 / NC_035109.1, from `design_blocks.py` (seed 7).
  Blocks are scored for repeat content, split into low/mid/high repeat tertiles, and each tertile is split
  half TUNE / half TEST. Both roles contain clean and repeat-rich DNA.
- **Measured caveat (2026-12-08, before tagging):** AaegL5's soft-mask fraction
  varies only **44–52%** across the genome (TE-dense everywhere), so the tertile
  contrast is modest — the tertiles rank-order blocks rather than separating
  regimes. v1's block contrast (chr1:30–60 vs chr2:20–50) was driven by
  *segmental duplications*, not total mask fraction. The informative
  natural-repeat signal in v2 comes from the retained BAM slices and the
  per-site MQ0F annotations, not from the tertile split itself; B-claims
  are still reported per-tertile as declared.
- Block TSV: `test/accuracy/blocks_v2.tsv`,
  SHA-256 `4bf31ef4c0022fb7a109063b116638af3ea9c502085e24ed85c99f5042953119`.
  Committed with this file before any v2 cell was run. **Do not edit.**
- Seeds: TUNE 100–111, TEST 300–311 (one seed per block); 3 extra seeds per TEST block for the 10× and 20× cells.
- Grid (unchanged from v1 where possible): depths 2, 4, 5, 10, 20, 30×; libraries normal and short; null control.
- Constructed paralog (PARALOG_1) kept in every block as in v1, plus the
  collapsed segment (B6) and diverged near-copies (regime caveat above).

## 3. Interventions (each switchable, so each can be ablated)

| ID | Change | Config |
|----|--------|--------|
| F0 | v0.1.3 baseline | `context_filter: {max_depth_mult: null, max_mq0_frac: null}` |
| F1 | HIGH_DEPTH only (collapsed repeats) | `max_depth_mult: <tuned>` |
| F2 | HIGH_MQ0 only (duplicated repeats) | `max_mq0_frac: <tuned>` |
| F3 | F1 + F2 | both set |
| L1 | overlap clipping on (existing) | as v1 |

### Harness facts measured during branch integration (2026-12-08, no v2 cells run)

- **Constructed collapsed segment validated mechanically** (bwa, 2 Mb toy):
  the extra copy (simulated at 2× depth to match the diploid in-place
  coverage) produces **2.04× observed depth** inside the segment. Truth
  planted there is ambiguous by construction — **B6's metric is the
  fraction of in-segment calls masked `HIGH_DEPTH` by F1, not accuracy.**
- **Diverged near-copies (0.5%, 1%, 2%): bwa discriminates cleanly.** In
  the mechanical test, all 59 reads overlapping a planted het inside the
  diverged span mapped with **MAPQ 60, zero MAPQ-0 fraction** — a
  0.5%+ mismatch budget is enough for unique alignment. The diverged
  segments therefore test the *divergence-resolvable* repeat regime; they
  do **not** reproduce the tie-ambiguity mode. The ambiguity regime needs
  near-zero divergence (v1's PARALOG_1 is the pure-tie case — and it
  produced silence, not het→hom). The natural chr2 zygosity failures
  (normal DP, no leakage) are consistent with *some* intermediate
  divergence/structure we have not isolated; the retained BAM slices +
  the MQ0F diagnostic on the natural blocks are what will measure it.
  State the mechanism as unresolved; do not claim the diverged cells test
  it.
- **v1's repeat-mode evidence**: the chr2 het→hom dropout sites showed
  *normal* DP (10–17) with zero variant-level leakage. The ablation
  (F0/F1/F2/F3) decides which filter carries which mode; no
  pre-commitment.
- **Truth is left-normalized at prep** (`bcftools norm -f <block ref> -m
  -any`) and each block's `truth.sha256` is recorded with the block TSV —
  v1 measured ~120 indel "FPs" per cell that were purely left-align
  representation.
- **Evidence retention (v1 lesson: the BAMs were pruned, so the mechanism
  stayed unverified):** every dip cell at 10× and 20× writes an
  `evidence/truth_sites.bam` slice (±300 bp around every truth variant)
  plus `truth_sites.bed` **before** any pruning; the prune daemon never
  touches `evidence/`, context `*.tsv`, or `*.bed`. The MQ0F dropout
  diagnostic (pre-declared, report-only) is checked against these slices:
  prediction from the v1 evidence — dropout sites ≈ 0.2–0.5 MQ0F, correct
  hets ≈ 0 — **but see the diverged-copies fact above: treat the
  prediction as unresolved until the natural-block slices are measured.**

### B1 framing (plan-level, decided at integration)

B1 (allele precision ≥ 0.99) is a **sanity claim**: v1 showed 0.9990–0.9997
allele precision even in the hard block, so B1 will likely pass
everywhere. The informative claims are the genotype-level ones — **B2
(genotype precision), B5 (het→hom rate), B6 (filter response)** — and the
results narrative frames around those, with B1/B4 as background checks.

Deferred to a later version, not in v2: a post-filter classifier, two-caller consensus, a genotype-likelihood
branch for < 8×. Adding them now would make every comparison ambiguous.

## 4. Tuning rule (PROPOSED — edit before tagging)

Tune only on TUNE blocks, normal library, 10× and 20×, pooled across blocks. Run, once:

```bash
python test/accuracy/scripts/tune_filters.py \
  --pair truth_B07.vcf.gz query_B07.vcf.gz <mean_depth_B07> \
  --pair truth_B08.vcf.gz query_B08.vcf.gz <mean_depth_B08> ...   # all TUNE cells at 10x and 20x
  --mult none,1.5,2,2.5,3 --mq0 none,0.05,0.1,0.2,0.3,0.5 \
  --vtype all --target 0.99 --min-calls 1000 --out-prefix tune_v2
```

Objective: maximise recall subject to the Wilson 95% lower bound of **genotype precision ≥ 0.99** and
≥ 1000 retained calls; ties go to the least aggressive filter. If the script reports `NONE_FEASIBLE`, that
is a result: it is reported, the target is **not** relaxed silently, and any relaxation is a logged change.
The chosen values are frozen into `config.yaml` and then applied unchanged to TEST.
(Annotate for tuning by running the `context_filter` rule once with both thresholds `null`: it adds
`SITE_DP` / `MQ0F` and filters nothing.)

## 5. Claims and pass rules (PROPOSED)

Metrics are computed per repeat tertile and pooled across seeds; intervals are Wilson 95%. Allele-level and
genotype-level metrics are reported separately (a het called hom-alt is a correct allele, wrong genotype).
A claim with fewer than 2000 scored calls is "not resolvable", not pass or fail.

| ID | Claim | Metric | PASS if (TEST blocks) |
|----|-------|--------|-----------------------|
| B1 | Allele precision at ≥ 20×, normal library | allele precision, low + mid tertiles | Wilson lower bound ≥ 0.99. High tertile: report-only |
| B2 | Genotype correctness at ≥ 20× | genotype precision, low + mid | Wilson lower bound ≥ 0.98 |
| B3 | Recall among callable truth sites | recall over truth sites with BAM depth ≥ 10, ≥ 20× | ≥ 0.95 (low tertile) |
| B4 | GQ calibration, ≥ 20×, normal library | error rate of GQ ≥ 20 calls | ≤ 0.01 (upper Wilson bound reported) |
| B5 | Zygosity in repeats | het→hom-alt rate among found truth hets | ≤ 0.05 in low + mid; report in high |
| B6 | Context filters help where they should | genotype precision F3 vs F0, high tertile, paired by block | F3 ≥ F0 in every TEST block; report both |
| B7 | Filters do not hurt clean DNA | recall F3 vs F0, low tertile | loss ≤ 0.02 absolute |
| B8 | Short-insert libraries | err(GQ ≥ 20) at 10×, clip off vs on | report-only (v1 showed the clip-on comparison collapses) |
| B9 | Null control | calls from variant-free reads | report-only (cannot fail by construction) |
| P1 | Pool AF estimate within noise | truth inside the 95% binomial interval of the estimate | ≥ 90% of seeds at each AF × depth |
| P2 | Pool bias | mean signed error, V410L and V1016I | 95% CI includes 0 at every depth |
| P3 | Paralog flagged, not mis-called | status + mapq0_fraction | unchanged from v1: MAPQ0_ONLY or NO_COVERAGE, never a confident wrong OK |

A claim passes only if every seed/block in scope passes it; the per-block table is published, not just means.

## 6. Reporting template (fill after the run; do not pre-fill)

| Claim | Verdict | Numbers (n, estimate, Wilson 95%) | Blocks failing |
|-------|---------|-----------------------------------|----------------|
| B1 | TBD | TBD | TBD |

Failures first. State the tuned thresholds, the commit hash, the block-TSV SHA-256, and what was *not* tested.

## 7. Honesty rules

1. Thresholds and claims above are frozen at the tag. Changes go in the log below with commit hash, reason,
   and before/after numbers, and are re-scored on TUNE only.
2. Reported results come from TEST blocks. TUNE numbers appear only as "tuning" and are never claimed.
3. One tuning round per version. If v2 fails, the next attempt is v3 with **new blocks** and a new tag.
4. Keep v0.1.3 baseline (F0) results alongside every filtered result.

## 8. Limits (declared)

- Simulated reads are cleaner than real ones; B-claims are upper bounds on real-sample accuracy.
- The constructed paralog is a zero-mismatch duplicate; real paralogs diverge, so mapping behaviour differs.
- Collapsed repeats are modelled only if the simulation reference omits a copy that the sample genome carries;
  confirm the harness does this before reading B6, or the depth filter has nothing to catch.
- Hard genotype calls at ≤ 5× remain unsupported; v2 does not try to fix that.

## 9. Change log

| Date | Commit | Change | Reason | Before → after |
|------|--------|--------|--------|----------------|
| 2026-12-08 | 0aac38e | TUNE MQ0F grid gained a 0.4 point (none,0.05,0.1,0.2,0.3,0.4,0.5) | finer sampling near the v1 0.2–0.5 boundary | 6 → 7 mq0 points |
| 2026-12-17 | 936ab27 | Harness fixes before any v2 result existed: truth VCF declares ##INFO CONTEXT/TYPE headers (BCF write failed at prep); annotate_cell log directive + gzip without same-file mv; annotate_context parses the headerless site_context TSV; tune_v2 block id `[-4]` and output name `.chosen.json` | tune phase could not complete | none: no v2 cell had scored when fixed |
| 2026-12-17 | 936ab27 | TUNE pass 1 (B13–B24, 10×/20× normal, 24 cells, 29760 truth sites): FEASIBLE → frozen into `config.yaml`: `max_depth_mult 2.5`, `max_mq0_frac null` | declared freeze (section 4) | F0 gt-precision Wilson lo 0.9292 (1194 FP) → 0.9947 at mult 2.5 (55 FP); recall 0.5912 → 0.5894; MQ0 axis flat at every mult |
