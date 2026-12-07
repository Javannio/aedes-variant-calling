# Validation — 2-sample real-data run (2026-10-15)

This document is an **end-to-end pipeline test on real public data**: raw
FASTQs → fastp → Parabricks DeepVariant → GLnexus → per-caller filtering →
stats/MultiQC, plus a targeted positive control at the kdr loci. The pooled,
low-coverage, exome-capture data was chosen because it is openly available and
stress-tests the pipeline; the variant counts and genotype-based metrics below
are **pipeline diagnostics, not population-genetic results**.

## Run context

| Item | Value |
|------|-------|
| Mode | GPU — Parabricks 4.3.1 (`pbrun fq2bam` → `pbrun deepvariant --gvcf`) |
| Joint genotyping | GLnexus 1.4.1 (`DeepVariant` preset) |
| Reference | AaegL5.0, `GCF_002204515.2_AaegL5.0_genomic.fna` (~1.28 Gb, 2,310 sequences) |
| Samples | SRR14609304 + SRR14609308 (see provenance below) |
| Filtering | `bcftools` per-caller defaults (DeepVariant set): QUAL<30 per type, genotype `DP<10 \|\| GQ<20 \|\| VAF<0.2` masked to `./.` |
| Tooling | snakemake 8.15, bcftools 1.19, GATK 4.5 (unused in this run) |

## Sample provenance

Both runs are from BioProject [PRJNA731165](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA731165)
(study SRP320751, "Aedes aegypti strain:Colinas"): mosquitoes from Tapachula,
Chiapas, Mexico (collected 2018-02) exposed to permethrin in bottle bioassays.
Libraries are **exome-capture** (Illumina HiSeq 2500, 151 bp paired-end,
"RANDOM PCR" selection).

| Accession | Sample | Phenotype | Read pairs | Raw bases |
|-----------|--------|-----------|-----------:|----------:|
| SRR14609304 | Colinas pool, replicate 2 | 25 mosquitoes **dead** after permethrin | 23,828,607 | 7.20 Gbp |
| SRR14609308 | Colinas pool, replicate 2 | 25 mosquitoes **knockdown-resistant (kdr)** | 19,368,667 | 5.85 Gbp |

The local FASTQs are the **full deposited runs — no downsampling** (read
counts in flagstat, 47.7 M / 38.9 M reads, match the SRA spot counts exactly).

## Coverage and depth

| Metric | SRR14609304 | SRR14609308 |
|--------|------------:|------------:|
| Nominal depth (raw bases / 1.28 Gb) | 5.6× | 4.6× |
| Mapped | 99.48% | 99.58% |
| Duplicates | **70.0%** (33.4 M / 47.7 M) | **69.5%** (27.0 M / 38.9 M) |
| Depth after duplicate removal (`samtools coverage`) | 1.56× | 1.30× |
| Genome breadth at ≥1× (non-dup) | 15.1% | 13.7% |

The high duplication is expected for exome-capture + PCR libraries. The 15%
breadth at ~1.5× — far below the ~80% you would see at uniform 1.5× — reflects
the capture design: reads concentrate on baited targets, most of the genome is
essentially uncovered. Duplicate-marked reads are excluded by both DeepVariant
and HaplotypeCaller, so ~1.5× is the effective depth the caller saw.

## Why ~175k called variants per sample is expected (not a bug)

Typical individual *Ae. aegypti* whole-genome data (20–30×) yields millions of
variants. Three features of this dataset push the count down hard:

1. **Effective ~1.5× coverage on ~15% of the genome.** At this depth DeepVariant
   emits few confident genotypes, and the callset additionally requires
   `GQ≥20`/`DP≥10` per genotype (sites at <10× are masked to `./.`).
2. **Pools of 25 mosquitoes, not individuals.** A variant heterozygous in a
   single mosquito appears in the pool at ~2% allele frequency; a diploid
   caller can only confidently call variants common across most pool members
   (i.e. standing/lineage variants). The `VAF≥0.2` genotype mask removes the
   low-fraction tail as well.
3. **Both samples are the same strain (Colinas)** from the same experiment, so
   they share most of their variation — which is why their PASS site counts
   are nearly identical (178,805 vs 174,795 called-ALT records).

Hard filtering additionally removed 355,376 `SNP_HARDFAIL` and 47,973
`INDEL_HARDFAIL` sites — typical at low depth where QUAL/QD annotations are
unstable. If you need cohort-scale variant counts, use **individual** (not
pooled) libraries at ≥15× coverage.

## Hardware and runtimes

Hardware: Windows 11 PC, WSL2 (Ubuntu), NVIDIA GeForce RTX 3060 (12 GB,
CUDA driver 13.4 → Parabricks container CUDA 12.3), Docker Desktop engine
29.8.2, ~15 GB RAM for WSL. Image `nvcr.io/nvidia/clara/clara-parabricks:4.3.1-1`.

Wall-clock per job on 2026-10-15 (jobs ran sequentially, snakemake `--cores 4`):

| Step | SRR14609304 | SRR14609308 |
|------|------------:|------------:|
| fastp | 1.9 min | 1.6 min |
| pbrun fq2bam (align + markdup) | 33.0 min | 27.3 min |
| pbrun deepvariant | 9.8 min | 9.0 min |
| GLnexus joint genotyping (both samples) | 6.0 min | — |
| filtering, split, stats, MultiQC | < 1 min total | |

Total successful wall-clock ≈ **1 h 50 min** end-to-end for both samples
(one additional partial `fq2bam` attempt was interrupted by a client timeout
and resumed).

## Cohort callset

**Raw (GLnexus)** — `variants/cohort.raw.vcf.gz`:

| Metric | Value |
|--------|-------|
| Records | 739,006 |
| SNPs | 665,768 |
| Indels | 75,106 |
| Multiallelic sites | 6,397 |
| Ti/Tv (all sites) | 1.58 |

**After filtering** — `variants/cohort.filtered.vcf.gz`:

| FILTER | Records |
|--------|---------|
| PASS | 329,239 |
| SNP_HARDFAIL | 355,376 |
| INDEL_HARDFAIL | 47,973 |
| MONOALLELIC | 11 |
| **total** | **732,599** |

PASS set: 306,250 SNPs, 22,989 indels, 0 multiallelic sites.

## PASS-set quality metrics

| Metric | Value | Interpretation |
|--------|-------|----------------|
| Ti/Tv | **1.76** (195,165 Ti / 111,084 Tv) | Healthy for insect data (typical range ~1.5–2.0); low Ti/Tv would indicate residual false positives. Exome-capture coding targets sit near the upper end, off-target reads near the lower end |
| het/hom ratio | **0.59** (het 185,362, hom-alt 128,471) | Diagnostic only: these are pools of 25, so diploid `het`/`hom` labels are the caller's model output, not individual genotypes. A pool "het" call reflects an intermediate read-level allele fraction across pool members, not Mendelian heterozygosity |
| Called variants per sample | SRR14609304: 178,805 · SRR14609308: 174,795 | Sites with a non-reference genotype for that sample (of the 329,239 PASS sites) |

For reference, the unfiltered all-site Ti/Tv is 1.59 (including hard-filter
failures) and the unfiltered het ratio is 0.62 — hard filtering removes
low-quality calls but does not distort the site spectrum.

## kdr positive control — V410L, V1016I, F1534C

Target-site check on the sodium-channel gene *para* (LOC5567355,
`NC_035109.1:315,926,360-316,405,639`, minus strand). Codon coordinates were
derived from the MSc primer pairs in `kdr_primers.csv` (in-silico PCR against
the reference: 0 mismatches, exact product sizes) intersected with the RefSeq
isoform XM_021852340.1 CDS frame; translation was verified base-for-base
against the NCBI protein XP_021708032.1.

Literature codons follow the *Musca domestica* sodium-channel numbering used
in the kdr papers; RefSeq isoform X1 is a different-length isoform, so the
residue indices shift by non-uniform offsets (−2, −4, +20):

| Literature codon | RefSeq X1 residue (XM_021852340.1) | Offset | Genomic position (NC_035109.1) |
|------------------|------------------------------------|--------|--------------------------------|
| V410L | 408 | −2 | 316080722 |
| V1016I | 1012 | −4 | 315983763 |
| F1534C | 1554 | +20 | 315939224 |

Because these are pools of 25, results are reported as read-level allele
counts — VCF `AD` for the two called sites, read-pileup counts for F1534C
(which the caller cannot see, below) — not diploid genotypes:

| Site | Position (NC_035109.1) | REF>ALT | Codon (transcript) | AA change | Dead pool AD or pileup → AF | kdr pool AD or pileup → AF | FILTER |
|------|------------------------|---------|--------------------|-----------|----------------------------|---------------------------|--------|
| V410L | 316080722 | C>A | GTA>TTA | Val→Leu | 85,13 → **13.3%** | 4,56 → **93.3%** | PASS |
| V1016I | 315983763 | C>T | GTA>ATA | Val→Ile | 45,9 → **16.7%** | 0,25 → **100%** | PASS |
| F1534C | 315939224 — **not callable** | A>C in reads | TTC>TGC | Phe→Cys | pileup 46/53 → **86.8%** | pileup 42/42 → **100%** | no record — 0 reads pass MAPQ |

- Both resistance alleles are strongly enriched in the knockdown-resistant
  pool versus the dead pool — the biological positive control passes.
- Site depth (AD totals) is 98×/60× (V410) and 54×/25× (V1016); mean
  amplicon depths are 77×/43× (V410), 45×/18× (V1016) for the dead/kdr
  pools — far above the ~1.5× genome-wide average, i.e. inside the capture
  targets, so these are genuine calls, not coverage artifacts.
- **F1534C: not callable from these alignments — the caller never saw the
  reads.** Raw depth at `315939224` is 55/42 (dead/kdr), but **every read at
  the site has MAPQ 0**: a 200 bp window around the site is 100% identical
  (0 mismatches) to unplaced scaffold `NW_018735214.1:6901-7100` on the
  reverse strand (gene LOC110680707, *para*-like), so no read can be assigned
  to one locus. `samtools view -c -q 1` returns **0** for both pools — no
  caller-visible read exists at MAPQ ≥ 1, which is why both gVCFs contain
  reference-only blocks across the amplicon. Read-level counts that **include**
  the ambiguous reads (`samtools mpileup -x -B -Q 13`, duplicates excluded)
  recover the Cys allele at **100% (42/42) in the kdr pool and 86.8% (46/53)
  in the dead pool** — but these counts pool both gene copies and are not
  locus-specific, so they cannot be read as a per-pool frequency at F1534.

## MultiQC

`qc/multiqc_report.html` aggregates fastp, samtools flagstat/coverage and
bcftools stats per sample. In CI it is uploaded as the `multiqc-report`
artifact on every run.

## Reproducing the metrics

```bash
export PATH=$CONDA_PREFIX/bin:$PATH
cd <repo>

# Ti/Tv and counts on PASS sites only
bcftools view -f PASS variants/cohort.filtered.vcf.gz | bcftools stats - | grep -E '^(SN|TSTV)'

# het/hom ratio (PASS sites)
bcftools view -f PASS variants/cohort.filtered.vcf.gz \
  | bcftools query -f '[%GT\t]\n' | tr '\t' '\n' | grep -v '^$' | awk '
    $1=="0/1" || $1=="1/0" || $1=="0|1" || $1=="1|0" {het++}
    $1=="1/1" || $1=="1|1" {hom++}
    END {printf "het=%d hom=%d het_ratio=%.4f\n", het, hom, het/(het+hom)}'

# Per-sample called (non-ref) records — note: subset BEFORE filtering,
# bcftools view applies -i expressions before -s subsetting
for S in SRR14609304 SRR14609308; do
  printf '%s ' "$S"
  bcftools view -s "$S" -Ou variants/cohort.filtered.vcf.gz \
    | bcftools view -H -i 'GT="alt"' | wc -l
done

# kdr positive control: read-level AD allele frequencies at the two called sites
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%AD]\n' \
  -r NC_035109.1:316080722,NC_035109.1:315983763 variants/cohort.filtered.vcf.gz

# F1534C: all reads at the site are MAPQ 0 (ambiguous), so no caller can use them
for S in SRR14609304 SRR14609308; do
  samtools view -c -F 0x400 aligned/$S.markdup.bam NC_035109.1:315939224-315939224  # all reads
  samtools view -c -F 0x400 -q 1 aligned/$S.markdup.bam NC_035109.1:315939224-315939224  # caller-visible: 0
done
# read-level allele counts including ambiguous reads (reproduce Table values)
for S in SRR14609304 SRR14609308; do
  samtools mpileup -x -B -Q 13 -f <reference.fa> \
    -r NC_035109.1:315939224-315939224 aligned/$S.markdup.bam
done
```

## Caveats

- These are **pools of 25 mosquitoes** run through a diploid germline caller:
  `FMT/DP`, `GQ` and `VAF` genotype-level filters, het/hom ratios and
  `GT` labels are model outputs, not population-genetic quantities. The
  interpretable per-sample quantity is the **read-level allele frequency**
  (VCF `AD` for called sites; read pileup for F1534C, reported with and
  without ambiguous MAPQ-0 reads). Ti/Tv and site-level QUAL/FILTER metrics
  are ploidy-independent and remain meaningful.
- Per-sample `*.filtered.vcf.gz` files keep the **full PASS site set** of the
  cohort; the genotype column belongs to that sample only. Sample-specific
  record counts therefore come from `GT="alt"` subsetting (above), not from
  `bcftools stats` on the split file, which yields identical numbers for both
  samples by construction.
- Genotypes masked by the genotype-level filter keep `./.` while the site
  remains (depth is enforced per genotype so one weak sample does not delete
  a site other samples support).
- The pre-GLnexus run from 2026-10-14 is documented separately in
  `docs/run_results.md`.

# Validation — random public WGS run (2026-12-06/07)

An end-to-end machinery **exercise** on randomly drawn public SRA data (not
curated): paired-end Illumina *Ae. aegypti* runs tagged `library_strategy=WGS`
were drawn from ENA with logged seeds (`scripts/draw_random_ena.py`) and run
through the GPU path (fastp → Parabricks fq2bam → DeepVariant → GLnexus →
filtering → reports) at v0.1.3.

**Scope:** this run *exercises* the pipeline — nothing here measures call
**accuracy**. There is no truth set, no precision/recall and no concordance
with known genotypes; "PASS/Ti/Tv" values are sanity metrics, not correctness
proofs (see "Accuracy not assessed" below).

## The three-run draw and what the gates saw

| Run | Study | ENA metadata | Observed after alignment |
|---|---|---|---|
| SRR20981899 (seed 743421) | PRJNA867516 "CA5" | WGS, `library_selection=PolyA`, 13.8× claim | dup 0.538, breadth 0.061 at ~78× local → **refused** |
| SRR28538463 (seed 743421) | PRJNA1090933, Key West FL 2020 | WGS, RANDOM, 15.0× claim | 11.3×, breadth 0.887, dup 0.161 → **passed** (default gates) |
| SRR28244640 (replacement, seed 919781) | PRJNA1081855 | WGS, RANDOM, 13.2× claim | genuine WGS but **5.2×** (see below) → **passed** under a documented low-coverage overlay |

In a three-run draw, two did not match their metadata. SRR20981899's own
`library_selection=PolyA` field — on a run tagged WGS — is the likely
explanation for its ~78×-on-6%-of-the-genome signature (polyA-enriched,
transcriptome-like libraries concentrate coverage on transcribed sequence).
That is an inference from the selection field plus the breadth profile, not a
probe-design confirmation. A third discrepancy: SRR28244640's ENA
`read_count` (55,894,799) disagrees with the archive file itself
(62,459,854 pairs after `fasterq-dump`). Metadata is unreliable; the gates are
the arbiter.

## Why SRR28244640 delivers 5.2× instead of the claimed 13.2×

A **short-insert library**: insert-size peak **80 bp against 151 bp reads**
(samtools stats; mean 108.8, sd 49.1), so most pairs fully overlap and read
through into adapter. fastp discards the read-through: bases retained
**45.7%** (16.88 Gb → 7.71 Gb; mean read length 151 → 109; 38.7M reads below
the length threshold). 7.71 Gb over the 1.28 Gb genome ≈ 6.0× nominal → 5.25×
observed mean depth. Duplicates (0.068) and mapping (0.987) are *not* the
cause. v0.1.3 has **no overlap clipping** — as with any fully-overlapping
library, its genotype qualities (GQ) are expected to be inflated, and its
fastp duplication estimate (0.253 vs samtools 0.068) is inflated by
overlap-induced read similarity.

## Callsets (single-sample joints — not joint calling)

Per-sample GLnexus joints were used because the 2-sample WGS joint exceeds
this machine's memory (see Findings). **These are single-sample cohorts, not
joint genotyping** — cohort-scale validation remains the exome 2-sample run
above.

| Metric | SRR28538463 (11.3×) | SRR28244640 (5.2×) |
|---|---|---|
| QC gates | all PASS (mapping 0.987, dup 0.161, breadth 0.887) | PASS under overlay (dup 0.068, breadth 0.710) |
| fastp base retention | 100.0% (148 bp reads, insert mean 834) | 45.7% (151→109 bp, insert peak 80) |
| Raw cohort records | 12,311,675 | 4,921,378 |
| PASS sites | 5,747,210 (5,205,214 SNPs) | 708,830 (674,135 SNPs) |
| **Ti/Tv (PASS, all sites)** | **1.32** | **1.73** |

`reference.exclude_bed` was **empty** — no repeat mask was applied; the
Ti/Tv values include any repetitive-sequence noise.

### Ti/Tv stratified by genotype depth (called GT only)

| Depth bin | SRR28538463 | SRR28244640 |
|---|---|---|
| 10–14× | 1.08 | 1.53 |
| 15–19× | 1.09 | 1.65 |
| 20–29× | 1.12 | 1.85 |
| ≥30× | 1.24 | 1.99 |

The shallow sample follows the textbook pattern (errors concentrate at low
depth; Ti/Tv → 1.99 at ≥30×). The Key West sample sits **flat at 1.08–1.24
across all depth bins** — that is *not* the signature of low-depth error and
is currently unexplained (residual false positives across depths, an unusual
sample, or a non-single-organism library — the study title says "isolate"
but nothing here verifies it). Without a truth set we do not adjudicate.

## kdr targeted-sites audit (read level, with MAPQ-0 audit)

| Sample | Site | Depth | Ref/Alt | AF | mapq0 | Status |
|---|---|---|---|---|---|---|
| SRR28538463 | V410L | 12 | 8/4 | 0.33 | 0.0 | OK |
| SRR28538463 | V1016I | 4 | 1/3 | 0.75 | 0.0 | OK |
| SRR28538463 | F1534C | 5 | 0/5 | 1.00 | **1.0** | MAPQ0_ONLY |
| SRR28244640 | V410L | 4 | 4/0 | 0.00 | 0.0 | OK |
| SRR28244640 | V1016I | 14 | 14/0 | 0.00 | 0.0 | OK |
| SRR28244640 | F1534C | 8 | 8/0 | 0.00 | **1.0** | MAPQ0_ONLY |

- Key West 2020: V1016I alt reads observed 3/4 (n=4 — loose), V410L 4/12.
- SRR28244640: **no alt reads observed** at V410L (n=4) — roughly a 6% chance
  a heterozygote would look homozygous-reference at that depth; V1016I n=14
  is firmer. Neither is a genotype call.
- F1534C reads are all MAPQ 0 in both samples, **consistent with the
  multi-mapping at this locus** seen in the exome pools (all-MAPQ0 shows the
  site is multi-mapped; it does not by itself identify which paralog).
  Four unrelated libraries now show the same pattern.

## Findings

1. **Parabricks docker outputs were root-owned**, breaking snakemake's
   post-job output touch on ext4 (the first validation ran on Windows
   drvfs, which masks ownership). Fixed: GPU rules now pass
   `--user $(id -u):$(id -g)` to the container.
2. **GLnexus WGS joint memory scales with sample count**: a 2-sample joint
   OOM-killed at 27.1 GB RSS on a 28 GB WSL cap (single-sample peaks
   ~26.8 GB). Per-sample joints are *not* a substitute for joint calling; a
   real multi-sample WGS cohort on this hardware requires **GLnexus `--bed`
   sharding by contig** (run per-region joints and merge) or a ≥48 GB
   machine.
3. **Three independent metadata failures in one draw**: a polyA library
   tagged WGS; a 13.2× claim delivered at 5.2× (short-insert read-through);
   a spot count that disagrees with the archive file. Gates over metadata.
4. The filter-tag preflight passed on both joints (no silently-skipped
   annotations), and v0.1.3's multiallelic splitting + per-caller filter set
   behaved as designed.

## Accuracy not assessed

Nothing in this run measures whether the variant calls are *correct*: no
truth set, no precision/recall, no concordance against known genotypes.
This section documents that the machinery executed correctly on unchosen
data and that its self-checks (gates, preflight, audit statuses) fired
appropriately. Claims are limited to "verified/exercised", not "validated"
in the accuracy sense.

## Reproducing

```bash
# draw (committed script, logged seeds): ENA query WGS+PAIRED+ILLUMINA
python scripts/draw_random_ena.py --seed 743421 --min-depth 13 --max-gb 6.5 \
    --exclude PRJNA731165,PRJNA867516,PRJNA1090933 --count 1
# download: https://sra-pub-run-odp.s3.amazonaws.com/sra/<ACC>/<ACC> (range-chunked)
# convert:  fasterq-dump --split-3 -e 8 -o reads/<ACC> reads/<ACC>.sra
# run:      snakemake --cores 12            # default gates
#           snakemake --cores 12 --configfile config/validation_qc.yaml  # low-coverage overlay
# metrics:
bcftools stats -f PASS variants/cohort.filtered.vcf.gz | grep '^TSTV'
samtools stats aligned/<ACC>.markdup.bam | awk '/^IS/{if($3+0>b){b=$3+0;p=$2}}/insert size average/{m=$NF}END{print "peak",p,"mean",m}'
cat variants/targets_report_combined.tsv
```
