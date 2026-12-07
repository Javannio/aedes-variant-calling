# Aedes aegypti Variant Calling Pipeline

[![CI](https://github.com/Javannio/aedes-variant-calling/actions/workflows/ci.yml/badge.svg)](https://github.com/Javannio/aedes-variant-calling/actions/workflows/ci.yml)

A portable, reproducible Snakemake workflow for germline variant calling in *Aedes aegypti* mosquitoes from Illumina whole-genome sequencing data. Adapted from the [tb-genomics-pipeline](https://github.com/Javannio/tb-genomics-pipeline) for mosquito genomics and dengue vector surveillance.

## Features

- **Portable**: Configuration-driven via `config.yaml` + optional local overrides, works on any system with conda
- **GPU-accelerated**: Optional [NVIDIA Parabricks](https://docs.nvidia.com/clara/parabricks) DeepVariant calling with GLnexus joint genotyping; GATK4 CPU fallback included
- **Reproducible**: Conda environments pin exact tool versions
- **Flexible**: Accepts FASTQ files directly or downloads from SRA
- **Standard QC**: fastp trimming (both modes), read-group-tagged alignment, duplicate marking, MultiQC; per-sample QC gates block low-quality samples before variant calling
- **Pool-seq support**: `pool_seq` samples skip diploid genotyping and get read-level allele counts instead, plus a targeted-sites report (kdr V410L/V1016I/F1534C) that reports ambiguous sites even when callers emit reference-only
- **Best-practice hard filtering**: SNP/indel split with type-specific soft filters (failing sites tagged `SNP_HARDFAIL`/`INDEL_HARDFAIL`, PASS tracked in the summary); fixed per-sample genotype mask applied **after** the split (DP≥4, GQ≥20, het-only AB≥0.2); optional repeat-exclusion BED
- **Comprehensive reporting**: Per-sample and cohort-level QC, variant statistics, MultiQC dashboard

## Pipeline Overview

```
FASTQ (input)
    │
    ▼
trimming ──► trimmed FASTQ + QC          (fastp in both modes — fq2bam does not trim)
    │
    ▼
alignment ──► Markdup BAM                (BWA-MEM + samtools markdup, or pbrun fq2bam;
    │             │                       @RG read groups set in both modes)
    │             ▼
    │      samtools flagstat + coverage
    │             ▼
    │      QC gates ──► qc/gates/*.gate.tsv   (mapping/duplicates/depth/breadth vs
    │                    config qc: thresholds; FAIL blocks that sample's calling)
    ▼
BQSR (optional) ──► Recalibrated BAM     (skipped unless known-sites VCF provided)
    │
    ▼
type router ──┬─ individual_wgs: variant calling ──► per-sample GVCF
    │         │
    │         ├─ GPU mode:   pbrun deepvariant --gvcf
    │         │                 → GLnexus (DeepVariant config; true joint genotyping)
    │         │                 → cohort VCF
    │         │
    │         └─ CPU mode:   gatk HaplotypeCaller --emit-ref-confidence GVCF
    │                       (scattered: balanced whole-contig chunks, gathered back)
    │                       → gatk GenomicsDBImport (contig intervals merged into
    │                         ~N GenomicsDB arrays — slow on fragmented refs otherwise)
    │                       → gatk GenotypeGVCFs (gendb:// workspace)
    │         │
    │         └─ pool_seq:   mpileup allele counts ──► *.allele_counts.tsv.gz
    │                       (no diploid GT — pools are allele frequencies)
    │
    ├─ all samples: targeted-sites report ──► variants/targets_report.tsv
    │                  (read-level ref/alt counts at config reporting.targets,
    │                   with/without ambiguous MAPQ-0 reads; e.g. F1534C is
    │                   always visible there even when callers say reference)
    ▼
bcftools hard filtering ──► Filtered cohort VCF   (individual_wgs only)
    │   - SNPs and indels filtered separately (site-level only; failing
    │     sites keep a SNP_HARDFAIL/INDEL_HARDFAIL tag — records_PASS
    │     vs records_total in the summary reports the PASS share)
    │   - optional: regions in exclude_bed (e.g. RepeatMasker) skipped
    ▼
bcftools split ──► Per-sample split VCFs (pre-mask)
    │
    ▼
per-sample genotype mask ──► *.filtered.vcf.gz
    │   - DP≥4, GQ≥20 and het-only AB≥0.2 applied AFTER the split
    │     (a cohort-level AD expression would evaluate sample 0 for
    │     every sample — that old bug blanked 99.9% of genotypes)
    │   - missingness gate: masked fraction ≤ qc.max_genotype_masked_fraction
    ▼
callable stats + bcftools stats + MultiQC ──► Summary reports
        variants/variant_summary.tsv carries records_total / records_PASS,
        masked_fraction and callable GQ≥10 / GQ≥20 fractions per sample
```

### Why two genotyping paths?

Parabricks DeepVariant GVCFs do not contain the `<NON_REF>` allele that GATK's
`GenotypeGVCFs`/`GenomicsDBImport` require, so GPU mode joint-calls with
[GLnexus](https://github.com/dnanexus-rnd/GLnexus) (the standard DeepVariant
cohort caller) instead. GPU mode is therefore true joint genotyping, not
per-sample calling + merge — genotypes at sites private to another sample are
correctly called hom-ref rather than no-call.

## Quick Start

### 1. Clone and Setup

```bash
git clone https://github.com/Javannio/aedes-variant-calling.git
cd aedes-variant-calling
```

### 2. Install Conda Environment

```bash
# Create environment (first time only)
mamba env create -f config/environment.yaml
mamba activate aedes-variant-calling
```

For GPU mode you also need Docker Desktop (with WSL2 integration) and the
Parabricks image:

```bash
docker pull nvcr.io/nvidia/clara/clara-parabricks:4.3.1-1
```

### 3. Prepare Reference Genome

```bash
# Download and index Aedes aegypti reference (AaegL5.0)
./scripts/prepare_reference.sh ref/
```

### 4. Configure Pipeline

Defaults live in `config/config.yaml`. Put machine-specific paths in
`config/config.local.yaml` (gitignored) — it is deep-merged over the defaults:

```bash
cp config/config.local.yaml.example config/config.local.yaml
# Edit config.local.yaml with your paths
```

Key settings to modify:
- `reference.fasta`: Path to reference FASTA
- `reference.index_prefix`: BWA index prefix
- `reference.exclude_bed`: Optional BED of regions to skip (see Repeat Masking)
- `samples.sheet`: Path to sample sheet (or use `fastq_dir` for auto-discovery)
- `tools.parabricks.enabled`: `true` for GPU mode

### 5. Prepare Samples

**Option A: Sample Sheet (recommended)**

Create `config/samples.tsv`. Every row declares its **type** — the sheet is
schema-validated (`workflow/schemas/samples.schema.yaml`) before any rule
runs, and types whose branch is not implemented yet fail loudly at parse
time:

```tsv
sample	type	ploidy	pool_size	reference	group	fastq_r1	fastq_r2
AeAeg_001	individual_wgs	2	AaegL5		data/fastq/AeAeg_001_R1.fastq.gz	data/fastq/AeAeg_001_R2.fastq.gz
AeAeg_002	individual_wgs	2	AaegL5		data/fastq/AeAeg_002_R1.fastq.gz	data/fastq/AeAeg_002_R2.fastq.gz
```

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | Unique sample name |
| `type` | yes | `individual_wgs` \| `pool_seq` \| `mito` \| `long_read` |
| `fastq_r1`, `fastq_r2` | yes | Paired FASTQ paths |
| `ploidy` | no | Default 2 (`individual_wgs`/`long_read`), 1 (`mito`); must be empty for `pool_seq` |
| `pool_size` | for `pool_seq` | Number of individuals pooled (≥ 2) |
| `reference` | no | Free-text reference label (e.g. assembly name) |
| `group` | no | Free-text group label (e.g. `dead`, `kdr`) |

Type-specific rules (enforced by schema):
- `pool_seq` requires `pool_size` and forbids `ploidy` — pools run the
  allele-count branch (see "Pool-seq and targeted sites"), not diploid
  genotyping.
- `individual_wgs` / `mito` / `long_read` accept `ploidy`, forbid `pool_size`
  (`mito`/`long_read` branches are not built yet and fail loudly at parse).

**Option B: Auto-discovery from FASTQ directory**

Place paired FASTQ files in a directory (naming: `*_R1_*.fastq.gz`, `*_R2_*.fastq.gz`) and set `fastq_dir` in config.

**Option C: Download from SRA**

```bash
# Create samples.txt with SRA accessions (one per line)
echo -e "SRR1234567\nSRR1234568" > config/samples.txt
./scripts/download_sra.sh config/samples.txt data/fastq
```

### 6. Run Pipeline

```bash
# Dry run (check DAG)
snakemake -n --use-conda

# Run with 16 cores
snakemake --cores 16 --use-conda

# Run on SLURM (Snakemake 8+: plugin-based executors)
pip install snakemake-executor-plugin-slurm
snakemake --jobs 100 --executor slurm --use-conda
```

### 7. View Results

```bash
# MultiQC dashboard
xdg-open qc/multiqc_report.html

# Per-sample variants
ls variants/*.filtered.vcf.gz

# Summary tables
cat variants/variant_summary.tsv
cat qc/alignment_summary.tsv
```

## Configuration

All parameters are in `config/config.yaml` (overridable in `config.local.yaml`).
Snakemake's own `configfile:` directives handle the deep merge, and the merged
config is validated against `workflow/schemas/config.schema.yaml` — type or
structure mistakes fail at startup instead of mid-run:

| Section | Description |
|---------|-------------|
| `reference` | Reference genome FASTA, index prefix, known variants VCF, exclude BED |
| `samples` | Sample sheet path or FASTQ directory for auto-discovery |
| `output` | Output directory structure |
| `tools` | Tool-specific parameters (threads, filters, Parabricks settings) |
| `execution` | Conda usage, dry-run, intermediate file retention |
| `qc` | Per-sample QC gate thresholds (enforced before variant calling) |
| `pool_seq` | mpileup filters and candidate-site criteria for the pool allele-count branch |
| `reporting` | MultiQC toggles and the `targets` list for the targeted-sites report |

### QC gates

After alignment, every sample is checked against the `qc:` thresholds
before it is allowed into variant calling (`qc/gates/<sample>.gate.tsv`;
aggregated in `qc/gates/summary.tsv`):

| Gate | Metric | Source | Condition |
|------|--------|--------|-----------|
| `min_mapping_rate` | mapped / total reads | flagstat | `>=` (default 0.80) |
| `max_duplicate_rate` | duplicates / total reads | flagstat | `<=` (default 0.50) |
| `min_coverage_depth` | genome-wide mean depth | samtools coverage | `>=` (default 10) |
| `min_genome_fraction_covered` | covered bases / reference length | samtools coverage | `>=` (default 0.80) |
| `insert_peak_vs_readlen` | fastp insert peak / trimmed read length | fastp JSON | `>=` 1.0 (**WARN only**, never blocks) |

A failing gate stops the pipeline with the offending metric and threshold
printed (the report TSV is kept only when all gates pass; the full report is
in the rule's log). Fractions are 0–1 and depth/breadth are **genome-wide**
— for exome-capture or targeted data, lower `min_coverage_depth` and
`min_genome_fraction_covered` accordingly. `qc.enabled: false` turns gates
into report-only checks (written as `SKIP`, never fail the run).

The insert-peak check is a **library-structure flag**, not a blocker: an
insert peak shorter than a read means every pair fully overlaps (mates
read into each other), which makes nominal depth double-count the same
fragment bases — see the overlap-clipping experiment in
[`docs/lowcov_validation.md`](docs/lowcov_validation.md). It reports `SKIP`
when fastp found no insert peak (no overlapping pairs detected).

After the genotype mask, a second gate per sample
(`qc/gates/<sample>.geno_gate.tsv`, evaluated by `callable_stats`) enforces
`qc.max_genotype_masked_fraction` (default 0.95): the fraction of called
genotypes blanked by the mask must stay below the threshold — it catches
near-total blanking (the old cohort-level bug masked 99.9%) while allowing
the ~77–91% masking that DP≥4/GQ≥20 legitimately produces at ~4× coverage.

CPU-mode performance knobs (both under `tools.gatk`): `hc_scatter` controls
how many balanced whole-contig HaplotypeCaller chunks run in parallel (1 =
disabled), and `genomicsdb_num_partitions` controls how many GenomicsDB
arrays the contig intervals are merged into (0 = disabled; important for the
~1,900-contig AaegL5 reference).

## Pool-seq and targeted sites

`pool_seq` samples share alignment and QC gates with everyone else, then
branch off **before** variant calling — a pool of 25 mosquitoes has no
meaningful diploid GT, so forcing it through a germline caller would
produce garbage genotypes (het/hom, GQ, VAF-as-genotype). Instead:

**Allele counts** (`variants/<sample>.allele_counts.tsv.gz`): a whole-genome
`samtools mpileup` (`-x -B -Q 13`, BAQ off, overlapping mates removed —
the same methodology as the kdr validation) emits candidate polymorphic
positions: non-ref support ≥ `pool_seq.min_alt_reads` **and** max-alt AF ≥
`pool_seq.min_alt_af`. Columns are raw base counts plus `ref_count` and
`max_alt_*`, so allele frequencies are computed from reads, not genotypes.

**Targeted-sites report** (`variants/targets_report.tsv`, all samples):
read-level counts at every position in `reporting.targets` (defaults: kdr
V410L, V1016I, F1534C), computed from two mpileup passes — all reads, and
MAPQ ≥ `pool_seq.min_mapq_pass` — so each site is reported **with and
without ambiguous reads**:

| Column | Meaning |
|---|---|
| `depth_total` / `depth_acgt` | all reads / ACGT+ref reads at the site |
| `ref_count`, `alt_count`, `other_count` | configured ref, configured alt, remaining bases |
| `af_alt` | alt / depth_acgt (strict) |
| `af_alt_incl_ambiguous` | alt / depth_total (includes N/deletions) |
| `mapq0_fraction` | fraction of reads that fail the MAPQ pass |
| `status` | `OK`, `MAPQ0_ONLY` (no read passes MAPQ — the F1534C paralog trap), `NO_COVERAGE`, `REF_MISSING`, `OUT_OF_RANGE`, `REF_MISMATCH` |

This is how F1534C stays visible: every read there is MAPQ 0 against an
identical paralogous copy, so callers emit reference-only gVCFs, but the
report shows `MAPQ0_ONLY` with the raw counts (42/42 in the resistant
pool, ~85% in the susceptible pool — see Validation Results). Literature
positions use *Musca domestica* numbering; the RefSeq X1 residues differ
(V410L→408, V1016I→1012, F1534C→1554).

Outputs are built only for the types present: a pool-only sheet never runs
joint genotyping, a individual-only sheet never runs mpileup counting.

## Variant Filtering

Site-level hard filtering runs in `bcftools` on the **cohort** VCF, split by
variant type, with **per-caller** defaults (selected automatically from
`tools.bcftools.deepvariant` vs `tools.bcftools.gatk`):

| Type | DeepVariant (GPU) | GATK (CPU) |
|------|-------------------|------------|
| SNPs | `QUAL<30` | `QUAL<30 \|\| MQ<40 \|\| QD<2.0 \|\| FS>60.0 \|\| SOR>3.0 \|\| ReadPosRankSum<-8.0` |
| Indels | `QUAL<30` | `QUAL<30 \|\| QD<2.0 \|\| FS>200.0 \|\| ReadPosRankSum<-20.0` |

Sites that fail are **soft-filtered** (`-s SNP_HARDFAIL` / `-s
INDEL_HARDFAIL`) — records are tagged, not removed, and the summary reports
`records_total` vs `records_PASS` so the PASS share stays visible.

Genotype-level masking is a separate, **fixed** step shared by both callers
(`tools.bcftools.*.genotype_filter` in `config.yaml`):

```
FMT/DP<4 || FMT/GQ<20 || (GT="het" && (FMT/AD[0:1]/(FMT/AD[0:0]+FMT/AD[0:1]))<0.2)
```

→ masked to `./.` when true. The mask runs in `mask_genotypes` **after
`bcftools split`**, per sample: evaluating a cohort-level `FMT/AD`
expression against the merged VCF reads sample 0's AD for every sample —
that old bug blanked 99.9% of genotypes in the first validation run.
Het-only allele balance (AB≥0.2) keeps balanced hets and does not penalise
hom-ref/hom-alt calls. `filter_variants` and `mask_genotypes` both run the
**tag preflight** (`workflow/scripts/check_filter_tags.py`) first: an
expression referencing a tag the header lacks fails loudly with the caller
hint instead of silently not filtering.

After the mask, `callable_stats` writes `variants/<sample>.callable_stats.tsv`
(total, called, masked, callable GQ≥10 / GQ≥20 counts and fractions) and
enforces the missingness gate `qc.max_genotype_masked_fraction` (see QC
gates). The split VCF (`*.split.vcf.gz`, pre-mask) is kept for auditing.

GATK-only annotations (`QD`, `MQ`, `FS`, `SOR`, `ReadPosRankSum`) appear only
in the GATK set because GenotypeGVCFs guarantees them; GLnexus output lacks
them and missing tags make bcftools filter expressions silently pass — hence
the preflight and the separate site expressions per caller.

Multiallelic sites are **split before filtering** (`bcftools norm -m -any`
against the reference), so every alternate allele is evaluated separately
instead of being dropped by the old `-m2 -M2` selection.

Note: cohort-level `INFO/DP` sums depth across all samples and scales with
cohort size — depth is therefore enforced at the **genotype** level, so a
weak sample's call is masked without deleting a site that other samples
support.

## Repeat Masking and Mappability

*AaegL5* is large (~1.3 Gb), highly repetitive, and heterozygous — repeats
and low-mappability regions generate clusters of false-positive calls even
at high mapping quality. Before interpreting results:

1. Download RepeatMasker annotations for *Ae. aegypti* (VectorBase/Ensembl Metazoa)
2. Build an exclusion BED of high-copy repeats (optionally merged with
   low-mappability regions from a mappability track)
3. Set `reference.exclude_bed` in config — the filter step will skip these
   regions (`bcftools view -T ^bed`)

Without this, expect inflated SNP counts in pericentromeric and transposable
element-rich regions.

## Requirements

- **Conda/Mamba** (for environment management)
- **Snakemake ≥ 8.0**
- **GPU mode**: Docker + NVIDIA Container Toolkit + Parabricks license/image
- **Reference genome**: *Aedes aegypti* AaegL5.0 (~1.3 Gb, BWA-indexed)
- **Disk space**: ~50-100 GB per sample (intermediate files)
- **RAM**: ≥ 16 GB (32 GB+ recommended for large cohorts / GenomicsDBImport)

## Tool Versions (pinned in environment.yaml)

| Tool | Version | Purpose |
|------|---------|---------|
| fastp | 0.23.4 | Adapter trimming, QC (both modes) |
| BWA | 0.7.17 | Read alignment (CPU mode) |
| samtools | 1.19 | BAM processing, QC |
| GATK | 4.5.0.0 | HaplotypeCaller / GenotypeGVCFs (CPU mode) |
| bcftools | 1.19 | Filtering, merging, stats |
| GLnexus | 1.4.1 | Joint genotyping of DeepVariant gVCFs (GPU mode) |
| MultiQC | 1.18 | Report aggregation |
| Parabricks | 4.3.1 | fq2bam / DeepVariant (GPU mode) |

## Output Structure

```
.
├── aligned/
│   ├── *.markdup.bam          # Marked-duplicate BAMs
│   ├── *.recal.bam            # BQSR-recalibrated BAMs (if known variants)
│   └── *.bai                  # BAM indexes
├── variants/
│   ├── *.g.vcf.gz             # Per-sample GVCFs (DeepVariant/HaplotypeCaller)
│   ├── cohort.raw.vcf.gz      # Merged cohort VCF
│   ├── cohort.filtered.vcf.gz # Hard-filtered cohort VCF (site-level, soft-filtered)
│   ├── *.split.vcf.gz         # Per-sample split VCFs (pre-mask, kept for auditing)
│   ├── *.filtered.vcf.gz      # Per-sample VCFs after the genotype mask
│   ├── *.callable_stats.tsv   # Post-mask totals, masked fraction, callable GQ≥10/20
│   ├── *.allele_counts.tsv.gz # Pool-seq candidate allele counts (pool_seq)
│   ├── targets/               # Per-sample targeted-sites reports
│   ├── targets_report.tsv     # Combined targeted-sites report (all samples)
│   ├── *.variant_stats.txt    # bcftools stats per sample
│   └── variant_summary.tsv    # Cohort variant summary (records/PASS, masked, callable)
├── qc/
│   ├── fastp/                 # fastp HTML/JSON reports (both modes)
│   ├── flagstat/              # samtools flagstat
│   ├── coverage/              # samtools coverage
│   ├── gates/                 # QC gate PASS/FAIL reports + summary.tsv
│   │   │                      #   (+ <sample>.geno_gate.tsv missingness gate)
│   ├── multiqc_report.html    # Aggregated MultiQC report
│   └── alignment_summary.tsv  # Alignment metrics table
├── trimmed/                   # Trimmed FASTQ (temp, cleaned by default)
└── logs/                      # Per-rule logs
```

## Customization

### Adding Known Variants for BQSR

If you have a known variants VCF for *Aedes aegypti* (e.g., from VectorBase or a previous study):

```yaml
reference:
  known_variants: "ref/known_variants.vcf.gz"
```

Without this, BQSR is skipped entirely — the variant callers read the
markdup BAM directly (no copy is made).

### Adjusting Variant Filters

```yaml
tools:
  bcftools:
    snp_filter: "QUAL<30"
    indel_filter: "QUAL<30"
    # post-split genotype mask (shared by both callers)
    genotype_filter: 'FMT/DP<4 || FMT/GQ<20 || (GT="het" && (FMT/AD[0:1]/(FMT/AD[0:0]+FMT/AD[0:1]))<0.2)'
```

### Resource Scaling

```bash
snakemake --cores 32 --resources mem_mb=64000 --use-conda
```

## Portability Notes

- **No hardcoded paths**: All paths configurable via config files
- **Config layering**: `config.local.yaml` deep-merges over `config.yaml`
- **Conda environments**: Pinned versions ensure reproducibility across systems
- **Cluster agnostic**: Snakemake 8 executor plugins (`--executor slurm`, lsf, etc.)
- **Cloud ready**: Any Snakemake-supported executor plugin (AWS Batch, k8s, ...)

## Testing

CI runs the **full pipeline end-to-end** on every push against a tiny
paired-end fixture dataset (`test/`: two diploid samples plus one `pool_seq`
fixture reusing one pair's reads, 40 read pairs each, 300 bp reference, one
planted heterozygous SNP). The run covers trimming → alignment → QC gates →
marking → HaplotypeCaller → GenomicsDBImport → GenotypeGVCFs → filtering →
stats → MultiQC for the diploid samples, and allele counting + the
targeted-sites report for the pool — and fails if the planted SNP is not
called, absent as a pool allele-count candidate, or missing from the pool's
targeted-sites row (AF 0.25–0.75). Unit tests run first and cover the typed
sample sheet (`tests/test_sample_sheet.py`: schema, type router, loud
rejection of unimplemented types, CI fixture routing), the QC gate evaluator
(`tests/test_qc_gates.py`: parsing, thresholds, failure exit code), the
pileup/allele-count report (`tests/test_pileup_report.py`: mpileup parsing,
candidate emission, target statuses, MAPQ-0 audit), and the filter-tag
preflight (`tests/test_filter_tags.py`: expression parsing, missing-tag
detection across caller headers), and the config schema
(`tests/test_config_schema.py`: shipped configs validate, qc/pool_seq/
filter-set/targets blocks present, out-of-range values rejected). To
reproduce locally (without touching
your `config/config.local.yaml`):

```bash
bash test/make_fixtures.sh
bwa index test/ref/tiny.fa && samtools faidx test/ref/tiny.fa
gatk CreateSequenceDictionary -R test/ref/tiny.fa
snakemake --cores 2 --configfile config/config.ci.yaml
```

## Provenance: Changes from tb-genomics-pipeline

This workflow started as a copy of my [TB genomics pipeline](https://github.com/Javannio/tb-genomics-pipeline)
and was rebuilt for mosquito genomics:

| Area | TB pipeline | This pipeline | Why |
|------|-------------|---------------|-----|
| Reference | *M. tuberculosis* H37Rv (~4.4 Mb) | *Ae. aegypti* AaegL5.0 (~1.3 Gb) | Different organism; 300× larger, repetitive genome |
| Calling | TB-Profiler (lineage/AMR) | DeepVariant/HaplotypeCaller germline calling | Need population variant calls, not catalogued resistance mutations |
| Joint genotyping | N/A (isolate) | GLnexus (GPU) / GenomicsDBImport (CPU) | Cohort-level analysis of related mosquitoes |
| Filtering | Minimal (TB has low diversity) | SNP/indel split, genotype-level DP, repeat exclusion | Repetitive, heterozygous genome generates false positives |
| Execution | CPU only | Optional Parabricks GPU mode | 1.3 Gb genome makes CPU calling slow |
| Config | Mixed hardcoding | Deep-merged layered config | Portability across machines |

## Validation Results

A full 2-sample run on the real AaegL5.0 reference (GPU/Parabricks + GLnexus)
demonstrates the pipeline end-to-end on real public data: FASTQs → GLnexus →
filtering → stats, with **Ti/Tv 1.76** on the PASS set (329,239 sites) and a
targeted **kdr positive control** (V410L and V1016I detected with read-level
allele frequencies of 93% and 100% in the knockdown-resistant pool vs 13% and
17% in the dead pool; F1534C **not callable** — every read there is MAPQ 0
against an identical paralogous copy on scaffold NW_018735214.1, so caller
output is reference-only while read counts including ambiguous reads show
100%/87% across both copies).

kdr codons are conventionally numbered after the *Musca domestica*
sodium-channel sequence; RefSeq isoform X1 is a different-length isoform, so
its residue indices shift non-uniformly:

| Literature codon | RefSeq X1 residue | Offset | Position (NC_035109.1) |
|------------------|-------------------|--------|------------------------|
| V410L | 408 | −2 | 316080722 |
| V1016I | 1012 | −4 | 315983763 |
| F1534C | 1554 | +20 | 315939224 |

The test data are pooled, low-coverage exome-capture libraries, so
het/hom-style genotype metrics are pipeline diagnostics, not
population-genetic results — see the caveats in
[`docs/validation.md`](docs/validation.md), which also has all metrics and
the commands to reproduce them; the earlier pre-GLnexus run is in
[`docs/run_results.md`](docs/run_results.md).

A separate validation on two never-used public **whole-genome** runs at
~4× (`SRR28244592`, `SRR17521326`) covers the new post-split genotype mask,
missingness gate, callable-GQ metrics, the insert-peak WARN gate, and an
overlap-clipping experiment quantifying how much the 61bp-insert library's
fully-overlapping pairs inflate GQ — see
[`docs/lowcov_validation.md`](docs/lowcov_validation.md).

A third validation drew **random** ENA WGS runs (logged seeds) and let the
QC gates judge them: 2 of 3 draws were refused (one capture-mislabeled
despite its WGS tag, one 13.2×→5.2× shallow), and the two genuine samples
completed the GPU path with **Ti/Tv 1.32 / 1.73** and the F1534C
`MAPQ0_ONLY` audit reproducing on both — see `docs/validation.md`,
"random public WGS run".

## Roadmap

- **Genotype-likelihood branch for <8× samples**: diploid hard calls lose
  power below ~8× (GQ≥20 callable fractions collapse — measured in
  [`docs/lowcov_validation.md`](docs/lowcov_validation.md)). Samples under
  `qc.min_variant_calling_depth`-style thresholds should get an ANGSD /
  `bcftools mpileup` genotype-likelihood workflow (GLs, site allele
  frequencies, ANGSD-derived SFS/F<sub>ST</sub>) instead of forced GT/GQ
  genotypes.
- **Unimplemented sample types**: `mito` and `long_read` rows are declared
  in the sample-sheet schema and fail loudly at parse time; their calling
  branches are not built yet.

## Troubleshooting

**Out of memory during GenotypeGVCFs / GenomicsDBImport**:
- Increase `java_mem` in config (e.g., `"32g"`)
- Use `--resources mem_mb=64000` with cluster execution

**BWA index not found**:
- Run `./scripts/prepare_reference.sh` first
- Verify `reference.index_prefix` matches index files

**No samples found**:
- Check `samples.sheet` path and format (TSV with headers: sample, type, fastq_r1, fastq_r2)
- Every row must declare a valid `type` (`individual_wgs`, `pool_seq`, `mito`, `long_read`) — see "Prepare Samples"
- `pool_seq` rows require `pool_size` (≥ 2); other types must leave `pool_size` empty
- Or set `samples.fastq_dir` for auto-discovery

**GLnexus joint runs out of memory on multi-sample WGS cohorts**:
- WGS jointing peaks near ~26 GB per sample on the 1.3 Gb genome; 2 samples
  exceed a 28 GB WSL memory cap (OOM-kill in `genotype_gvcfs`)
- Run large WGS cohorts on a machine with ≥ 48 GB, or joint per-sample and
  merge (see `docs/validation.md`, random public WGS run)

**GPU mode: docker/gpus errors**:
- Ensure Docker Desktop WSL2 integration is enabled and `docker run --gpus all` works
- `--gpus all` belongs on `docker run`, not on `pbrun` itself

**Inflated SNP counts**:
- Set `reference.exclude_bed` (see Repeat Masking)

## Citations

If you use this pipeline, please cite:
- Original TB pipeline: [tb-genomics-pipeline](https://github.com/Javannio/tb-genomics-pipeline)
- Snakemake: Köster & Rahmann, Bioinformatics (2012); Mölder et al., eLife (2021)
- GATK: McKenna et al., Genome Research (2010); Van der Auwera & O'Connor, O'Reilly (2020)
- DeepVariant: Poplin et al., Nature Biotechnology (2018)
- NVIDIA Parabricks: https://docs.nvidia.com/clara/parabricks
- BWA: Li & Durbin, Bioinformatics (2009)
- samtools: Li et al., Bioinformatics (2009); Danecek et al., GigaScience (2021)
- bcftools: Danecek et al., GigaScience (2021)
- fastp: Chen et al., Bioinformatics (2018)
- MultiQC: Ewels et al., Bioinformatics (2016)

## License

MIT License - see [LICENSE](LICENSE) file.

## Related Work

- [tb-genomics-pipeline](https://github.com/Javannio/tb-genomics-pipeline) — the TB pipeline this was adapted from
- [dengue-caribbean-phylo](https://github.com/Javannio/dengue-caribbean-phylo) — dengue *virus* phylogenetics (this pipeline calls *mosquito* variants)
