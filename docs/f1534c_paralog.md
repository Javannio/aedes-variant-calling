# F1534C paralog resolution — side experiment (2026-12-24)

Branch `exp/f1534c-paralog`. The frozen v2 pipeline is untouched: nothing
here is merged, and the masking was tested by targeted realignment only.

## Question

The kdr positive control recovers V410L and V1016I but never F1534C: every
read at chr3:315,939,224 (`NC_035109.1`, VGSC X1 residue 1554, REF=A,
kdr alt=C) is MAPQ 0 because of an identical paralogous copy on the
unplaced scaffold `NW_018735214.1`. Haplotig or real duplication? If
haplotig: mask only the duplicated interval, realign, and compare depth
and allele fraction before/after. If real duplication: do not mask;
report the combined count.

## Evidence: the scaffold is a likely unpurged haplotig

| Fact | Measurement |
|---|---|
| Scaffold | `NW_018735214.1`, 36,252 bp, unplaced, `AGWG_AaegL5_hic_scaff_1751_PBJ_arrow` (Primary Assembly) |
| Assembly provenance | AaegL5.0 was built with FALCON-Unzip ("haploid-with-alt-loci"); the AaegL5 paper documents "extensive sequence overlap among the contigs, consistent with the assembly of numerous alternative haplotypes" that were merged — unplaced leftovers like this one are exactly that debris |
| Duplicated interval | scaffold 1–31,305 ≈ chr3:315,932,220–315,963,525 (31.3 kb) at 99.88%: **zero SNPs**, only 22 single-base deletions + 15 single-base insertions (assembly-error indels) |
| F1534C codon | chr3:315,939,224 = scaffold:29,252 (reverse complement); the 2,001 bp window is 100% identical (`NM:0`) |
| Genome-wide check | the 2 kb window maps nowhere else in the 1.28 Gb reference — exactly two loci (read `XA` tags point only at the scaffold) |
| "Unique" scaffold parts | none exist in real genomes: the 31,305–33,740 middle segment is an internal second copy of chr3:315,934,736–315,938,200 (inside the main interval); positions 35,970–36,252 and the first ~5 kb have **0.00× depth** in both WGS samples |
| Copy number (WGS ~4×) | per-copy depth 2.8–3.6×, combined 6.4× vs local single-copy flanks 4.1–5.0× → **1.3–1.6×**, not the ~2.0× a fixed real duplication would give |
| Multimapping | all reads at both loci MAPQ 0 with an ~50/50 primary split; zero shared primary names; pools split equally (15.8×/15.8× and 10.9×/10.7×) |

Caveat, stated honestly: "likely haplotig", not proven. The zero-SNP
identity fits an assembly duplicate but also a very recent real
duplication — copy number is what separates the two, and **1.3–1.6×
combined depth from two low-coverage (~4×) samples is suggestive only**.
Deeper WGS samples would settle it much better. The structural evidence
(unplaced leftover, zero SNPs with assembly-style indels, internal
re-duplicate, no zero-depth unique content) all points the same way, and
the masking experiment is safe for the F1534C question either way: the
two copies are allele-identical at the site, so combining them gives the
same answer under both hypotheses.

## Masking experiment

Protocol: mask the scaffold — its full read-bearing extent *is* the
duplicated interval, so omitting the 36,252 bp scaffold from the
reference equals masking only that interval (a production fix could
N-mask scaffold:1–36,252 or drop it from the bwa index). Extract every
read pair overlapping either locus (duplicate-, secondary- and
supplementary-flagged records excluded), realign against the chr3
200 kb window alone, and compare the exact site.

| Sample | BEFORE (chr3 + scaffold, unique) | AFTER (masked, realigned) | MAPQ after |
|---|---|---|---|
| SRR14609304 (susceptible pool) | 98 C / 14 A, depth 112 (54+58) | identical: 98 C / 14 A, depth 112 | 112/112 reads MAPQ 60 |
| SRR14609308 (kdr pool) | 84 C / 0 A, depth 84 (42+42) | identical: 84 C / 0 A, depth 84 | 84/84 reads MAPQ 60 |
| SRR28244592 (WGS, Florida 2014) | 18 C, depth 18 | identical, depth 18 | 18/18 MAPQ 60 |
| SRR17521326 (WGS, Australia 2020) | 4 A (ref), depth 4 | identical, depth 4 | 4/4 MAPQ 60 |

Depth conservation is exact (112 = 54+58, 84 = 42+42): the realignment
recovered every unique fragment and invented none, and the conservation
holds allele-for-allele (14 A + 98 C and 0 A + 84 C before and after).
AF is unchanged by construction; what changes is that the calls become
**unique — MAPQ 0 → 60**.

Audit note (2026-12-26): the Colinas rows above were re-derived with the
exact commands in "Reproduce"; an earlier draft of this table carried
inconsistent figures for SRR14609308 (depth 79 with a "80 MAPQ 60, 1
MAPQ 0" histogram = 81 reads) that did not reproduce and are superseded.
The two WGS rows (18 = 6+12, 4 = 1+3) were not re-verified in that audit
and should be re-run before being quoted.

## Verdict

- **Resolved for the Colinas validation pools** (≥ 20 unique reads):
  F1534C C-allele fraction is **high in both pools** — 0.875 (98/112) in
  the susceptible (dead) pool and 1.000 (84/84) in the kdr pool. That is
  a small contrast and **no phenotype claim is made from it**; the number
  is specific to these Colinas pools and must not be generalised to
  other strains or populations (e.g. Jamaica). V410L/V1016I remain the
  informative kdr markers.
- **Coverage-limited for the two WGS samples** (18 and 4 unique reads):
  direction consistent (C in the Florida sample, ref in the Australian
  one) but below the bar.
- **Pipeline recommendation (not applied):** exclude `NW_018735214.1`
  from the alignment reference as a new reference **version** (the
  haplotig call stays "likely" — deeper WGS copy-number evidence would
  firm it up; the site-level answer is unaffected either way). Expected
  effect: F1534C becomes a normal callable site (MAPQ 60, full depth);
  the only other affected calls would be ~30 spurious 1–2 bp indels
  across the 31 kb interval, which callers already suppress as MAPQ-0
  artifacts today. Before any accuracy claim is made for the new
  reference, V410L/V1016I and the accuracy suite must be rerun on it;
  `accuracy-claims-v2` (frozen on the current reference) is left as is.

## Reproduce (core commands)

```bash
# two-locus + extent: map the F1534C window and the whole scaffold
samtools faidx $REF NC_035109.1:315938224-315940224 > chr3_f1534c_2kb.fa
samtools faidx $REF NW_018735214.1 > NW_018735214.1.fa
bwa mem -k 19 NW_018735214.1.fa chr3_f1534c_2kb.fa          # NM:0, pos 28252
bwa mem -k 19 chr3_200kb.fa NW_018735214.1.fa               # 31.3kb extent, indel-only divergence

# before: dup-excluded pileups at both loci
samtools mpileup -aa -B -Q 0 -q 0 --ff UNMAP,SECONDARY,QCFAIL,DUP \
  -r NC_035109.1:315939224-315939224 sample.markdup.bam
samtools mpileup -aa -B -Q 0 -q 0 --ff UNMAP,SECONDARY,QCFAIL,DUP \
  -r NW_018735214.1:29252-29252 sample.markdup.bam   # reverse strand: G=alt, T=ref

# after: extract both loci (dup-free), realign without the scaffold
samtools view -F 0xF04 sample.markdup.bam \
  NC_035109.1:315932070-315963675 NW_018735214.1:1-36252 | cut -f1 | sort -u > names.txt
samtools view -h -N names.txt -F 0xF04 sample.markdup.bam \
  | samtools collate -u -O - \
  | samtools fastq - -1 R1.fq -2 R2.fq -0 s0.fq -s /dev/null
bwa mem chr3_200kb.fa R1.fq R2.fq > after.sam
# then pileup chr3:315939224 in window coordinates (offset 100001)
```
