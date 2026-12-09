#!/usr/bin/env bash
# Mechanical test of site_context.py + the annotate/filter step on a toy genome.
# Checks CODE behaviour only (not accuracy on real data).
#   Case A: reference has BOTH copies of an exact repeat  -> reads multi-map -> high MQ0F
#   Case B: reference has ONE copy but the sample has two  -> collapsed      -> ~2x SITE_DP
# Needs: bwa samtools bcftools bgzip tabix python3
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SCRIPTS="$HERE/../../../workflow/scripts"
W="${1:-$(mktemp -d)}"; mkdir -p "$W"; cd "$W"

python3 - <<'PY'
import random
random.seed(1)
rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
U1, U2, U3, R = rnd(30000), rnd(30000), rnd(30000), rnd(6000)
sample = U1 + R + U2 + R + U3                 # sample genome: two copies of R
refA = sample                                  # ref with both copies
refB = U1 + R + U2 + U3                        # ref with one copy (collapsed)
open("refA.fa","w").write(">toy\n"+refA+"\n")
open("refB.fa","w").write(">toy\n"+refB+"\n")
comp = str.maketrans("ACGT","TGCA")
rc = lambda s: s.translate(comp)[::-1]
n_pairs = int(len(sample)*25/300)              # ~25x with 2x150
with open("r1.fq","w") as f1, open("r2.fq","w") as f2:
    for i in range(n_pairs):
        ins = max(300, int(random.gauss(400, 30)))
        s = random.randrange(0, len(sample)-ins)
        frag = sample[s:s+ins]
        a, b = frag[:150], rc(frag)[:150]
        mut = lambda x: "".join(c if random.random()>0.003 else random.choice("ACGT") for c in x)
        a, b = mut(a), mut(b)
        q = "I"*150
        f1.write(f"@p{i}/1\n{a}\n+\n{q}\n"); f2.write(f"@p{i}/2\n{b}\n+\n{q}\n")
# site lists (1-based): every 400 bp in unique and repeat zones of each reference
def vcf(path, regions, contig_len):
    with open(path,"w") as v:
        v.write("##fileformat=VCFv4.2\n##contig=<ID=toy,length=%d>\n" % contig_len)
        v.write("##FILTER=<ID=PASS,Description=\"pass\">\n")
        v.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n")
        v.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n")
        for name, lo, hi in regions:
            for p in range(lo, hi, 400):
                v.write(f"toy\t{p}\t{name}\tA\tC\t50\tPASS\t.\tGT\t0/1\n")
L = len(U1)
vcf("sitesA.vcf", [("uniqueA", 2000, L-2000), ("repeatA1", L+500, L+len(R)-500),
                   ("repeatA2", L+len(R)+len(U2)+500, L+2*len(R)+len(U2)-500)], len(refA))
vcf("sitesB.vcf", [("uniqueB", 2000, L-2000), ("repeatB", L+500, L+len(R)-500)], len(refB))
PY

for X in A B; do
  bwa index -p ref$X ref$X.fa >/dev/null 2>&1
  samtools faidx ref$X.fa
  bwa mem -t 4 ref$X r1.fq r2.fq 2>/dev/null | samtools sort -o $X.bam - 2>/dev/null
  samtools index $X.bam
  bgzip -f -c sites$X.vcf > sites$X.vcf.gz; bcftools index -f sites$X.vcf.gz
  python3 "$SCRIPTS/site_context.py" --bam $X.bam --ref ref$X.fa --vcf sites$X.vcf.gz --out ctx$X.tsv
  echo "case $X mean depth (covered): $("$SCRIPTS/mean_depth_covered.sh" $X.bam)"
done

summ() { # TSV VCF-with-ID-labels -> mean SITE_DP and MQ0F per label
  python3 - "$1" "$2" <<'PY'
import sys, collections, gzip
ctx = {}
for l in open(sys.argv[1]):
    c,p,d,m = l.split(); ctx[int(p)] = (int(d), float(m))
agg = collections.defaultdict(list)
for l in gzip.open(sys.argv[2],"rt"):
    if l[0]=="#": continue
    f = l.split("\t"); p=int(f[1])
    if p in ctx: agg[f[2]].append(ctx[p])
for k,v in agg.items():
    print(f"  {k:9s} n={len(v):3d} mean SITE_DP={sum(x[0] for x in v)/len(v):6.1f}  mean MQ0F={sum(x[1] for x in v)/len(v):.3f}")
PY
}
echo "== Case A (both copies in reference): expect repeat MQ0F high, unique ~0"
summ ctxA.tsv sitesA.vcf.gz
echo "== Case B (collapsed): expect repeat SITE_DP ~2x unique, MQ0F ~0"
summ ctxB.tsv sitesB.vcf.gz

# annotate + filter on case A and B, verify FILTER labels and that existing filters are kept
for X in A B; do
  bgzip -f -c ctx$X.tsv > ctx$X.tsv.gz; tabix -f -s1 -b2 -e2 ctx$X.tsv.gz
  cat > hdr.txt <<'H'
##INFO=<ID=SITE_DP,Number=1,Type=Integer,Description="Reads covering site (mpileup)">
##INFO=<ID=MQ0F,Number=1,Type=Float,Description="Fraction of covering reads with MAPQ 0">
##FILTER=<ID=HIGH_DEPTH,Description="SITE_DP above multiple of mean depth">
##FILTER=<ID=HIGH_MQ0,Description="MAPQ0 fraction above threshold">
H
  MD=$("$SCRIPTS/mean_depth_covered.sh" $X.bam)
  MAXDP=$(python3 -c "print(int(1.6*$MD))")   # toy: a 2-copy collapse sits near 2x mean
  bcftools annotate -a ctx$X.tsv.gz -h hdr.txt -c CHROM,POS,INFO/SITE_DP,INFO/MQ0F sites$X.vcf.gz -Ou \
   | bcftools filter -e "INFO/SITE_DP>$MAXDP" -s HIGH_DEPTH -m + -Ou \
   | bcftools filter -e 'INFO/MQ0F>0.2' -s HIGH_MQ0 -m + -Oz -o filt$X.vcf.gz
  bcftools index -f filt$X.vcf.gz
  echo "== FILTER labels, case $X (ID x FILTER):"
  bcftools query -f '%ID\t%FILTER\n' filt$X.vcf.gz | sort | uniq -c
done
echo "workdir: $W"
