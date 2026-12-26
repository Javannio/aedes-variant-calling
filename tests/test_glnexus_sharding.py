#!/usr/bin/env python3
"""GLnexus region-sharding tests: chunker, real-Glnexus parity, wiring.

1. balanced_contig_chunks: balance, disjointness, fallbacks, BED format.
2. Parity: two DeepVariant-style gVCFs over a 3-contig "genome", joint
   genotyped single-pass vs 2-shard (--bed + bcftools concat) with the
   exact commands the workflow rules run - record-identical output, no
   contig dropped or double-counted.
3. Wiring: snakemake dry-run on the CI fixture shows glnexus_shard jobs
   when tools.glnexus.shards > 1 and the single-pass genotype_gvcfs job
   when shards = 1 (Parabricks/deepvariant config; DAG only, no Docker).

    python tests/test_glnexus_sharding.py
"""

import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
from glnexus_sharding import balanced_contig_chunks, bed_lines


def run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise SystemExit(
            f"command failed: {' '.join(map(str, cmd))}\n{r.stderr[-1500:]}")
    return r


def chunker_tests():
    tmp = Path(tempfile.mkdtemp(prefix="glchunks_"))
    fai = tmp / "ref.fai"
    fai.write_text("chrA\t600\t0\t60\t61\nchrB\t400\tX\t60\t61\nchrC\t200\tY\t60\t61\n")
    chunks = balanced_contig_chunks(str(fai), 2)
    assert chunks is not None and len(chunks) == 2, chunks
    names = [n for c in chunks for n, _ in c]
    assert sorted(names) == ["chrA", "chrB", "chrC"], names
    sizes = [sum(l for _, l in c) for c in chunks]
    assert abs(sizes[0] - sizes[1]) <= 200, sizes      # balanced within one small contig
    bed = bed_lines(chunks[1])
    assert bed == "chrB\t0\t400\nchrC\t0\t200", bed
    assert balanced_contig_chunks(str(fai), 1) is None
    assert balanced_contig_chunks(str(tmp / "missing.fai"), 4) is None
    print(f"ok: chunker balance/disjointness/fallbacks (sizes {sizes})")


GQ_TEMPLATE = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of this reference block">
##contig=<ID=chrA,length=600>
##contig=<ID=chrB,length=400>
##contig=<ID=chrC,length=200>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth in this reference block">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}
{body}"""


def block(chrom, start, end, dp=18, gq=54):
    return (f"{chrom}\t{start}\t.\tA\t<*>"
            f"\t.\tPASS\tEND={end}\t"
            f"GT:DP:GQ:MIN_DP\t0/0:{dp}:{gq}:{dp}\n")


def variant(chrom, pos, ref, alt, gt, ad, pl):
    return (f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\t"
            f"GT:DP:GQ:AD:PL\t{gt}:{sum(ad)}:45:{ad[0]},{ad[1]}:{pl}\n")


S1 = (GQ_TEMPLATE.format(
    s="s1",
    body=block("chrA", 1, 99)
        + variant("chrA", 100, "C", "G", "0/1", [10, 10], "255,0,255")
        + block("chrA", 102, 600)
        + block("chrB", 1, 49)
        + variant("chrB", 50, "T", "A", "1/1", [1, 19], "255,60,0")
        + block("chrB", 51, 400)
        + block("chrC", 1, 200)))
S2 = (GQ_TEMPLATE.format(
    s="s2",
    body=block("chrA", 1, 600)
        + block("chrB", 1, 49)
        + variant("chrB", 50, "T", "A", "0/1", [9, 11], "255,0,255")
        + block("chrB", 51, 400)
        + block("chrC", 1, 19)
        + variant("chrC", 20, "G", "T", "0/1", [8, 12], "255,0,255")
        + block("chrC", 21, 200)))


def glnexus(out_gz, bed, gvcfs, tmp, tag):
    """Run GLnexus exactly like the workflow rule: stdout piped through
    bcftools view -Oz, then indexed."""
    db = tmp / f"db_{tag}"
    cmd = ["glnexus_cli", "--config", "DeepVariant", "--dir", str(db),
           "--mem-gbytes", "2", "--threads", "2"]
    if bed:
        cmd += ["--bed", str(bed)]
    cmd += [str(g) for g in gvcfs]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as p:
        r = subprocess.run(["bcftools", "view", "-Oz", "-o", str(out_gz), "-"],
                           stdin=p.stdout, stderr=subprocess.PIPE, text=True)
        p.stdout.close()
        rc = p.wait()
    if rc != 0 or r.returncode != 0:
        raise SystemExit(f"glnexus/bcftools failed (rc={rc}/{r.returncode}):\n"
                         f"{r.stderr[-1500:]}")
    run(["bcftools", "index", "-t", "-f", str(out_gz)])
    return out_gz


def parity_tests():
    tmp = Path(tempfile.mkdtemp(prefix="glparity_"))
    fai = tmp / "ref.fai"
    fai.write_text("chrA\t600\t0\t60\t61\nchrB\t400\tX\t60\t61\nchrC\t200\tY\t60\t61\n")
    gvcfs = []
    for name, text in (("s1", S1), ("s2", S2)):
        vcf = tmp / f"{name}.g.vcf"
        vcf.write_text(text)
        run(["bgzip", "-f", str(vcf)])
        run(["tabix", "-f", "-p", "vcf", str(vcf) + ".gz"])
        gvcfs.append(Path(str(vcf) + ".gz"))

    single = glnexus(tmp / "single.vcf.gz", None, gvcfs, tmp, "single")

    chunks = balanced_contig_chunks(str(fai), 2)
    shard_vcfs = []
    for i, chunk in enumerate(chunks):
        bed = tmp / f"shard{i}.bed"
        bed.write_text(bed_lines(chunk) + "\n")
        shard_vcfs.append(glnexus(tmp / f"shard{i}.vcf.gz", bed, gvcfs, tmp, f"s{i}"))
    sharded = tmp / "sharded.vcf.gz"
    with open(sharded, "wb") as fh:
        r = subprocess.run(
            ["bcftools", "concat", "-a", "-Oz"] + [str(v) for v in shard_vcfs],
            stdout=fh, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise SystemExit(f"bcftools concat failed:\n{r.stderr[-1500:]}")

    def records(path):
        q = subprocess.run(
            ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", str(path)],
            capture_output=True, text=True, check=True).stdout
        return sorted(q.splitlines())

    rec_single, rec_sharded = records(single), records(sharded)
    assert rec_single == rec_sharded, (
        f"parity broken\nsingle:\n" + "\n".join(rec_single)
        + f"\nsharded:\n" + "\n".join(rec_sharded))
    assert len(rec_single) == 3, rec_single        # chrA:100, chrB:50, chrC:20
    seen = {r.split("\t")[0] for r in rec_single}
    assert seen == {"chrA", "chrB", "chrC"}, seen  # every contig represented
    print(f"ok: single-pass == 2-shard ({len(rec_single)} records, "
          f"all contigs present exactly once)")


def wiring_tests():
    tmp = Path(tempfile.mkdtemp(prefix="glwiring_"))
    for d in ("config", "test"):
        run(["cp", "-r", str(REPO / d), str(tmp / d)])
    ref = tmp / "test" / "ref"
    for junk in ("tiny.fa.fai", "tiny.fa.amb", "tiny.fa.ann", "tiny.fa.bwt",
                 "tiny.fa.pac", "tiny.fa.sa", "tiny.dict"):
        p = ref / junk
        if p.exists():
            p.unlink()          # local index strays must not ride along
    run(["bwa", "index", str(ref / "tiny.fa")])
    run(["samtools", "faidx", str(ref / "tiny.fa")])
    run(["gatk", "CreateSequenceDictionary", "-R", str(ref / "tiny.fa")])

    local = tmp / "config" / "config.local.yaml"
    ref_fa = tmp / "test" / "ref" / "tiny.fa"

    def dry(shards):
        local.write_text(f"""# wiring-test fixture (Parabricks/deepvariant, DAG only)
reference:
  fasta: "{ref_fa}"
  index_prefix: "{ref_fa}"
  known_variants: ""
  exclude_bed: ""
samples:
  sheet: "config/ci_samples.tsv"
tools:
  threads: 2
  java_mem: "2g"
  parabricks:
    enabled: true
    mode: deepvariant
  glnexus:
    shards: {shards}
    mem_gb: 2
reporting:
  targets:
    - {{name: planted_snp, chrom: tiny_contig, pos: 151, ref: C, alt: G}}
""")
        r = run(["snakemake", "-n", "--cores", "1", "-s",
                 str(REPO / "workflow" / "Snakefile")], cwd=tmp)
        return r.stdout + r.stderr

    out = dry(2)
    assert "glnexus_shard" in out, "shard jobs missing from DAG with shards=2"
    assert "genotype_gvcfs" in out, "gather job missing from DAG"
    n_shard = out.count("glnexus_shard")
    out1 = dry(1)
    assert "glnexus_shard" not in out1, "shard jobs in DAG with shards=1"
    assert "genotype_gvcfs" in out1
    print(f"ok: DAG wiring (shards=2 -> {n_shard} glnexus_shard job(s) + "
          f"gather; shards=1 -> single-pass only)")


def main():
    chunker_tests()
    parity_tests()
    wiring_tests()
    print("\nGLnexus sharding tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
