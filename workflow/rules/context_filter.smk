# Context filters for collapsed / duplicated repeats.
#
#   SITE_DP  excess depth      -> catches repeats COLLAPSED in the reference (reads from
#                                 two copies pile onto one; MAPQ stays high)
#   MQ0F     multi-mapped reads-> catches repeats present in the reference as near-exact
#                                 copies (reads map equally well to several places)
# The two failure modes are independent: a toy test showed exact duplicates give
# MQ0F ~1 with normal depth, collapsed repeats give ~2x depth with MQ0F ~0. Use both.
#
# Site-level filters are written to FILTER (HIGH_DEPTH, HIGH_MQ0) and appended to any
# existing FILTER values, so each can be ablated and nothing is silently overwritten.
#
# ADAPT these to your layout before use (they follow the README output structure):
#   BAM        aligned/{sample}.markdup.bam   (or the recal BAM)
#   input VCF  variants/{sample}.filtered.vcf.gz   (per-sample, after genotype mask)
# Config (config.yaml):
#   context_filter:
#     enabled: true
#     max_depth_mult: 2.0     # null = off.  SITE_DP > mult x mean covered depth -> HIGH_DEPTH
#     max_mq0_frac: 0.2       # null = off.  MQ0F > value -> HIGH_MQ0
# Values must come from tune_filters.py run on TUNE data - never from the TEST blocks.

_CF = config.get("context_filter", {})

rule mean_depth_covered:
    input:
        bam="aligned/{sample}.markdup.bam",
    output:
        "qc/depth/{sample}.mean_depth_covered.txt",
    shell:
        "bash {workflow.basedir}/scripts/mean_depth_covered.sh {input.bam} > {output}"


rule site_context:
    input:
        bam="aligned/{sample}.markdup.bam",
        bai="aligned/{sample}.markdup.bam.bai",
        ref=config["reference"]["fasta"],
        vcf="variants/{sample}.filtered.vcf.gz",
    output:
        tsv="variants/context/{sample}.ctx.tsv.gz",
        tbi="variants/context/{sample}.ctx.tsv.gz.tbi",
    log:
        "logs/site_context/{sample}.log",
    shell:
        """
        python {workflow.basedir}/scripts/site_context.py \
            --bam {input.bam} --ref {input.ref} --vcf {input.vcf} \
            --out {output.tsv}.tmp 2> {log}
        bgzip -f -c {output.tsv}.tmp > {output.tsv}
        tabix -f -s1 -b2 -e2 {output.tsv}
        rm -f {output.tsv}.tmp
        """


rule context_filter:
    input:
        vcf="variants/{sample}.filtered.vcf.gz",
        tsv="variants/context/{sample}.ctx.tsv.gz",
        tbi="variants/context/{sample}.ctx.tsv.gz.tbi",
        depth="qc/depth/{sample}.mean_depth_covered.txt",
    output:
        vcf="variants/{sample}.ctxfiltered.vcf.gz",
        tbi="variants/{sample}.ctxfiltered.vcf.gz.tbi",
    params:
        mult=_CF.get("max_depth_mult"),
        mq0=_CF.get("max_mq0_frac"),
    log:
        "logs/context_filter/{sample}.log",
    run:
        mean_depth = float(open(input.depth).read().strip())
        hdr = output.vcf + ".hdr.txt"
        with open(hdr, "w") as h:
            h.write('##INFO=<ID=SITE_DP,Number=1,Type=Integer,Description="Reads covering site (mpileup, DUP/secondary excluded)">\n')
            h.write('##INFO=<ID=MQ0F,Number=1,Type=Float,Description="Fraction of covering reads with MAPQ 0">\n')
            h.write('##FILTER=<ID=HIGH_DEPTH,Description="SITE_DP above max_depth_mult x mean covered depth (collapsed repeat)">\n')
            h.write('##FILTER=<ID=HIGH_MQ0,Description="MAPQ0 read fraction above max_mq0_frac (duplicated repeat)">\n')
        cmd = f"bcftools annotate -a {input.tsv} -h {hdr} -c CHROM,POS,INFO/SITE_DP,INFO/MQ0F {input.vcf} -Ou"
        if params.mult is not None:
            maxdp = int(float(params.mult) * mean_depth)
            cmd += f" | bcftools filter -e 'INFO/SITE_DP>{maxdp}' -s HIGH_DEPTH -m + -Ou"
        if params.mq0 is not None:
            cmd += f" | bcftools filter -e 'INFO/MQ0F>{params.mq0}' -s HIGH_MQ0 -m + -Ou"
        cmd += f" | bcftools view -Oz -o {output.vcf}"
        shell(f"({cmd}) 2> {log}")
        shell(f"tabix -f -p vcf {output.vcf} && rm -f {hdr}")
