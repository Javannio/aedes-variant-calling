#!/usr/bin/env bash
# Length-weighted mean depth over COVERED bases, using the same read exclusions as
# site_context.py (samtools coverage default: UNMAP,SECONDARY,QCFAIL,DUP).
# Weighted by contig length: an unweighted mean of per-contig depths is wrong for AaegL5.
set -euo pipefail
samtools coverage "$1" | awk 'NR>1 { L=$3-$2+1; s+=$7*L; c+=$5 } END { if (c==0) {print 0} else printf "%.3f\n", s/c }'
