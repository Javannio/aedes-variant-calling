#!/usr/bin/env python3
"""Balanced whole-contig chunking for GLnexus region sharding.

GLnexus joint genotyping loads every gVCF into memory at once, which caps
cohort size on memory-limited machines. Splitting the reference into a few
balanced whole-contig chunks and running GLnexus per chunk with --bed bounds
the peak; the shard VCFs are concatenated afterwards (contigs are disjoint,
so the gather is order-deterministic in .fai order).

The chunking balances by cumulative contig length, not contig count, so the
~1,900 AaegL5 scaffolds do not spawn thousands of tiny shards; tiny
scaffolds are grouped with neighbours. Contigs are never split, which keeps
each shard's output coordinate-sorted for bcftools concat.
"""

import os


def balanced_contig_chunks(fai_path, n_chunks):
    """Group whole contigs from a .fai into ~n_chunks balanced chunks.

    Returns a list of chunks, each a list of (name, length) tuples in .fai
    order, or None when sharding is not applicable (n_chunks <= 1, the
    .fai is missing, or it has no contigs) — callers fall back to the
    single-pass rule.
    """
    if n_chunks <= 1 or not fai_path or not os.path.exists(fai_path):
        return None
    contigs = []
    with open(fai_path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                contigs.append((parts[0], int(parts[1])))
    if not contigs:
        return None
    n_chunks = min(n_chunks, len(contigs))
    target = sum(length for _, length in contigs) / n_chunks
    chunks, current, current_len = [], [], 0
    for name, length in contigs:
        if current and current_len >= target and len(chunks) < n_chunks - 1:
            chunks.append(current)
            current, current_len = [], 0
        current.append((name, length))
        current_len += length
    if current:
        chunks.append(current)
    return chunks


def bed_lines(chunk):
    """BED3 lines (0-based half-open) covering one chunk's contigs."""
    return "\n".join(f"{name}\t0\t{length}" for name, length in chunk)
