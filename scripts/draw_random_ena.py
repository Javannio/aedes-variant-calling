#!/usr/bin/env python3
"""Draw random paired-end Illumina runs from ENA for pipeline exercises.

Reproduces the December 2026 random-public-data validation draw
(docs/validation.md, "random public WGS run"):

    # primary draw (seed 743421): 2 runs >=13x, <=6.5 GB, distinct studies
    python scripts/draw_random_ena.py --seed 743421 --count 2 \
        --min-depth 13 --max-gb 6.5

    # replacement after the QC gates refused a draw
    python scripts/draw_random_ena.py --seed 919781 --count 1 \
        --min-depth 13 --max-gb 6.5 \
        --exclude PRJNA731165,PRJNA867516,PRJNA1090933

Prints run accession, nominal depth (base_count / 1.28 Gb), FASTQ size,
study and title. The seed is part of the provenance — log it with the draw.
Nominal depth is ENA metadata, NOT observed depth: the December run showed
claims of 13.2x delivering 5.2x (short-insert read-through). Let the
pipeline's QC gates judge the data.
"""

import argparse
import csv
import io
import random
import sys
import urllib.parse
import urllib.request

ENA_PORTAL = "https://www.ebi.ac.uk/ena/portal/api/search"
GENOME = 1.28e9
FIELDS = ("run_accession,read_count,base_count,fastq_bytes,"
          "library_strategy,library_selection,experiment_title,sample_title,"
          "study_accession")


def fetch(query):
    params = urllib.parse.urlencode({
        "result": "read_run", "query": query,
        "fields": FIELDS, "format": "tsv", "limit": "0"})
    with urllib.request.urlopen(f"{ENA_PORTAL}?{params}", timeout=120) as fh:
        text = fh.read().decode()
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, required=True,
                    help="random seed (log it with the draw)")
    ap.add_argument("--count", type=int, default=2)
    ap.add_argument("--min-depth", type=float, default=13.0,
                    help="nominal depth floor (base_count / 1.28e9)")
    ap.add_argument("--max-depth", type=float, default=35.0)
    ap.add_argument("--max-gb", type=float, default=6.5,
                    help="per-run FASTQ size cap (sum of both files)")
    ap.add_argument("--exclude", default="",
                    help="comma-separated study accessions to avoid")
    ap.add_argument("--organism", default="Aedes aegypti")
    a = ap.parse_args(argv)

    query = (f'scientific_name="{a.organism}" AND '
             f'instrument_platform="ILLUMINA" AND '
             f'library_layout="PAIRED" AND library_strategy="WGS"')
    rows = fetch(query)
    pool = []
    for r in rows:
        try:
            bc, fb = int(r["base_count"]), sum(
                int(x) for x in (r.get("fastq_bytes") or "").split(";") if x.isdigit())
        except ValueError:
            continue
        depth, study = bc / GENOME, r.get("study_accession", "")
        if (a.min_depth <= depth <= a.max_depth and fb <= a.max_gb * 1e9
                and study not in a.exclude.split(",")):
            pool.append(dict(acc=r["run_accession"], depth=round(depth, 1),
                             gb=round(fb / 1e9, 2), study=study,
                             sel=r.get("library_selection", ""),
                             title=(r.get("sample_title")
                                    or r.get("experiment_title") or "")[:60]))
    print(f"qualifying pool: {len(pool)} runs (seed {a.seed})", file=sys.stderr)
    if not pool:
        return 1
    random.seed(a.seed)
    picks = random.sample(pool, min(a.count, len(pool)))
    for p in picks:
        print(f"{p['acc']}\t{p['depth']}x\t{p['gb']}GB\t{p['study']}\t"
              f"sel={p['sel']}\t{p['title']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
