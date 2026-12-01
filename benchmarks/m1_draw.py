"""Draw the reads over the listed DMRs one region at a time, for `m1_pofo_distance.py`.

`w2_pofo.draw` fetches all of a chromosome's DMRs in one `samtools view -M`
stream per flowcell. On the giab_2025.01 HG001 and HG005 flowcells that stream
fails on S3 for the larger chromosomes, and a retry starts the chromosome over.
This script fetches each merged DMR region on its own, with retries, and writes
the same file `w2_pofo.draw` caches (`data/w2/<platform>/<chrom>_dmrs/reads.bam`),
so `m1_pofo_distance.py` finds it and skips the draw. A read overlapping two
regions is fetched twice and kept once, as `-M` keeps it. The read set is
therefore the one `w2_pofo.draw` would write; only the record order before
sorting can differ.

Usage: `PHASEBUDGET_PLATFORM=<platform> PYTHONPATH=src:benchmarks .venv/bin/python
benchmarks/m1_draw.py [--chromosomes ...] [--workers 6]`.
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import genome_common as common  # noqa: E402
import w2_pofo as w2  # noqa: E402


def fetch(url: str, region: str, out: Path, cache: Path) -> None:
    import pysam

    here = os.getcwd()
    os.chdir(cache)  # htslib caches each remote index by basename in the cwd
    try:
        for attempt in range(20):
            try:
                pysam.view("-b", "-o", str(out), url, region, catch_stdout=False)
                return
            except pysam.utils.SamtoolsError:
                if attempt == 19:
                    raise
                time.sleep(30)
    finally:
        os.chdir(here)


def chromosome(chrom: str) -> str:
    import pysam

    d = w2.OUT / common.PLATFORM / f"{chrom}_dmrs"
    if (d / "reads.bam").exists():
        return f"{chrom}: already drawn"
    d.mkdir(parents=True, exist_ok=True)
    spans = w2.regions(chrom)
    parts = []
    for k, url in enumerate(common.BAM_URLS):
        cache = d / f"remote{k}"
        cache.mkdir(exist_ok=True)
        for i, region in enumerate(spans):
            part = d / f"region{k}_{i}.bam"
            if not part.exists():
                tmp = d / f"region{k}_{i}.part.bam"
                fetch(url, region, tmp, cache)
                tmp.rename(part)
            parts.append(part)
    unsorted = d / "reads.unsorted.bam"
    seen = set()
    with pysam.AlignmentFile(str(parts[0])) as first:
        header = first.header
    kept = 0
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as target:
        for part in parts:
            with pysam.AlignmentFile(str(part)) as source:
                for read in source:
                    key = (read.query_name, read.flag, read.reference_id, read.reference_start)
                    if key in seen:
                        continue
                    seen.add(key)
                    target.write(read)
                    kept += 1
    pysam.sort("-o", str(d / "reads.part.bam"), str(unsorted), catch_stdout=False)
    (d / "reads.part.bam").rename(d / "reads.bam")
    pysam.index(str(d / "reads.bam"))
    unsorted.unlink()
    for part in parts:
        part.unlink()
    for stale in d.glob("part*.bam"):
        stale.unlink()
    return f"{chrom}: {len(spans)} regions x {len(common.BAM_URLS)} flowcells, {kept} reads"


def main() -> None:
    from concurrent.futures import ProcessPoolExecutor

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chromosomes", nargs="+", default=list(common.CONFIRMATORY))
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    print(f"M1 draw: platform {common.PLATFORM}, {len(common.BAM_URLS)} flowcells", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for line in pool.map(chromosome, args.chromosomes):
            print(line, flush=True)


if __name__ == "__main__":
    main()
