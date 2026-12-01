"""M1: parent of origin from methylation, carried along phase blocks (registered test).

Two omics meet here. Nanopore reads carry both the variant letters (the
genome) and 5mC marks (the methylome). At a known imprinted DMR one parent's
copy is methylated, so the methylation of each haplotype says which haplotype
came from which parent; the phase then carries that label to every variant of
the block. W2 (`w2_pofo.py`) found the label wrong for 16 per cent of variants
on HG002. Development on HG002 (`2026-12-01_m1_dev*.txt`) split that error in
two: DMRs reported by a single earlier study often name the other parent in
HG002, and labels far from a DMR inherit the phaser's switch errors.
`docs/design/m1-pofo-distance.md` states the three predictions this script
scores on two genomes it never saw.

Per chromosome: every read over the listed DMRs (eLife 2022;11:e77898,
supplementary file 1) is haplotagged by the truth, by `whatshap phase` and by
LongPhase at 30-fold, and `modkit pileup` gives each haplotype's methylation.
A DMR is called under a tagging when one haplotype is methylated at least 0.2
above the other over at least 5 CpGs with coverage 3 or more on each (W2's
rule); the listed parent's haplotype is the methylated one. Each variant of
the phaser's block takes the call of its nearest called DMR of the same
class: replicated (the table's Reference column names two or more studies) or
single-study. A label is wrong when it names the other allele than the
parental truth: v5.0q oriented by trio transmission (HG002, as in W2), GIAB's
trio transmission truth (HG005), the Platinum Pedigree truthset oriented by
NA12891 and NA12892's genotypes in the 1000 Genomes high-coverage panel
(NA12878). A called DMR names the wrong
parent when more than half of its labelled variants within 5 kb of its middle
are wrong; DMRs with none there are not judged.

Usage: `PHASEBUDGET_PLATFORM=cal_v5 PYTHONPATH=src:benchmarks .venv/bin/python
benchmarks/m1_pofo_distance.py dev`, and `PHASEBUDGET_PLATFORM=<hg001_v5|hg005_ont>
... m1_pofo_distance.py test` for each test genome.
"""

from __future__ import annotations

import argparse
import gzip
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import genome_common as common  # noqa: E402
import w2_pofo as w2  # noqa: E402

from phasebudget.confidence import Units, binomial_cdf  # noqa: E402

PHASERS = {"whatshap": ("phaser", "whatshap_30.vcf.gz"),  # W2's cache name for whatshap
           "longphase": ("longphase", "longphase_30.vcf.gz")}
GRID = (1e3, 2e3, 5e3, 1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1e6, 2e6, 5e6, math.inf)
BINS = ((0, 100_000, "under 100 kb"), (100_000, 1_000_000, "100 kb to 1 Mb"),
        (1_000_000, math.inf, "1 Mb or more"))
NEAR = 5_000  # a DMR's own call is judged on its labelled variants this close to its middle
LOCUS_GAP = 1_000_000
TEST_GENOMES = ("hg001_v5", "hg005_ont")
CELLS = len(TEST_GENOMES) * len(PHASERS)
LEVEL = 0.05 / CELLS
# Registered rules (docs/design/m1-pofo-distance.md).
M1_RATE, M1_MIN_DMRS = 0.05, 20
M2_SHARE = 0.05
M3_NEAR_MAX, M3_FAR_MIN = 0.03, 0.10
ROWS = common.ROOT / "data" / "m1"


def studies(chrom: str) -> dict:
    """`{DMR start: number of earlier studies named in the table's Reference column}`."""
    import xml.etree.ElementTree as ET
    import zipfile

    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    z = zipfile.ZipFile(w2.DMRS)
    shared = ["".join(t.text or "" for t in si.iter(ns + "t"))
              for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(ns + "si")]
    out = {}
    for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter(ns + "row"):
        vals = []
        for c in row.findall(ns + "c"):
            v = c.find(ns + "v")
            vals.append("" if v is None else shared[int(v.text)] if c.get("t") == "s" else v.text)
        if len(vals) >= 6 and vals[0] == chrom:
            out[int(vals[1])] = len([name for name in vals[5].split(",") if name.strip()])
    return out


def loci(chrom: str) -> dict:
    """`{DMR start: locus id}`: listed DMRs chained while midpoints lie within LOCUS_GAP."""
    dmrs = sorted(((s + e) // 2, s) for s, e, _, _ in w2.known_dmrs(chrom))
    out, last, ident = {}, None, None
    for mid, start in dmrs:
        if last is None or mid - last > LOCUS_GAP:
            ident = f"{chrom}:{start}"
        out[start] = ident
        last = mid
    return out


def write_truth_vcf(chrom: str, pat: dict, out: Path) -> Path:
    """The phaser-input variants with `pat`'s paternal allele first, in one phase set."""
    with gzip.open(common.hetsnv_path(chrom), "rt") as source, open(out, "w") as target:
        for line in source:
            if line.startswith("##"):
                target.write(line)
                continue
            if line.startswith("#"):
                target.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
                target.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            p = pat.get(int(f[1]))
            f[8], f[9] = ("GT:PS", f"{p}|{1 - p}:1") if p is not None else ("GT", "0/1")
            target.write("\t".join(f) + "\n")
    return out


def pedigree_transmission(chrom: str, variants) -> list:
    """NA12878's paternal allele from her parents' genotypes where one parent is homozygous.

    The parents' genotypes come from the 1000 Genomes high-coverage panel's trio subset
    (`scripts/kg_trios.py`); the Platinum Pedigree truthset has no NA12891 or NA12892
    (amendment 1 of `docs/design/m1-pofo-distance.md`).
    """
    import pysam

    want = {v: j for j, v in enumerate(variants)}
    out: list = [None] * len(variants)
    path = common.ROOT / "data" / "kg_panel" / "trios" / f"{chrom}.vcf.gz"
    with pysam.TabixFile(str(path)) as tabix:
        names = tabix.header[-1].split("\t")[9:]
        father, mother = 9 + names.index("NA12891"), 9 + names.index("NA12892")
        for line in tabix.fetch(chrom):
            f = line.split("\t")
            j = want.get((int(f[1]), f[3], f[4]))
            if j is None:
                continue
            fg = f[father].split(":")[0].replace("|", "/")
            mg = f[mother].split(":")[0].replace("|", "/")
            if fg in ("0/0", "1/1"):
                out[j] = int(fg[0])
            elif mg in ("0/0", "1/1"):
                out[j] = 1 - int(mg[0])
    return out


def parental(chrom: str, d: Path) -> tuple:
    """`(truth VCF, {pos1: paternal allele}, note)` for the platform's genome."""
    if common.PLATFORM == "cal_v5":
        vcf, pat = w2.truth_vcf(chrom, d)
        return vcf, pat, "v5.0q oriented by trio transmission"
    sc = common._module("score_hg002.py")
    variants = sc.variant_table(common.hetsnv_path(chrom))
    if common.PLATFORM == "hg005_ont":
        truth = sc.parental_truth(common.truth_path(chrom), variants)
        pat = {v[0]: t for v, t in zip(variants, truth) if t is not None}
        note = "GIAB trio transmission (PATMAT)"
    elif common.PLATFORM == "hg001_v5":
        first = common.pedigree_truth(chrom, variants)
        trans = pedigree_transmission(chrom, variants)
        both = [(a, b) for a, b in zip(first, trans) if a is not None and b is not None]
        same = sum(a == b for a, b in both)
        flip = same < len(both) / 2
        pat = {v[0]: (t if not flip else 1 - t) for v, t in zip(variants, first) if t is not None}
        note = (f"Pedigree truthset, {same} of {len(both)} parent-informative sites agree "
                f"({'flipped' if flip else 'kept'})")
    else:
        raise SystemExit(f"M1 has no parental truth for {common.PLATFORM}")
    d.mkdir(parents=True, exist_ok=True)
    return write_truth_vcf(chrom, pat, d / "truth.vcf"), pat, note


def chromosome(chrom: str) -> tuple:
    """`(rows, text)`; a row is `(phaser, locus, dmr, recovered, pos1, wrong, distance, gap,
    studies)`, `gap` the DMR's methylation difference between haplotypes under that phaser's
    tagging and `studies` the number of earlier studies that reported the DMR."""
    import bisect

    d = w2.OUT / common.PLATFORM / f"{chrom}_dmrs"
    bam = w2.draw(chrom, w2.regions(chrom), d)
    truth, pat, note = parental(chrom, d)
    piles = {"truth": w2.tag_and_pileup("truth", truth, bam, chrom, d)}
    calls = {}
    for phaser, (cache, name) in PHASERS.items():
        vcf = common.chrom_dir(chrom) / "external" / name
        piles[phaser] = w2.tag_and_pileup(cache, vcf, bam, chrom, d)
        found = w2.blocks(vcf)
        by_ps: dict = {}
        for p, ps, first in found:
            by_ps.setdefault(ps, []).append((p, first))
        calls[phaser] = ([p for p, _, _ in found], found, by_ps)
    locus = loci(chrom)
    support = studies(chrom)
    rows, called, recovered = [], {p: 0 for p in PHASERS}, 0
    for start, end, _, parent in w2.known_dmrs(chrom):
        mid = (start + end) // 2
        (t1, c1), (t2, c2) = w2.dmr_methylation(piles["truth"], start, end)
        ok = (t1 is not None and t2 is not None and min(c1, c2) >= w2.MIN_CPGS
              and (t2 - t1 if parent == "Maternal" else t1 - t2) >= w2.MIN_DIFF)
        recovered += ok
        for phaser in PHASERS:
            (m1, n1), (m2, n2) = w2.dmr_methylation(piles[phaser], start, end)
            if m1 is None or m2 is None or min(n1, n2) < w2.MIN_CPGS or abs(m1 - m2) < w2.MIN_DIFF:
                continue
            called[phaser] += 1
            hp_parent = 1 if m1 > m2 else 2
            paternal_hp = hp_parent if parent == "Paternal" else 3 - hp_parent
            positions, found, by_ps = calls[phaser]
            k = bisect.bisect_left(positions, mid)
            near = [found[i] for i in (k - 1, k) if 0 <= i < len(found)]
            if not near:
                continue
            ps = min(near, key=lambda c: abs(c[0] - mid))[1]
            for p, first in by_ps[ps]:
                if p in pat:
                    assigned = first if paternal_hp == 1 else 1 - first
                    rows.append((phaser, locus[start], f"{chrom}:{start}", ok, p,
                                 assigned != pat[p], abs(p - mid), round(abs(m1 - m2), 4),
                                 support[start]))
    text = (f"  {chrom}: {note}; {len(pat)} truth-phased variants; {recovered} DMRs recovered "
            f"under truth tagging; called " + ", ".join(f"{p} {n}" for p, n in called.items()))
    print(text, flush=True)
    return rows, text


def nearest(rows: list, replicated: bool) -> dict:
    """Per phaser, each variant's row from its nearest called DMR of one class (W2's rule)."""
    best: dict = {p: {} for p in PHASERS}
    for row in sorted((r for r in rows if (r[8] >= 2) == replicated), key=lambda r: r[6]):
        best[row[0]].setdefault(row[4], row)
    return {p: list(v.values()) for p, v in best.items()}


def dmr_calls(rows: list) -> dict:
    """`{dmr: names the wrong parent}` over DMRs with a labelled variant within NEAR."""
    near: dict = {}
    for r in rows:
        if r[6] <= NEAR:
            near.setdefault(r[2], []).append(r[5])
    return {dmr: 2 * sum(w) > len(w) for dmr, w in near.items()}


def units(rows: list) -> Units:
    return Units.from_pairs((r[1], -r[6], r[5]) for r in rows)


def upper_p(k: int, n: int, beta: float) -> float:
    """P(Bin(n, beta) >= k): small when k wrong of n are too many for rate beta."""
    return 1.0 - binomial_cdf(k - 1, n, beta) if k > 0 else 1.0


def label(d: float) -> str:
    return "block" if math.isinf(d) else f"{d / 1000:g} kb"


def rate(rows: list, lo: float, hi: float) -> tuple:
    inside = [r for r in rows if lo <= r[6] < hi]
    return sum(r[5] for r in inside), len(inside)


def table(rows: list) -> None:
    u = units(rows)
    print("    distance    loci  wrong  share   variants  wrong variants")
    for d in GRID:
        n, k = u.at(-d)
        w, m = rate(rows, 0, d + 1)
        print(f"    {label(d):>9} {n:>6} {k:>6} {k / max(1, n):6.3f} {m:>10} "
              f"{w:>8} ({w / max(1, m):.2e})")


def evaluate(raw: list) -> dict:
    """Per phaser: the numbers the three predictions are judged on, printed as they are found."""
    out = {}
    for phaser in PHASERS:
        mine = [r for r in raw if r[0] == phaser]
        res = {}
        for replicated in (True, False):
            name = "replicated" if replicated else "single-study"
            rows = nearest(mine, replicated)[phaser]
            calls = dmr_calls(rows)
            wrong_dmrs = sum(calls.values())
            print(f"\n{phaser}, {name} DMRs: {len(calls)} called and judged, {wrong_dmrs} name the "
                  f"wrong parent; {len(rows)} labelled variants, {len({r[1] for r in rows})} loci")
            table(rows)
            bins = {lab: rate(rows, lo, hi) for lo, hi, lab in BINS}
            print("    by distance: " + "; ".join(f"{lab} {w}/{m} ({w / max(1, m):.4f})"
                                                for lab, (w, m) in bins.items()))
            res[name] = {"dmrs": len(calls), "wrong_dmrs": wrong_dmrs, "bins": bins}
        out[phaser] = res
    return out


def collect(chromosomes: list, workers: int) -> list:
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(chromosome, chromosomes))
    rows = [r for out, _ in results for r in out]
    ROWS.mkdir(parents=True, exist_ok=True)
    with gzip.open(ROWS / f"{common.PLATFORM}_rows.tsv.gz", "wt") as handle:
        handle.write("phaser\tlocus\tdmr\trecovered\tpos1\twrong\tdistance\tgap\tstudies\n")
        for r in rows:
            handle.write("\t".join(map(str, r)) + "\n")
    return rows


def verdicts(res: dict) -> list:
    """`[(rule, phaser, holds, text)]` for M1-1 to M1-3 on one genome."""
    out = []
    for phaser, r in res.items():
        rep, single = r["replicated"], r["single-study"]
        n, k = rep["dmrs"], rep["wrong_dmrs"]
        p = upper_p(k, n, M1_RATE)
        ok1 = n >= M1_MIN_DMRS and p >= LEVEL
        out.append(("M1-1", phaser, ok1, f"replicated DMRs naming the wrong parent {k} of {n}, "
                    f"p {p:.3g} against rate {M1_RATE} at level {LEVEL:.4f}, at least "
                    f"{M1_MIN_DMRS} DMRs needed"))
        share = single["wrong_dmrs"] / max(1, single["dmrs"])
        out.append(("M1-2", phaser, share >= M2_SHARE, f"single-study DMRs naming the wrong "
                    f"parent {single['wrong_dmrs']} of {single['dmrs']} ({share:.3f}), needs "
                    f"{M2_SHARE} or more"))
        (wn, mn), (wf, mf) = rep["bins"]["under 100 kb"], rep["bins"]["1 Mb or more"]
        near, far = wn / max(1, mn), wf / max(1, mf)
        ok3 = mn > 0 and mf > 0 and near <= M3_NEAR_MAX and far >= M3_FAR_MIN
        out.append(("M1-3", phaser, ok3, f"replicated-DMR labels wrong under 100 kb {wn}/{mn} "
                    f"({near:.4f}, needs at most {M3_NEAR_MAX}), at 1 Mb or more {wf}/{mf} "
                    f"({far:.4f}, needs at least {M3_FAR_MIN})"))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["dev", "test"])
    parser.add_argument("--chromosomes", nargs="+", default=list(common.CONFIRMATORY))
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.mode == "dev" and common.PLATFORM != "cal_v5":
        raise SystemExit("dev runs on cal_v5 only")
    if args.mode == "test" and common.PLATFORM not in TEST_GENOMES:
        raise SystemExit(f"test genomes are {TEST_GENOMES}")
    commit = subprocess.run(["git", "-C", str(common.ROOT), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    print(f"M1 {args.mode}: platform {common.PLATFORM}, commit {commit}, chromosomes "
          f"{' '.join(args.chromosomes)}; phasers {' '.join(PHASERS)} at 30x; DMR call: one "
          f"haplotype at least {w2.MIN_DIFF} more methylated over at least {w2.MIN_CPGS} CpGs "
          f"with coverage {w2.MIN_COVERAGE}+ per haplotype; replicated = 2+ studies; a DMR's own "
          f"call judged within {NEAR} bp; locus gap {LOCUS_GAP}; rules M1-1 rate {M1_RATE} "
          f"(min {M1_MIN_DMRS} DMRs, level {LEVEL:.4f}), M1-2 share {M2_SHARE}, M1-3 under 100 kb "
          f"at most {M3_NEAR_MAX} and 1 Mb or more at least {M3_FAR_MIN}", flush=True)
    raw = collect(args.chromosomes, args.workers)
    res = evaluate(raw)
    print(f"\n{'development (in sample)' if args.mode == 'dev' else 'registered rules'}, "
          f"{common.PLATFORM}:")
    for rule, phaser, ok, text in verdicts(res):
        print(f"  {rule} {phaser}: {'holds' if ok else 'FAILS'}; {text}")


if __name__ == "__main__":
    main()
