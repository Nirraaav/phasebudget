# M1: parent of origin from methylation, carried along phase blocks

Rules written 1 December 2026, after the development runs on HG002
(`2026-12-01_m1_dev_first.txt`, `2026-12-01_m1_dev_second.txt`,
`2026-12-01_m1_dev.txt`) and before any read of HG001 or HG005 over an
imprinted DMR was drawn. Both genomes were phased in earlier tests (Test 3
and Test 4), but their methylation and their parent-of-origin labels have
not been computed. This note was pushed to the public repository before the
test run started, so its time is on GitHub's public record.

## Claim

A Nanopore read carries both the variant letters and the 5mC marks of the
molecule it came from. At an imprinted DMR one parent's copy is methylated,
so per-haplotype methylation names the parent of each haplotype, and the
phase carries that name to every variant of the block. This gives a
parent-of-origin genome from one sequencing run, the genome and the
methylome together. Two things can make a variant's label wrong: the DMR may
not be imprinted the listed way in this person, and the phase between the
DMR and the variant may be wrong. Development on HG002 separated the two.

## Data and computation

`benchmarks/m1_pofo_distance.py`, `test` mode, run once per genome:

- HG001 (NA12878), `PHASEBUDGET_PLATFORM=hg001_v5`: ONT R10.4.1, sup v5.0.0,
  both giab_2025.01 flowcells (PAW79146, PAW81754). Parental truth: the
  Platinum Pedigree truthset, oriented per chromosome by the genotypes of
  NA12891 (father) and NA12892 (mother) in the same file.
- HG005, `PHASEBUDGET_PLATFORM=hg005_ont`: ONT R10.4.1, sup, both giab_2025.01
  flowcells (PAW87816, PAW88001). Parental truth: GIAB's trio transmission
  truth (`PATMAT` phase set).

Phases are the stored `whatshap phase` and LongPhase outputs at 30x of those
tests. Chromosomes 1 to 22 without 20 (neither test genome has chromosome 20
runs). DMRs: eLife 2022;11:e77898, supplementary file 1 (383 DMRs, md5
`fe1c6e3e2fda4ebf0f2af84851892513`). A DMR is *replicated* when the table's
Reference column names two or more earlier studies (68 DMRs) and
*single-study* otherwise (315). The call rule, the assignment to the nearest
called DMR of the same class, and the label are those of the script's
docstring, unchanged from development. A called DMR *names the wrong parent*
when more than half of its labelled variants within 5 kb of its middle are
wrong. Cells: 2 genomes x 2 phasers; level 0.05/4.

## Development numbers (HG002, in sample)

The first development run (`_first`) tried a per-locus certificate: the
largest distance from a called DMR within which at most a share beta of
imprinted loci hold any wrong label, chosen by learn-then-test. It certified
nothing at beta 0.05 or 0.10, for either phaser, at any distance down to
1 kb: 20 to 23 per cent of loci held a wrong label within 1 kb. The second
run (`_second`) added stricter methylation call rules (gap 0.3 to 0.6) and
still certified nothing; at gap 0.6, 4 of 50 called DMRs still named the
wrong parent. Every DMR that named the wrong parent was a single-study DMR.

The third run (`2026-12-01_m1_dev.txt`, commit `a1a3654`) applies the rules
below to HG002:

| | WhatsHap | LongPhase |
|---|---|---|
| replicated DMRs called and judged; naming the wrong parent | 41; 0 | 41; 0 |
| single-study DMRs called and judged; naming the wrong parent | 81; 15 (0.185) | 80; 15 (0.188) |
| replicated-DMR labels wrong, under 100 kb | 86 of 8,400 (0.0102) | 0 of 7,857 |
| 100 kb to 1 Mb | 1,237 of 40,220 (0.0308) | 1,305 of 37,434 (0.0349) |
| 1 Mb or more | 13,616 of 41,867 (0.325) | 13,035 of 39,228 (0.332) |
| single-study-DMR labels wrong, under 100 kb | 3,897 of 15,253 (0.256) | 3,214 of 13,732 (0.234) |

The class split was chosen after seeing these HG002 numbers; the test
genomes decide whether it holds elsewhere.

The per-locus certificate is not pursued: about 32 loci hold a replicated
DMR, and a locus holds tens of thousands of labelled variants, so one
isolated wrong site fails the whole locus.

## Decision rules (test genomes)

- **M1-1.** In every cell, replicated DMRs rarely name the wrong parent: at
  least 20 replicated DMRs are called and judged, and the binomial tail
  P(Bin(n, 0.05) >= k) of k wrong among n is at least 0.05/4.
- **M1-2.** In every cell, single-study DMRs name the wrong parent in at least
  5 per cent of those called and judged.
- **M1-3.** In every cell, labels from replicated DMRs are wrong for at most
  3 per cent of variants under 100 kb from the DMR, and for at least 10 per
  cent of variants 1 Mb or more away.

M1 is supported when all three hold in all four cells. The full tables by
distance are reported and decide nothing.

## Known limits

- Labels on variants in one block are not independent: one switch error
  flips every label beyond it. M1-3 is a statement about shares of variants,
  not a certificate with a confidence level.
- "Names the wrong parent" for a DMR can mean that the DMR is not imprinted,
  or not imprinted the listed way, in this person; M1 does not tell which.
- HG001's parental truth is the Pedigree phase oriented by its G1 parents;
  sites where neither parent is homozygous do not orient it.

## Amendment 1 (1 December 2026, 15:27)

The HG001 test run stopped before scoring anything: the Platinum Pedigree
truthset does not contain NA12891 or NA12892, so the orientation stated
above could not be computed (`ValueError: 'NA12891' is not in list`). HG001's
Pedigree phase is instead oriented by NA12891's and NA12892's genotypes in the
1000 Genomes high-coverage phased panel (Byrska-Bishop et al. 2022), using
the trio subset `data/kg_panel/trios/<chrom>.vcf.gz` built for W1
(`scripts/kg_trios.py`). Nothing else changes. This amendment was written
after the HG005 run finished and before its output or any HG001
parent-of-origin label was read, and it was pushed to the public repository
before the HG001 run restarted.

Two operational changes, which do not change what is computed: the DMR reads
were drawn one region at a time by `benchmarks/m1_draw.py`, because the
single stream per chromosome of `w2_pofo.draw` kept failing on S3 for these
flowcells, and each genome's run was retried until it exited cleanly.

## Result (1 December 2026, `2026-12-01_m1_test_hg001_v5.txt`, `2026-12-01_m1_test_hg005_ont.txt`)

M1-1 and M1-2 hold in all four cells; M1-3 fails in three of four. By its
rule M1 is **not supported**.

| | HG001 WhatsHap | HG001 LongPhase | HG005 WhatsHap | HG005 LongPhase |
|---|---|---|---|---|
| M1-1: replicated DMRs naming the wrong parent | 1 of 45, holds | 1 of 45, holds | 0 of 42, holds | 0 of 42, holds |
| M1-2: single-study DMRs naming the wrong parent | 11 of 58 (0.190), holds | 11 of 58 (0.190), holds | 10 of 49 (0.204), holds | 10 of 48 (0.208), holds |
| M1-3: replicated-DMR labels wrong under 100 kb | 152 of 6,889 (0.022) | 109 of 6,573 (0.017) | 0 of 4,180 | 134 of 4,167 (0.032) |
| at 1 Mb or more | 2,658 of 35,117 (0.076) | 8,846 of 33,834 (0.262) | 0 of 13,812 | 0 of 13,764 |
| M1-3 verdict | fails (far) | holds | fails (far) | fails (near and far) |

What replicated: a DMR's own call. Across the three genomes, replicated DMRs
named the wrong parent in 1 of 128 calls for each phaser (0 of 41, 1 of 45, 0 of
42), and single-study DMRs in 36 of 188 for WhatsHap (15 of 81, 11 of 58, 10
of 49). The evidence column of the DMR table separates reliable from
unreliable parent calls on genomes it was not chosen on.

What did not replicate: the distance pattern. Near a replicated DMR the
labels stayed mostly right (0 to 3.2 per cent wrong under 100 kb, against
the registered 3 per cent; HG005 LongPhase missed it by 0.2 points), but
the far error was 0.33 on HG002, 0.08 and 0.26 on HG001, and 0 on HG005.
How often a label far from the DMR is wrong depends on the switch errors in
that genome's particular blocks, so no fixed distance rule transfers. A
post hoc reading, not tested: HG005's replicated-DMR blocks hold no switch
error at all at 30x, and HG001's WhatsHap and LongPhase blocks differ by a
factor of 3.5 at 1 Mb.

Runs: HG005 at commit `b27f17d`, HG001 at `03826c3` (amendment 1). Failed
attempts are kept as `*_attempt*.txt`; none reached a scoring line.
