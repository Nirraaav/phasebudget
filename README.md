# PhaseBudget

**Which reads to keep, when to trust a phased genome, and what phase errors do
to a second omic layer.** Course project for DH607, Koita Centre for Digital
Health, IIT Bombay (Autumn 2026), by Nirav Bhattad (23B3307).

| Read this | |
|---|---|
| **Main report, 5 pages** | [`docs/presentation/summary.pdf`](docs/presentation/summary.pdf) |
| Appendix: primer on DNA and sequencing, all 12 tests, every failed idea, glossary (36 pages) | [`docs/presentation/report.pdf`](docs/presentation/report.pdf) |
| Paper, the full technical account | [`docs/submission/paper.pdf`](docs/submission/paper.pdf) |
| When each test was registered and scored | [`docs/design/REGISTRATIONS.md`](docs/design/REGISTRATIONS.md) and the `registrations` branch |
| Where each number comes from | [`docs/presentation/numbers.tsv`](docs/presentation/numbers.tsv); `python3 scripts/check_report_numbers.py` checks them |

Data: 48 public genomes (GIAB HG001, HG002, HG005; six Platinum Pedigree
relatives of HG001; 39 Human Pangenome genomes of three ancestries), PacBio
HiFi and Oxford Nanopore reads at 10 to 30-fold. **Registered** means the
rule was committed before the test data were scored; **development** means
the data had been seen.

## Findings

| Question | Finding | Evidence |
|---|---|---|
| Q1. Which reads should an exact phaser keep? | WhatsHap 2.8 ships a different read selector from its paper: a line-by-line port picks WhatsHap's reads in 1,500 of 1,500 simulated cases, the published rule in 178. At cap 15 the shipped rule keeps 0.933 to 0.963 of the best read weight (min-cost flow). | `benchmarks/results/runs/2026-12-01_whatshap_check.txt`; development |
| | Inside `whatshap phase` on HG002 Nanopore, the best read choice cuts wrong links by 42 per cent at cap 3 (5.20 to 3.03 per 10,000, p = 8.4e-28) but shortens block N50 from 658 to 442 kb. At the default cap of 15 it does not help: 0.31 (stock) against 0.35 (best) per 10,000, p = 0.21. | registered (Test 1) |
| Q2. When can a phased link be trusted? | One Learn-then-Test cutoff per GIAB region type held its error promise in 582 of 582 easy-region test cells across relatives, a newer basecaller and 39 genomes of three ancestries, trusting over 99.5 per cent of easy links. One genome-wide cutoff failed (18 of 18 cells). | registered (Tests 2 to 5) |
| | Segmental duplications need about 2,995 labelled 100 kb stretches per batch at beta = 1e-3 (proved); one genome has about 2,900. Pooling six genomes and trusting a link only when an assembly agrees held on three new people. | proved; registered (Tests 7, 12) |
| | Every one of 37 certificate tests that broke had test links outside the population its calibration labels came from (or a new sequencing batch). | post hoc; then registered (Test 11) |
| Q3. What do phase errors do to a second omic layer? | Nanopore reads carry 5mC as well as letters, so imprinted DMRs name each phased copy's parent. On HG002, DMRs reported by two or more earlier studies named the right parent 41 of 41 times; single-study DMRs were wrong 15 of 81 times. Labels from replicated DMRs were wrong for 0 to 1 per cent of variants within 100 kb and for a third beyond 1 Mb. | development (`2026-12-01_m1_dev.txt`) |
| | On two new people (HG001, HG005) the DMR result held: replicated DMRs named the wrong parent 1 of 45 and 0 of 42 times per phaser; single-study DMRs 19 to 21 per cent. The registered distance pattern did not: beyond 1 Mb the wrong share was 0.08 to 0.26 on HG001 and 0 on HG005, so M1 is **not supported** by its rule. | registered (M1), pushed here before the test data were read; `2026-12-01_m1_test_*.txt` |

Tests that failed by their own rules are in the record: see the appendix
report's "Ideas that did not work" and the paper's "Other directions tested".

## Install

```bash
git clone https://github.com/Nirraaav/phasebudget
cd phasebudget
python3 -m pip install -e ".[dev]"
make -C cpp            # optional: the native dynamic program, 30 to 100 times faster
python3 -m pytest
```

Python 3.10 or newer. The library core has no dependencies. Optional
extras: `ilp` (PuLP and numpy, for the integer-program solver; its tests
need a MILP solver such as CBC on the path), `whatshap` (WhatsHap 2.8, for
the live check of the selector port). Without `make -C cpp` everything runs
in pure Python and the native tests skip.

## Using the library

### Select reads exactly, then phase

```python
from phasebudget import CoverageDP, select_optimal, select_whatshap
from phasebudget.metrics import phasing_from_solution, summarize
from phasebudget.simulate import simulate_connected

data = simulate_connected(60, coverage=15.0, read_span=6, error_rate=0.05, seed=1)
data.matrix.max_coverage()             # too deep for the exact dynamic program

best = select_optimal(data.matrix, 5)  # min-cost flow: the heaviest selection with <= 5 reads per site
greedy = select_whatshap(data.matrix, 5)
greedy.objective / best.objective      # the shipped greedy's share of the optimum

subset = data.matrix.subset(best.selected)   # variant indices are kept
dp = CoverageDP(subset)
solution = dp.solve()                  # exact weighted minimum error correction
phasing = phasing_from_solution(subset, solution)
summarize(data.haplotype, phasing, data.positions)   # switch and flip errors, N50, ...
```

### Score each phased relation and choose a certified threshold

```python
from phasebudget.confidence import pair_support, score, learn_then_test_by_group

support = pair_support(data.matrix, phasing)     # reads agreeing and disagreeing with each relation
rows = []
for pair in support:
    called = phasing.alleles[pair.first] ^ phasing.alleles[pair.second]
    true = data.haplotype[pair.first] ^ data.haplotype[pair.second]
    unit = data.positions[pair.first] // 100_000
    rows.append(("easy", unit, score(pair), called != true))   # (group, unit, score, wrong)

learn_then_test_by_group(rows, beta=1e-3, delta=0.05)
# {'easy': None}: a toy instance has far fewer than the 2,995 units a promise at 1e-3 needs
```

On real data, `rows` come from calibration genomes with a truth set, one
group per GIAB stratum, and the returned thresholds are applied to new
genomes. `benchmarks/phase_confidence.py` scores every relation of any
phaser's VCF (only `GT` and `PS` are read) from a BAM:

```bash
PYTHONPATH=src:benchmarks python3 benchmarks/phase_confidence.py \
  --bam reads.bam --vcf phased.vcf.gz --reference GRCh38.fa --sample HG002 --out pairs.tsv
```

### What is in `src/phasebudget`

| Module | Contents |
|---|---|
| `fragments`, `_types` | the fragment matrix (reads as allele calls over global variant indices) and immutable result types |
| `exact` | exhaustive oracles for cost, constrained cost and margins; the reference every fast solver is checked against |
| `dp`, `_native`, `ilp`, `general` | the coverage-parameterised dynamic program (Python and C++), a 0-1 integer program, and the general bipartition model |
| `selection` | exact selection by min-cost flow, connectivity-aware selection, maximum-minimum coverage, and the published selectors (Fischer and Marschall as published, WhatsHap 2.8 as shipped) |
| `confidence` | Wilson scores, Learn then Test per group, the label floor, chain counts for within-gene calls |
| `adaptive`, `posterior`, `twolevel`, `hapchat`, `gapped`, `paired` | the adaptive reselection loop, sum-product margins, exact block orientation, HapCHAT-style read merging, the gapped coverage convention, paired selectors |
| `metrics`, `bootstrap`, `truth`, `simulate` | switch, flip and block metrics, the block bootstrap, truth handling, simulators |

`dp`, `ilp` and `exact` agree on the cost of every instance all three can
solve; `tests/` holds fixed examples and randomised differential tests
against the oracles. `CONTRIBUTING.md` states the correctness contract.

## Repository map

```text
src/phasebudget/     the library
tests/               fixed examples, differential tests against the oracles, pipeline checks
cpp/                 the native dynamic program
benchmarks/          one script per measurement; each prints its parameters and a table
benchmarks/results/  run outputs (runs/) behind every number in the paper
scripts/             data download with md5 checks, read subsampling, run drivers
docs/design/         problem statement, proofs, metric definitions, and every registration
docs/literature/     prior-art matrix with verification status, and the novelty gate
docs/presentation/   the main report (summary.pdf), the appendix report (report.pdf), numbers.tsv
docs/submission/     the paper (paper.tex, partA.tex, paper.pdf)
docs/followup/       the problem statement of the certificates, and the literature gate
PROPOSAL.md          the course proposal
```

## Reproducing the measurements

Data are not in the repository. `scripts/fetch_data.sh`,
`scripts/fetch_hg005.sh`, `scripts/fetch_platinum.sh` and
`scripts/fetch_pedigree_truth.sh` download the GIAB, Platinum Pedigree and
reference files and check them against the `scripts/*.md5` lists; HPRC and
Platinum Pedigree reads are streamed from their public buckets by
`benchmarks/genome_run.py` and `benchmarks/confidence_run.py`.
`scripts/reproduce_paper.sh` runs the read-selection measurements in order;
the certificate tests are run per registration, as each design note says.
`requirements-lock.txt` pins the environment the genome-wide runs used.
Each run file in `benchmarks/results/runs/` starts with a header describing
the run and its parameters; about 40 per cent also name the commit that
produced it. `docs/presentation/numbers.tsv` links the report's main numbers
to the run file and line they come from, and
`python3 scripts/check_report_numbers.py` checks that each one is still
there (78 of 80 point to a run file; the other 2 are sums or ratios of
numbers that do). `benchmarks/benchmark_whatshap_check.py` reruns the
1,500-case port check in a few minutes with `whatshap==2.8` installed. The large runs took one to four days
each on a 96-core server; one hifiasm assembly took up to 67 hours.

## What is not claimed

- Min-cost flow for interval selection and Learn then Test are not new. The
  contributions are their application to phasing, the measurement of the
  deployed selector, the label floor, the account of why pooled calibration
  failed, and the registered tests.
- The guarantee assumes independent 100 kb units. In the hard strata wrong
  units cluster (181 of 576 tests); merging units to 200 and 300 kb changed
  no decision (development).
- Each lower-depth subsample in the read-selection runs was redrawn with
  seeds 1 to 3 (`PHASEBUDGET_SEEDS`, `benchmarks/score_seeds.py`; results in
  `benchmarks/results/runs/2026-11-27_seeds_*.txt`). In all 21 new draws
  optimal selection made fewer errors than greedy at cap 3; at caps 10 and 15,
  3 of 42 comparisons reached p < 0.05, two of them favouring greedy.
- NA12877 and NA12878 are related to calibration genomes in some tests;
  HG005 is the unrelated test genome and has no indel truth. Truth sets have
  their own errors, and outside benchmark regions some counted errors may be
  the truth's.
- M1's distance prediction failed on two new people: how often a parent
  label far from its DMR is wrong depends on that genome's phase blocks.
  Only the DMR-level result (replicated DMRs name the right parent) is
  claimed.
- No claim depends on a negative claim about the literature
  (`docs/literature/02-novelty-gate.md`).

## History

The `main` branch is a snapshot of the project at submission; the
development history is in a private repository, because it holds copies of
third-party papers, the lab notebook and notes for the development machine.
The branch `registrations` holds the full history of the design notes, 125
commits from 10 September 2026, with the author's e-mail address and the
compute server's name and paths replaced, so each registered rule can be read
as it was first committed. `docs/design/REGISTRATIONS.md` explains how it was
cut and lists, for each test, when its rule and its scoring output were first
committed. Those times are the author's git record. M1's registration
(`docs/design/m1-pofo-distance.md`) was pushed to this public repository
before its test data were read.

## Citation and licence

MIT licence. To cite, use `CITATION.cff`, or:

> Nirav Bhattad. *Read selection and certified phase relations in long-read
> haplotype phasing: exact optimization, error control within genomic
> strata, and why calibration labels must match the test population.* DH607
> course project, IIT Bombay, 2026. https://github.com/Nirraaav/phasebudget
