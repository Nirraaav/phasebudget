# The real-data truth set

## Why a third truth

The GIAB v4.2.1 benchmark VCF for HG002 is unphased. Two phased versions sit
in its `SupplementaryFiles/`, and neither is clean for this project:
`StrandSeqANDTrio` was phased partly with WhatsHap, which favours
WhatsHap-like methods when used to score them, and `hifiasm_v11_phasetransfer`
is described by Wagner et al. 2022 as "not evaluated for accuracy". OQ-12
records the choice. The third option is phasing by transmission from the
parents' own benchmark calls, which uses no reads and no phasing tool.

## Phasing by transmission

The inputs are the v4.2.1 benchmark VCF and BED of the child, HG002, and of
the father, HG003, and mother, HG004.

A child site is used when the child's call is a biallelic SNV (one-base REF,
one one-base ALT) with genotype `0/1`. Call its two bases `r` and `a`.

A parent's genotype at the site is a multiset of two bases:

* the bases of the parent's call, when the parent's VCF has a call at the same
  position with the same REF; a base outside `{r, a}` makes the site
  **inconsistent**;
* `{r, r}`, when the parent has no call and the position lies inside the
  parent's benchmark BED, because inside the BED a missing call is a
  confident homozygous reference;
* **unknown** otherwise, and the site is skipped. A parent call with a
  different REF is also skipped, as a representation difference.

Let `F` and `M` be the father's and mother's multisets. The candidate phasings
are `(p, m)` in `{(r, a), (a, r)}` with `p` in `F` and `m` in `M`, where `p`
is the paternal base. One candidate: the site is **phased**, and the output
genotype is paternal|maternal as allele indices, `0|1` or `1|0`. Two
candidates, which happens only when both parents are heterozygous:
**ambiguous**. None: **inconsistent**, a Mendelian violation or a de novo call.

Every phased site is oriented against the parents, so any two phased sites are
comparable, whatever their distance. There are no phase blocks.

## Comparing a phased file against it

A site counts when it is phased by transmission, and the other file's call at
that position has the same REF and ALT, a `|` genotype that is `0|1` or `1|0`,
and a phase set that asserts paternal|maternal order: `PATMAT` in the hifiasm
file, and `1` in `StrandSeqANDTrio`, whose README states that order. The
discordance rate is the fraction of counted sites whose paternal allele
differs. Local phase sets in the hifiasm file are not parent-oriented and are
reported separately, not counted.

## What this truth can and cannot do

It phases only sites where at least one parent is homozygous, so it misses
every site where both parents are heterozygous. Its errors are the parents'
genotyping errors, which GIAB's Mendelian filtering already reduces. It is
independent of every read-based phaser, which is the reason to use it.
Adjacent-pair switch error against it has to be computed over the sites it
phases, skipping the rest, as `whatshap compare` does within a phase set.
