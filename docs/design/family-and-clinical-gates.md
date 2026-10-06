# First gates of Y1 and Y2

Written on 7 October 2026, before either gate was run. The directions are in
`docs/followup/directions-2026-10.md`. Each gate can stop its direction.
Neither uses a Platinum Pedigree member other than NA12878, so neither touches
the registered test genomes of X6.

## Y1: are transmission labels clean enough to calibrate on?

**Setting.** Y1 would calibrate the per-relation threshold on relations that
transmission phases in a family, instead of on a benchmark truth. Browning
and Browning 2022 (AJHG 109:1016-1025, `abstract`) show that genotype error
makes trio-based phase errors look 2.4 times more frequent than they are in
UK Biobank. A label error rate near the target `beta` would make calibration
meaningless, so the label error rate is measured first.

**Labels.** `phasebudget.truth.phase_by_transmission` on HG002 (child), HG003
(father) and HG004 (mother):
- child calls: GIAB v5.0q HG002, biallelic heterozygous SNVs inside the
  v5.0q BED;
- parent calls: GIAB v4.2.1 HG003 and HG004, with their benchmark BEDs (a
  parent site outside its BED is not used);
- the 21 confirmatory autosomes.

Both inputs are curated truths, so genotype error is far below a variant
caller's. The measured rate is therefore a lower bound on what labels from
called genotypes would carry.

**Measure.** Among consecutive labelled sites (consecutive in the list of
labelled sites), the relation (same or opposite parent) from the labels is
compared with the relation from v5.0q's phased genotypes, where v5.0q phases
both in one phase set. Reported: labelled relations, disagreements, rate with
a Clopper-Pearson 95 per cent interval, the share of v5.0q heterozygous SNVs
labelled, and both per stratum (`benchmarks/stratified_gate.py`'s strata).

**Rule.** Y1 continues if the disagreement rate's upper 95 per cent bound is
at most 1e-4 overall and in the easy stratum. Otherwise the labels cannot
support a `beta` of 1e-3, and Y1 stops.

**Known limit.** v5.0q is built from the Q100 assembly, whose haplotypes were
assigned to parents with parental data. Agreement between the two is then
partly by construction; disagreements are still errors of one of them.

## Y2: does the certified relation reach clinical genes?

**Genes.** Symbols in ClinVar's `gene_specific_summary.txt` dated 4 October
2026 (md5 `9761c2d9b82a96d8601b6129d607b312`, as published beside it) with
at least 10 alleles reported pathogenic or likely pathogenic, matched by
`gene_name` to protein-coding `gene` records of GENCODE v50 basic. 3,893
symbols pass the ClinVar filter before matching.

**Relations.** As in `docs/design/chain-relations.md`: pairs of truth-phased
heterozygous SNVs in one block and one listed gene. A link is trusted when
its score reaches its stratum's threshold from
`learn_then_test_by_group` on the registered HG002 ONT sup calibration rows
(as in `stratified_gate.py --cross`); a link in a stratum with no certified
threshold is untrusted. A relation is trusted when all its links are.

**Data.** 30x, `whatshap phase` and LongPhase, HG002 ONT hac (v5.0q) and
HG001 ONT sup (Platinum 2017, as in track D), `beta` 1e-3. Data seen before.

**Measure.** The share of relations trusted, wrong trusted relations and their
rate, the mean bound `beta * m`, and the 20 genes with the lowest trusted
share among genes with at least 100 relations.

**Rule.** Y2 continues if, on HG002 hac for both phasers, at least half of
the relations in listed genes are trusted and the wrong trusted rate is at
most the mean bound. Otherwise the certified relation does not reach enough
of the clinical population to carry a paper.
