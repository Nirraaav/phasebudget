# Where the margin signal is measured

## The confound

The adaptive loop of `phasebudget.adaptive` computes margins on the subset that
selection just chose. That subset is the thing selection changed, so a small
margin has two possible causes and the loop cannot tell them apart:

1. the phase relation at that boundary is genuinely uncertain given the data,
   which is the signal the method wants; or
2. the selected subset happens to be thin at that boundary, so the objective is
   nearly indifferent there whatever the full read set says.

Under cause 2 the loop is a coverage-repair procedure with a margin-shaped
interface. It would still raise accuracy, and the accuracy gain reported in
`WORKLOG.md` would still be real, but the stated mechanism would be wrong. This
is OQ-10.

## The two sources

`adaptive_selection` takes `margin_source`:

- `"subset"` computes margins on the selected reads. This is the deployable
  source and the only one whose cost the loop can afford, because the whole
  reason for selection is that the dynamic program is exponential in active
  coverage.
- `"full"` computes margins once on the entire fragment matrix and reuses them
  in every round. This is an oracle. It is available only when the full matrix
  is under the state limit, which restricts it to instances small enough that
  selection was not needed in the first place.

Boundary indices mean the same thing under both sources because
`FragmentMatrix.subset` keeps `n_variants`, which is correctness contract 1.
Without that a full-matrix margin could not be compared with a subset margin at
all.

`Margin.spanned` does differ between the sources, and the difference is the
confound made concrete: a boundary spanned in the full matrix and unspanned in
the subset has a structural zero margin under `"subset"` and a real margin
under `"full"`. `fragile_boundaries` drops unspanned boundaries, so such a
boundary is invisible to the subset loop and visible to the full one.

## What the full-margin loop does differently

A full-matrix margin does not depend on the selection, so it does not change
between rounds. The fragile set is therefore constant, the same reads are
boosted every round, and their weights grow geometrically until the selection
stops moving, at which point the loop stops on its repeat check. The full
source is a one-shot reweighting with a fixed target, not an iterative one.
That is a consequence of the definition and it is reported rather than fixed:
an oracle that had to be re-measured per round would be a different oracle.

## What settles OQ-10

Three measurements, in `benchmarks/benchmark_margin_confound.py`:

1. **Agreement.** Rank correlation between subset margins and full margins at
   the same boundary. If subset margins are a noisy copy of full margins, the
   confound is benign whatever else is true.
2. **Informativeness.** The rank-sum probability that a boundary carrying a
   switch error has a smaller margin than one that does not, computed for both
   sources against the same switch positions. This is the statistic of
   `benchmark_objective_truth.py`, applied to two signals on one instance.
3. **Accuracy.** Switch error of the adaptive loop under each source, against
   static selection on the same instances. If `"full"` beats `"subset"`, the
   subset margin is a degraded signal and the loop is leaving accuracy behind.
   If they tie, the subset margin carries what the loop needs. If `"subset"`
   beats `"full"`, the gain is not coming from the fragility signal as stated,
   and cause 2 above is the live explanation.

Outcome 3 is the one that would force a rewrite of the component-3 claim, so it
is stated here before the measurement rather than after.
