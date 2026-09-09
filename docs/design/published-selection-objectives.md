# Published read-selection objectives

The three selectors in `phasebudget.selection` do not solve the same
optimization problem. This note fixes the comparison before any benchmark is
interpreted.

## Fischer and Marschall 2016

Fischer and Marschall's [preprint](https://doi.org/10.1101/046771) first
removes reads that call fewer than two heterozygous variants. It then builds
disjoint slices. For a read `r`, let `V(r)` be its called variants, `H(r)` its
uncalled positions strictly inside its span, and `V(S)` the variants covered
by the reads already chosen for the current slice. The priority key, in
descending lexicographic order, is

```text
( |V(r) \ V(S)| - |H(r)|, |V(r)| - |H(r)|, min_{v in V(r)} quality(r, v) ).
```

The first phase admits a feasible read only when it covers a variant new to
the current slice. The optional second phase uses union-find components induced
by the first phase and adds feasible remaining reads that join two components.
The stated goals are broad coverage, connectivity, independent connections,
many variants per read, and high read quality. They are not an additive
per-read objective.

Algorithm 1 says slices are disjoint and its prose says reads move from the
undecided set when selected or discarded. Its bridging pseudocode adds bridge
reads but omits the corresponding removal from the undecided set. The
implementation removes those reads after bridging. Otherwise a later slice
can select a bridge read again, contradicting the stated disjointness and the
coverage cap.

`select_fischer_marschall` implements this procedure. Its `objective` field is
still the caller-supplied additive score because `SelectionResult` needs a
common reporting field. That field is a cross-objective measurement, not an
optimality certificate for this selector. `distinct_variants_covered` and
`component_count` report two outcomes that the procedure is designed to
affect.

## Mäkinen, Staneva, Tomescu, and Valenzuela 2015

Mäkinen et al.'s [paper](https://arxiv.org/abs/1508.07820) solves a different
interval problem. Given a cap `c`, choose a feasible read set `S` that
maximizes

```text
min_j coverage_S(j), subject to max_j coverage_S(j) <= c.
```

For a candidate floor `t`, their Theorem 1 reduces feasibility to a flow
network. Interior backbone arcs have capacity `c - t`, the two end arcs have
capacity `c`, and every read supplies a unit-capacity interval arc. A flow of
value `c` exists exactly when a selection has maximum coverage at most `c` and
minimum coverage at least `t`. Binary search over `t` gives the optimum floor.

`select_max_min_coverage` uses that reduction. It can use the additive score
only to break ties after it has fixed the best floor. The default excludes
reads that are not phase informative, matching the project's wMEC contract.
Passing `informative_only=False` implements the interval problem as stated in
the paper, including one-variant intervals.

## Comparison rule

`select_optimal` maximizes additive weight, `select_max_min_coverage` maximizes
the coverage floor, and `select_fischer_marschall` is a heuristic for coverage
and connectivity. A ratio to the additive optimum is meaningful only for the
first objective. The selection benchmark therefore prints additive weight,
minimum coverage, covered variants, component count, read count, and runtime
for every selector.
