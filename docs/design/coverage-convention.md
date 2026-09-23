# The coverage convention

A read that calls alleles at variants 3 and 7 and nothing in between occupies
five variants or two, depending on what "occupies" means. Every coverage
number in this repository, every feasibility check, and the tractability of
the selection problem depend on which of the two is meant. This page fixes it
and gives the reason.

## 1. The two conventions

Let read `r` call alleles at the set `C_r` of variants, and let its span be
`[l_r, u_r]` with `l_r = min C_r` and `u_r = max C_r`.

**Span convention.** Read `r` consumes coverage at every variant in
`[l_r, u_r]`, holes included. Per-variant coverage is

```text
cov_span(j) = |{ r selected : l_r <= j <= u_r }|.
```

**Called convention.** Read `r` consumes coverage only where it calls an
allele. Per-variant coverage is

```text
cov_called(j) = |{ r selected : j in C_r }|.
```

The span convention is the contract. `FragmentMatrix.coverage`,
`FragmentMatrix.active`, `select_optimal`, and every benchmark in this
repository use it. `phasebudget.gapped` implements the called convention for
the theory and for the measurement in section 6, and no part of the pipeline
calls it.

## 2. Why the span convention

### It bounds the quantity the solver pays for

`CoverageDP` keeps one state per labelled bipartition of the fragments active
at a variant, where active means the span contains the variant. A read with an
internal hole is still active across the hole: it still ties the variants on
either side into one phase block, and the dynamic program still carries its
side in the state. The table at variant `j` therefore has `2^(cov_span(j)+1)`
entries, not `2^(cov_called(j)+1)`.

A cap on `cov_called` bounds a quantity the solver does not pay for. Take one
read per unit of an instance with span `[0, m)` and calls only at `0` and
`m-1`. Under the called convention `k` such reads give every interior variant
coverage zero, so any cap admits all of them, and the dynamic program then
holds `2^(k+1)` states at every interior variant. The called convention is not
merely harder to solve, it constrains the wrong thing.

This is the decisive argument and it is checkable here rather than in a paper:
`CoverageDP` raises `CoverageLimitExceeded` off `matrix.max_coverage()`, which
is span coverage.

### It keeps the selection problem in P

Under the span convention the constraint matrix has consecutive ones in every
column, so it is an interval matrix, so it is totally unimodular, so the
linear relaxation is integral and a min-cost flow solves the problem.
`docs/design/selection-integrality.md` writes the flow out. Sections 4 and 5
below show that all of that fails under the called convention.

### It agrees with the accounting in the WhatsHap paper

Patterson et al. 2015 define `F(j)` as the fragments covering column `j` and
store `2^(|F(j)|-1)` entries for it. A fragment with an internal hole covers
the column, so `|F(j)|` is span coverage. The quotation is in
`docs/literature/01-prior-art-matrix.md` section B. This is a consistency
note, not the reason: the reason is the previous two subsections, which hold
whatever any other tool does.

## 3. The two conventions are ordered

`cov_called(j) <= cov_span(j)` at every variant and for every selection,
because `C_r` is a subset of `[l_r, u_r]`. So a selection feasible under the
span convention is feasible under the called convention, and

```text
OPT_span(c) <= OPT_called(c)
```

for every cap `c` and every non-negative additive score. The span convention
is the conservative one. It never admits a selection the dynamic program
cannot afford, and it does refuse selections a called-convention solver would
accept. Section 6 measures how much weight that refusal costs.

## 4. The called convention breaks integrality

Three reads over three variants, cap `c = 1`, unit weights:

```text
read 0:  1 1 -
read 1:  1 - 1
read 2:  - 1 1
```

Read 1 has a hole at variant 1. Under the called convention the constraints
are `x0 + x1 <= 1` at variant 0, `x0 + x2 <= 1` at variant 1, and
`x1 + x2 <= 1` at variant 2. Any two reads collide, so the integer optimum is
1. The point `x = (1/2, 1/2, 1/2)` satisfies all three constraints and scores
3/2.

The linear relaxation is therefore strictly above the integer optimum, the
constraint matrix is not totally unimodular, and no flow argument of the kind
in `docs/design/selection-integrality.md` is available.
`tests/test_gapped.py` solves both programs with PuLP and checks the two
values.

This instance is the triangle. It is the smallest case of the general
reduction below, and it is a hole in read 1 that creates it: under the span
convention read 1 covers variant 1, all three reads are then active there, and
the cap already forbids any two of them.

## 5. The called convention is NP-hard

**Claim.** Deciding whether a selection of total weight at least `W` exists
under the called convention, given a cap `c`, is NP-hard.

**Reduction.** Let `G = (V, E)` be a graph with no isolated vertex, an
instance of maximum independent set. Index the edges `0, ..., |E|-1`. Build
one variant per edge and one read per vertex: read `v` calls allele `0` at
every variant whose edge is incident to `v`, with weight 1, and has holes
everywhere else inside its span. Set `c = 1` and `W = k`.

Every variant `j` is an edge `{u, v}`, and the reads calling `j` are exactly
`u` and `v`. The constraint at `j` is `x_u + x_v <= 1`. A selection is
feasible exactly when the chosen vertices are pairwise non-adjacent, and its
weight is the number of them. So `G` has an independent set of size `k`
exactly when the selection instance has a feasible selection of weight `k`.
The construction is linear in `|V| + |E|`, and maximum independent set is
NP-hard (Karp 1972).

`phasebudget.gapped.independent_set_instance` builds the reduction and
`tests/test_gapped.py` checks the equivalence against a brute-force maximum
independent set on every graph up to five vertices, both directions: optimal
weight equals independence number, and every feasible selection is an
independent set.

**How many holes this needs.** A read in the reduction calls `deg(v)` variants
and its called positions form up to `deg(v)` runs. Maximum independent set is
NP-hard on cubic graphs (Garey, Johnson and Stockmeyer 1976, status
`recalled`), so the reduction already bites when every read is a union of at
most three runs of called alleles. The isolated-vertex exclusion is free:
isolated vertices join every maximum independent set and can be deleted first.

## 6. What is open, and what is merely unimplemented

**Open: one hole.** The reduction above needs two holes in a read, that is,
three runs. A read with a single hole is a union of two intervals, and the
selection problem with `c = 1` is then maximum independent set in a 2-union
graph. The scheduling literature on split intervals is where the answer is, if
there is one: Bar-Yehuda, Halldórsson, Naor, Shachnai and Shapira on
scheduling split intervals is the row to check, and it is `recalled`, so
nothing here may cite it yet. Until it is read, the one-hole case is open in
this repository, and it is the boundary worth owning: the hole-free case is in
P by section 2, three runs is NP-hard by section 5, and two runs is unknown.

**Unimplemented, not open: recognizing the easy instances.** Total
unimodularity of a given 0-1 matrix is decidable in polynomial time by
Seymour's decomposition theorem (status `recalled`), and the special case
where the called-incidence matrix has the consecutive-ones property under some
permutation of the variants is decidable in linear time by PQ-trees (Booth and
Lueker 1976, status `recalled`). In that special case the permutation
relabels the instance into a span instance and `select_optimal` answers it
exactly. Neither recognizer is implemented here and neither needs to be for
any deliverable. Note the direction of the implication: consecutive ones gives
total unimodularity gives integrality, and none of the three reverses, so a
matrix failing the consecutive-ones test may still have an integral
relaxation.

**Measurable now.** By section 3 the span convention leaves
`OPT_called(c) - OPT_span(c)` of weight on the table. That difference is
computable at benchmark scale by solving the called-convention program as a
0-1 program, and it is the honest cost of the convention this project chose.
It has not been measured.

## 7. The rule this leaves

1. Coverage means span coverage. `FragmentMatrix.coverage` is the definition.
2. A hole carries weight zero, constrains no allele, and still consumes
   coverage. The three are independent statements and all three hold.
3. The called convention lives in `phasebudget.gapped`. It exists to support
   sections 4 to 6 and is not part of any pipeline. A benchmark using it says
   so in its header.
