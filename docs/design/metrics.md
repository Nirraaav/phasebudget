# Metric definitions

Switch error, flip error, and the N50 family are all reported under more than
one convention in the phasing literature. This is the one used here.

## Comparability

Phase is only comparable inside a block. `phasebudget.metrics` compares
adjacent phased variants within a block and nothing else. A block of one
variant contributes nothing, and neither does a variant no selected read
covers.

## Switch error

For consecutive phased variants `p` and `q` in a block, the predicted relation
is `alleles[p] XOR alleles[q]` and the true relation is `truth[p] XOR truth[q]`.
A switch is a disagreement, and it is recorded at `q`. The switch error rate is
the number of switches divided by the number of comparable adjacent pairs.

A block phased entirely opposite to the truth has no switch errors. That is the
point of measuring relations rather than alleles: which haplotype is called
first is not part of the answer.

## Flip error

Two switches at consecutive comparable pairs put one variant on the wrong
haplotype and put the phase back afterwards. Reporting that as two switch
errors overstates the damage, so it is reported once, as a flip. Pairing is
greedy from the start of each block and non-overlapping, so a run of three
consecutive switches yields one flip and one leftover switch rather than two
overlapping flips. `switch_errors_excluding_flips` reports the switches that no
flip consumed.

## Phased fraction

The fraction of variants that lie in a block of at least two phased variants. A
variant alone in its block carries an allele but no phase information.
Counting it would let a method raise its phased fraction by emitting singleton
blocks.

## N50, AN50, QAN50

`block_n50` is the N50 of block spans: the largest `L` such that blocks of
length at least `L` cover half the total phased length. Lengths are variant
counts unless variant positions in base pairs are supplied.

`an50` scales each block's span by the fraction of the variants inside that
span which the block actually phases, so a block that skips half the variants
between its endpoints is credited with half its span.

`qan50` is `an50` computed after every block has been cut at each of its switch
errors. It is the number that stops a method from buying N50 by extending
blocks through regions it cannot phase: a long block with a switch in the
middle scores as two short ones.

## What is deliberately absent

There is no composite accuracy-completeness score. A method that phases half
the variants perfectly and a method that phases all of them with a few switches
are different answers to different questions, and averaging them into one
number decides in advance which one the reader wanted.
