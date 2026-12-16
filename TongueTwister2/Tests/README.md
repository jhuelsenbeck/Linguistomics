# Tests

Tests for the TKF91 likelihood, the trees and the MCMC moves. Run them
from the `TongueTwister2` folder with

    make test

This builds `Tests/tt2tests` and runs seventeen tests. Each prints `PASS` or
`FAIL`, and `make` stops at the first failure. Once the program is built,
the tests take about three minutes; the test of the topology move and the
test of the gamma shape parameter take most of that.

After a header file changes, run `make clean` first. The Makefile does not
list every header a source file uses.

## How a tree is held

A tree is rooted at one of its tips (see `Tree.hpp`). The root node is
that tip: an observed sequence with one descendant. No branch is divided
by the root. The full tree is rooted at the outgroup, the first taxon. The
tree of a word that lacks taxa is rooted at the first taxon the word has.
The two descendants of an interior node are in a standard order: first
the one with the taxon that comes first in the list of taxa below it.

## The three-taxon case

Three taxa, A joined to the pair (B,C), four states, Jukes-Cantor
substitution, insertion rate 0.6 and deletion rate 1.1. The branch lengths
are 0.45 to A, 0.35 to B and 0.2 to C. The sequences are `0 1` for A, `1`
for B and `2 1` for C. They have 101 column-ordered alignments, which is
few enough to list.

## The four-taxon case

Four taxa on the tree `((A,B),(C,D))`, with the same model and rates.
There are 14 words, each with one alignment. Two words have all four
taxa, six lack one taxon and six lack two, so the words use eleven
different trees, rooted at A, B or C.

## The five-taxon case

Five taxa on the tree `((A,B),(C,(D,E)))`, with the same model and rates.
There are four words, three of which lack taxa. The words are few and
short, so that the data leave several of the 15 topologies with some
probability. This case is for the test of the topology move, which needs
no reference values.

## The files

| File | Contents |
|---|---|
| `toy3.json` | The 101 alignments of the three-taxon case, one per word, with the branch lengths and rates |
| `toy3_reference.txt` | The log probability of each of those alignments |
| `toy4.json` | The 14 words of the four-taxon case, with the branch lengths and rates |
| `toy4_reference.txt` | For each of those words: its taxa, the tip its tree is rooted at, its alignment and the log probability |
| `toy3_gamma_reference.txt` | As `toy3_reference.txt`, with gamma-distributed substitution rates (shape 0.5, four categories). Its first lines give the shape, the number of categories and the rates of the categories |
| `toy4_gamma_reference.txt` | As `toy4_reference.txt`, with the same gamma-distributed rates |
| `toy5.json` | The four words of the five-taxon case, with the branch lengths and rates |
| `branch_factors_reference.txt` | B, E, H and N of equation (1) for a grid of rates and branch lengths, computed with 300 digits |
| `tiprobs_reference.txt` | Transition probabilities of two time-reversible rate matrices (6 and 12 states) for branch lengths from 1e-9 to 50, computed with 80 digits |
| `tkf91_reference.py` | The independent Python version that writes the nine files above |
| `tests.cpp` | The test program |

## The tests

| Test | What it checks |
|---|---|
| `branchfactors` | `TKF91BranchFactors.hpp` gives B, E, H and N to a relative error of 1e-12, also on very short branches and when the insertion rate is very close to the deletion rate |
| `likelihood` | `LikelihoodCalculator` gives the reference value for each of the 101 alignments, to 1e-8 |
| `subtrees` | In the four-taxon case, the tree of each word is rooted at the first taxon of the word, has its descendants in the standard order, and has the distances between taxa of the full tree, also after 2000 changes of a branch length that are kept or restored; the likelihood of each word is the reference value, to 1e-8 |
| `topology` | The topology move (LOCAL), in the five-taxon case. With the prior alone as the target, the 15 topologies are equally frequent and the tree length has the mean and variance of the prior. The move used in place of a draw from the prior also visits the topologies equally often and changes no branch length. With the data, and with the alignments held fixed, the posterior probabilities of the topologies and the posterior mean tree length agree with importance sampling from the prior. During the runs, the trees of the words agree with the full tree, and the likelihood carried along by the chain agrees with the likelihood computed from nothing |
| `alignment` | The alignment move, with the tree and the rates fixed, visits the alignments with the frequencies the likelihood gives, at two values of its tuning parameter, and its acceptance rate changes with that parameter |
| `branchprior` | A branch-length draw from the prior returns the log proposal ratio that cancels the log prior ratio |
| `indelrates` | The indel-rate window move and the draw from the prior give the exact means and variances of the prior |
| `likelihood`, `subtrees`, `alignment` with the gamma reference files | The same three tests with gamma-distributed substitution rates. The test program reads the shape and the number of categories from the reference file and makes the model with them |
| `gammashape` | The rates of the categories are those of the Python version, and they have mean one over the range of the shape parameter. The move on the shape parameter and the draw from the prior, with the prior alone as the target, give the mean, the variance and one quantile of the prior. With the data and everything else held fixed, the move gives the posterior mean of the shape parameter found by numerical integration, and the likelihood carried along by the chain agrees with the likelihood computed from nothing |
| `tiprobs` | The transition probabilities from the eigen system of the rate matrix: against the values computed with 80 digits; the decomposition from LAPACK against the Jacobi method, for 84 states; against the Pade method, the closed form for equal exchangeabilities, P(s) P(t) = P(s + t), detailed balance and the row sums, for 84 states; that the eigen system is not used when the frequencies are very unequal or when it is switched off, and that it is restored with the rate matrix |
| `generalmodel` | With the gtr model on the four-taxon case, the likelihood of every word is the same (to 1e-9) with the transition probabilities from the eigen system and by the Pade method, for ten draws of the frequencies and exchangeabilities |
| `paths` | The substitutions the stochastic mapper puts on a branch when the states at both ends are known. For a rate matrix with five states, one of them rare, and seven cases (short and long branches, a rate other than one, an end state of probability 2e-7), the mean time in each state, the mean number of substitutions of each kind and the fraction of histories with no substitution agree with their exact values; every history starts and ends in the given states |

| `families` | The insertions and deletions the stochastic mapper puts on a branch. A family is a link at the upper end of a branch and the links inserted to its right. Families drawn by the mapper, given whether the first link is at the lower end and how many other links are, agree with a plain simulation of the birth-death process sorted by those two numbers: the numbers of links inserted and deleted, the sums of the insertion times and of the lifetimes, the deletion time of the first link, and the insertion times of the leftmost and rightmost link at the lower end. Three pairs of rates and a branch length, for a link that can be deleted and for the one that cannot; 243 comparisons |
| `histories` | 3,000 histories of each word of the four-taxon case, read from their JSON records. On every branch the events, applied in the order of time to the links at the upper end, give the links at the lower end with their states; the times are in order and on the branch; the links at a tip are the residues of the taxon in the alignment. Run without and with gamma-distributed rates |

The `alignment` test reports the total variation distance between the
observed frequencies and the exact distribution. A correct sampler gives
about 0.005 with 2,000,000 iterations. The limit is 0.02.

## The reference values

`tkf91_reference.py` was written from Lunter et al. (2003) and uses none of
the C++ code. It has Theorem 1 of the paper (the probability of the
sequences, summed over all alignments, on a tree whose root is an
unobserved node with two descendants) and the Markov chain of Appendix C
(the probability of one alignment with its columns in a given order, on a
tree rooted at a tip). It computes the branch probabilities B, E, H and N
from the formulas as they are printed in the paper, with 300 digits.

Run it with

    python3 -B Tests/tkf91_reference.py

It makes seven checks and then writes the nine data files again:

1. Theorem 1 gives the same value wherever the root is placed on the tree.
2. On a tree rooted at a tip, the chain, summed over the 101 alignments,
   equals that value, for every choice of the root tip and of the order
   of the descendants.
3. The probability of a homology structure (the sum over the column
   orders of one alignment) does not depend on the root tip.
4. The probability of an alignment depends on the order of its columns.
5. It also depends on the order of the descendants of a node and on the
   root tip.
6. With two taxa the sum still equals Theorem 1, and some column orders
   have probability zero: a column with a residue in the root tip only
   cannot be followed directly by a column with a residue in the other
   taxon only.

7. With gamma-distributed substitution rates: the rates of four
   categories for shape 0.5 are the published ones (Yang 1994); the chain
   with the weight of every event averaged over the categories equals the
   average of the chain over every way of giving one category to each
   column; and the sum over the alignments, and the probability of each
   homology structure, do not depend on the root tip.

Checks 4 and 5 are why a state of the MCMC is a column-ordered alignment,
and why the root tip and the order of the descendants are fixed by rule.

For `tiprobs_reference.txt` it computes exp(Qt) by the Taylor series with
scaling and squaring, in decimal arithmetic with 80 digits, and checks
that the rows sum to one, that pi_i p_ij = pi_j p_ji, and that
exp(Q 0.11) = exp(Q 0.1) exp(Q 0.01).

## Transition probabilities of the gtr and custom models

The rate matrices of these models are time reversible, so
S = Pi^(1/2) Q Pi^(-1/2) is symmetric. The program finds the eigenvalues
and eigenvectors of S once for a rate matrix (LAPACK `dsyevd`; the Jacobi
method where there is no LAPACK), and then computes the transition
probabilities for a branch with one symmetric matrix product. The
formulas are in `RateMatrix.hpp`.

The Pade method is still there. The program uses it

- when the largest frequency is more than 1,000,000 times the smallest,
  because the error of the eigen method grows with that ratio;
- when a row of the result does not sum to one within 1e-9;
- always, with `--eigen no` on the command line or `"Eigen": "no"` at the
  top level of the JSON file.

At the end of a run the program prints how many matrices came from the
eigen system and how many from the Pade method.

## Substitutions in the stochastic mapper

When a link is present at both ends of a branch, the mapper knows the
state at each end and draws the substitutions between them. It used to
simulate the process forward from the first state until the history
happened to end in the second, with at most a million tries. With the
gtr and custom models a change to a rare segment on a short branch has a
probability near 1e-7, and the program stopped with "Endpoint-conditioned
substitution sampling failed to converge".

It now draws the history directly, by uniformization
(`TKF91StochasticMapping::sampleEndpointConditionedPath`; the method is
described there). Nothing is rejected. This is used for all the models.

A run with mapping on draws different random numbers than before, so its
output for a given seed is not what the earlier program wrote. With
`--map-freq 0` it is.

## Insertions and deletions in the stochastic mapper

The mapper draws a history in three steps: the events of the chain (which
links there are, and at which nodes each is present), the states of the
links at the nodes, and the events on the branches with their times. The
first two steps were draws from the model. The third was not:

- a link that is new at a node was inserted at the very start of the
  branch above the node;
- a link that is deleted on a branch got a deletion time from an
  exponential distribution cut off at the end of the branch, and if a
  link of its family took its place, that link was inserted at a uniform
  time after the deletion;
- a link that is inserted and deleted on the same branch was never drawn.

The third step is now a draw from the model as well. On a branch, every
link at the upper end founds a family: the link and the links inserted,
directly or through other inserted links, to its right. The events of the
chain say whether the first link of a family is at the lower end of the
branch and how many other links of the family are. Given those two
numbers, the insertion and deletion times of the family are drawn from
the linear birth-death process of TKF91
(`TKF91StochasticMapping::sampleFamily`; the distributions are derived in
the comments there). The links that leave nothing at the lower end are
included. Nothing is rejected.

To check the mapper as a whole, words were simulated from the model by a
separate program (a plain simulation of the process on the tree, which
keeps the true history of each word), and the mapper drew 20 histories of
each word. The means over the words must agree. For 20,000 words on the
four-taxon tree, each with two to four of the taxa, per word:

| | True histories | Mapper before | Mapper now |
|---|---|---|---|
| Insertions | 15.42 | 10.39 | 15.40 |
| Deletions | 15.50 | 10.49 | 15.50 |
| Substitutions | 12.84 | 14.90 | 12.83 |
| Links inserted and deleted on one branch | 5.03 | 0 | 5.01 |
| Sum of the insertion times | 5.63 | 0.86 | 5.62 |
| Sum of the deletion times | 5.69 | 2.99 | 5.67 |

With 100,000 words the largest of 39 differences between the mapper and
the true histories was 1.9 standard errors, and with four gamma rate
categories (60,000 words) 1.5. This comparison is not one of the tests:
it needs the simulated words, which are not in the repository.

The mapping files changed with this. A record now has `"version": 4`:

- Every link (one residue from its insertion to its deletion) has a
  number. An event has the number of its link (`"link"`), an insertion
  also the link directly to its left at that time (`"after"`, -1 if it is
  the first), and a lineage the number of its link at each node
  (`"nodeLink"`, -1 where it is absent). A record has `"numLinks"` and
  `"numHiddenLinks"`.
- A link that is inserted and deleted on the same branch is at no node.
  Its events have `"lineage": -1`.
- A lineage (a column of the alignment, or a set of residues that reaches
  no tip) is one link at a node. If its link is deleted on a branch and a
  link of its family is at the lower end in its place, the lineage is two
  links on that branch, and the second can be inserted before the first
  is deleted. Their events have the same lineage and different links.
- The sequence at a node is its lineages in the order of the record. On a
  branch, the events applied in the order of time to the sequence at the
  upper end give the sequence at the lower end.

A run with mapping on draws different random numbers than before, so its
output for a given seed is not what the earlier program wrote. With
`--map-freq 0` it is.

## Settings on the command line and in the JSON file

Most settings can be given on the command line or in the JSON file (the
model, the topology and the number of rate categories at its top level;
the seed, the number of cycles and the frequencies in `"McmcSettings"`).
A setting in the JSON file used to replace the same option on the command
line, without a message: with `"NumCycles": 5000000` in the file,
`--num-cycles 3000` ran five million cycles. Now an option given on the
command line is used, a setting in the JSON file is used when its option
is not given, and the default is used when neither is there. A run that
gives only the data file and the output name does what it did before.

## Gamma-distributed substitution rates

Off unless asked for: `--gamma-sub K` on the command line, or
`"GammaCategories": K` at the top level of the JSON file, with K the
number of rate categories (1 to 20; 1 means no rate variation, and the
program then does what it did before).

A column of an alignment has the rate of one of the K categories, each
with probability 1/K. The rate multiplies the substitution rate of the
column on every branch. The insertion and deletion rates are not changed.
The rates of the categories are the means of K parts of equal probability
of a gamma distribution with mean one (shape and rate both alpha), from
`Probability::Gamma::discretization`. The likelihood of a column is the
average over the categories; a branch has K substitution matrices, the
matrix of category k being held under the length of the branch times the
rate of the category.

The shape alpha is a parameter (`ParameterGammaShape`) with an
exponential prior of rate 1, kept between 0.05 and 100, and a move
(`UpdateGammaShape`) that multiplies it by a random factor. It is written
to the `.tsv` file in the column `Alpha`.

The alignment move scores its proposals with the average of the K
matrices of each branch. The stochastic mapper draws a category for each
lineage, with probability in proportion to the weight of the lineage
under the category, and uses that rate for the states at the nodes and
for the substitutions. Its JSON output then has version 3: `rateCategory`
for each lineage, and `gammaShape` and `categoryRates` with the
parameters.

## The topology move

The move is off unless it is asked for: `--topology yes` on the command
line, or `"Topology": "yes"` in the JSON file. Without it the program
keeps the topology of the input tree, as before.

The move does not change the alignments. In the `topology` test the
likelihood carried along and the likelihood computed from nothing can
differ by about 1e-7. A substitution matrix is stored under its branch
length cut off at nine decimal places, so a matrix computed for a length
that differs in the tenth place can be used again.

## The Poisson Indel Process

With `--indel-model pip` on the command line, or `"IndelModel": "pip"` in the
JSON file, insertions and deletions follow the Poisson Indel Process of
Bouchard-Cote and Jordan (2013) and not TKF91 (`tkf91`, the default). The
likelihood of a word is then computed by `PIPLikelihood`, in time proportional
to the number of columns times the number of nodes, and with no limit on the
number of taxa. Under `pip`

- the insertion rate is for the sequence as a whole, so it is not held below
  the deletion rate, and its prior is an exponential distribution with rate
  0.2 (that of the deletion rate stays 2);
- histories are drawn by `PIPStochasticMapping` and written in the records of
  TKF91, with `"indelModel": "pip"` added (see "Histories under the Poisson
  Indel Process" below).

| File | Contents |
|---|---|
| `pip_reference.py` | The independent Python version. It checks itself in seven ways (among them against sequences drawn from the process) and writes the four files below |
| `toy3_pip_reference.txt`, `toy4_pip_reference.txt` | The log probability under PIP of each alignment of `toy3.json` and of each word of `toy4.json` |
| `toy3_pip_gamma_reference.txt`, `toy4_pip_gamma_reference.txt` | The same with gamma-distributed substitution rates |
| `pip_posterior.py` | Draws 60 short words of three taxa from the process, sums over every alignment of every word, and writes the exact posterior means and standard deviations of the two rates, with the words, to `pip_posterior.json`. It also writes `pip_sim4.json`: 200 words of four taxa, each with the alignment that was drawn |

| Test | What it checks |
|---|---|
| `pip` | `PIPLikelihood` gives the reference value for every word, to 1e-8, and the same value when it is computed again |
| `likelihood`, `subtrees`, `alignment` with a `_pip` reference file | The tests of TKF91, with the model made under `pip`. The alignment move visits the alignments with the frequencies the PIP likelihood gives |
| `indelrates` with a `_pip` reference file | The window move and the draw from the prior give the means and variances of two independent exponential distributions |
| `columns` | With the tree and the rates fixed at the simulated values, the alignment move on the words of `pip_sim4.json` visits alignments with, on average, as many columns as the alignments that were simulated |
| `rates` | The indel-rate move and the alignment move together, with the tree fixed, on `pip_posterior.json`: the means and standard deviations of the two rates are those of the exact posterior distribution, to 0.06 standard deviations |

### The branch-length move with data

| File | Contents |
|---|---|
| `pip_branches.py` | Draws 120 words of three taxa from the process, takes one taxon away from every third word, and finds the exact posterior means and standard deviations of the three branch lengths, with the alignments and the rates fixed, by summing over a grid. It writes `pip_branches.json` |
| `pip_branches.json` | The words, the exact means and standard deviations, and the log posterior density at five sets of branch lengths |

| Test | What it checks |
|---|---|
| `branches` | Before the run, the log likelihood plus the log prior equals the log density of `pip_branches.py` at five sets of branch lengths. Then 600,000 branch-length moves (seven minutes) with the alignments and the rates fixed: the means and standard deviations of the three branch lengths are within 0.04 posterior standard deviations of the exact ones, the trees of the words that lack a taxon keep the distances of the whole tree, and the log likelihood kept along the way is the log likelihood of the tree at the end |

Fifteen runs of 600,000 moves with other seeds (`"TestSeed"` and `"TestSweeps"`
in the JSON file) gave mean differences from the exact means of -0.002, -0.000
and +0.001 posterior standard deviations for the three branches, each within
one standard error of zero; a single run of that length is within about 0.01.
With the factor of the multiplier left out of the proposal ratio of the move,
the means are 0.057, 0.063 and 0.072 standard deviations too low (200,000
moves), which is why the limit is 0.04.

### Histories under the Poisson Indel Process

`PIPStochasticMapping` draws, for every column, the rate category and the
branch of the insertion, the state at every node the character reaches, where
it is deleted, and the times of all three kinds of event. It also draws the
characters that reach no tip, which are not in the alignment. The substitutions
on a branch are drawn by the functions the TKF91 mapper uses; both mappers have
them, and the writer of the records, from `HistoryMapper`.

The tree of a word is rooted at a tip, the first taxon of the word, and the
process runs away from it. The likelihood is the same whichever tip is the
root. A history is not: it is a history away from that tip.

PIP gives the characters of a sequence no order. A record has the lineages in
the order of the columns, with the characters that are not in the alignment
put among them in a uniform random order, so that an insertion can be written
as "after" the link to its left, as under TKF91.

| File | Contents |
|---|---|
| `pip_mapping.py` | The independent Python version: the exact probability of every pattern of a column (the nodes at which the character is present, each with its state), the expected numbers of characters that reach no tip, and a simulator that keeps the true history of a word. It checks the formulas against 600,000 simulated words and writes the files below |
| `toy3_pip_patterns.txt`, `toy4_pip_patterns.txt` | Every pattern of every column of `toy3.json` and `toy4.json` with its probability, and the expected numbers of characters that reach no tip for every branch |
| `toy3_pip_gamma_patterns.txt`, `toy4_pip_gamma_patterns.txt` | The same with gamma-distributed substitution rates |
| `pip_histories.json` | 300 words of four taxa drawn from the process, each with its true alignment and seven counts of its true history |

| Test | What it checks |
|---|---|
| `mappatterns` | For every word, 100,000 histories (20,000 for `toy3.json`). The patterns drawn for every column have the frequencies of the reference file (chi-square over all patterns, and the largest single difference); the numbers of characters that reach no tip, by branch and kind, have the expected values; and the times of insertions and deletions, each turned into its distribution function, are uniform |
| `mapcounts` | For the words of `pip_histories.json`, the mapper's mean numbers of insertions, deletions, substitutions and characters that reach no tip, and its mean sums of the times of insertions and deletions, equal those of the true histories, within the standard error the mapper's own draws give |
| `histories` with a `_pip` reference file | The test of the TKF91 records on the records of PIP: on every branch the events, applied in the order of time, turn the sequence at the upper end into the sequence at the lower end |

Three deliberate errors were put in the mapper, one at a time, to see what the
tests find. `mappatterns` failed with 20% too few characters inserted and
deleted on a branch (z = 27), with a character that leaves no residue deleted
too early (chi-square 8,279 on 150 degrees of freedom), and with the time of
an insertion drawn uniformly on its branch (z = 173). `mapcounts` did not fail
with any of the three: it compares 300 true histories, each a single draw, and
is the weaker test. The number of substitutions is compared only there, to
about 2%; the functions that draw them are tested by `paths`.

The test `timing` is not part of `make test`. `python3 pip_timing.py <directory>`
writes cases of 4 to 256 taxa and sequences of 4 to 64 residues, and

    ./Tests/tt2tests timing <directory>/timing_t8_l8.json <directory>/timing_t8_l8_pip_reference.txt

prints the time of one likelihood of a word under each model, on one thread,
and compares the value under PIP with that of `pip_reference.py`. A fifth
argument is the largest number of taxa for which TKF91 is timed. On the
machine these were written on (microseconds for one likelihood):

| Taxa | Columns | TKF91 | PIP |
|---|---|---|---|
| 4 | 10 | 5.6 | 0.8 |
| 8 | 15 | 92 | 2.0 |
| 16 | 23 | 13,059 | 5.7 |
| 32 | 39 | 45,900,000 | 16 |
| 8 | 7 | 45 | 1.2 |
| 8 | 26 | 131 | 3.7 |
| 8 | 48 | 269 | 6.9 |
| 8 | 106 | 577 | 15 |

| 64 | 67 | - | 42 |
| 128 | 127 | - | 120 |
| 256 | 249 | - | 350 |

The taxa of a word were a mask of 32 bits, and the program refused more than
32 taxa. The mask is now a `BitSet` (`TaxonMask.hpp`), and the branch mapping
holds any number of taxa, so there is no limit under `pip`. The TKF91
calculator still handles words of at most 32 taxa and says so. For 32 taxa or
fewer the trees of the words are made and visited in the order they were, and
a run with a given seed writes what it wrote before.

A test is run under `pip` when the name of its reference file contains `_pip`.
`columns` and `rates` read nothing else from that file.

