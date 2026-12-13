# Tests

Tests for the TKF91 likelihood, the trees and the MCMC moves. Run them
from the `TongueTwister2` folder with

    make test

This builds `Tests/tt2tests` and runs seven tests. Each prints `PASS` or
`FAIL`, and `make` stops at the first failure. Once the program is built,
the tests take about two minutes; the test of the topology move takes most
of that.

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
| `toy5.json` | The four words of the five-taxon case, with the branch lengths and rates |
| `branch_factors_reference.txt` | B, E, H and N of equation (1) for a grid of rates and branch lengths, computed with 300 digits |
| `tkf91_reference.py` | The independent Python version that writes the six files above |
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

It makes six checks and then writes the six data files again:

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

Checks 4 and 5 are why a state of the MCMC is a column-ordered alignment,
and why the root tip and the order of the descendants are fixed by rule.

## The topology move

The move is off unless it is asked for: `--topology yes` on the command
line, or `"Topology": "yes"` in the JSON file. Without it the program
keeps the topology of the input tree, as before.

The move does not change the alignments. In the `topology` test the
likelihood carried along and the likelihood computed from nothing can
differ by about 1e-7. A substitution matrix is stored under its branch
length cut off at nine decimal places, so a matrix computed for a length
that differs in the tenth place can be used again.
