#!/usr/bin/env python3
"""Cases for the C++ test "timing", which measures the time of one
likelihood under TKF91 (LikelihoodCalculator) and under the Poisson Indel
Process (PIPLikelihood) against the number of taxa and the length of the
sequences.

A case is a random unrooted tree of N taxa (branch lengths between 0.02
and 0.1) and words drawn from the Poisson Indel Process on it with a
deletion rate of one and an insertion rate of L, so that a sequence has L
residues on average; each word has the alignment that was drawn. For each
case two files are written into the directory given on the command line:

    timing_tN_lL.json                the tree, the test rates and the words
    timing_tN_lL_pip_reference.txt   the log probability of each word under
                                     PIP with the test rates, from
                                     pip_reference.py

The reference values also test PIPLikelihood on large trees, where it
rescales its partial likelihoods (those of 256 taxa are below 1e-100).

    python3 pip_timing.py <directory>
"""
import json
import math
import os
import random
import sys

import pip_reference as P
from pip_posterior import simulated_words
from tkf91_reference import NSTATES

TEST_LAMBDA, TEST_MU = 0.6, 1.0
CASES = [(4, 8), (8, 8), (16, 8), (32, 8), (64, 8), (128, 8), (256, 8),      # (taxa, mean length)
         (8, 4), (8, 16), (8, 32), (8, 64)]


def random_tree(n, rng):
    """an unrooted tree of n tips: node -> {neighbor: length}"""
    names = ["T%03d" % i for i in range(n)]
    adj = {names[0]: {}, names[1]: {}}
    def join(a, b):
        t = rng.uniform(0.02, 0.1)
        adj[a][b] = t
        adj[b][a] = t
    join(names[0], names[1])
    for i in range(2, n):
        edges = [(a, b) for a in adj for b in adj[a] if a < b]
        a, b = rng.choice(edges)
        x = "x%03d" % i
        del adj[a][b]
        del adj[b][a]
        adj[x] = {}
        adj[names[i]] = {}
        join(a, x)
        join(b, x)
        join(names[i], x)
    return adj, names


def newick_and_branches(adj, names):
    """the tree as text, rooted at the first taxon as the program holds it,
    and the length of the branch above every node, by the leaves below it"""
    branches = {}
    def below(node, parent):
        if node in names:
            leaves, text = [node], node
        else:
            parts = [below(nb, node) for nb in adj[node] if nb != parent]
            leaves = sorted(sum((p[0] for p in parts), []))
            text = "(" + ",".join(p[1] for p in parts) + ")"
        branches[",".join(leaves)] = adj[node][parent]
        return leaves, text
    root = names[0]
    (inner,) = list(adj[root])
    return "(" + root + "," + below(inner, root)[1] + ");", branches


def main():
    out = sys.argv[1]
    sys.setrecursionlimit(10000)
    for n, length in CASES:
        rng = random.Random(1000 * n + length)
        adj, names = random_tree(n, rng)
        newick, branches = newick_and_branches(adj, names)
        num_words = 20 if n <= 64 else 6
        words = simulated_words(adj, names, names[0], float(length), 1.0, num_words, rng)
        tr = P.Rooted(adj, names, names[0])
        nu = TEST_LAMBDA * (tr.tree_length + 1.0 / TEST_MU)
        p0 = P.column(tr, {}, TEST_LAMBDA, TEST_MU, NSTATES)
        base = os.path.join(out, "timing_t%d_l%d" % (n, length))
        with open(base + "_pip_reference.txt", "w") as f:
            for w in words:
                segs = {x["Taxon"]: x["Segments"] for x in w["Data"]}
                ncol = len(segs[names[0]])
                lnp = -nu * (1.0 - p0) + ncol * math.log(nu) - math.lgamma(ncol + 1)
                for j in range(ncol):
                    lnp += math.log(P.column(tr, {x: segs[x][j] for x in names if segs[x][j] >= 0}, TEST_LAMBDA, TEST_MU, NSTATES))
                f.write("%s %.15g\n" % (w["Name"], lnp))
        with open(base + ".json", "w") as f:
            json.dump({"Taxa": names, "NumberOfStates": NSTATES, "Tree": newick, "TestBrlens": branches,
                       "TestLambda": TEST_LAMBDA, "TestMu": TEST_MU, "Words": words}, f)
        print("taxa %4d  mean length %3d  words %2d  tree length %.2f  columns for a word %.1f" %
              (n, length, num_words, tr.tree_length, sum(len(w["Data"][0]["Segments"]) for w in words) / num_words))


if __name__ == "__main__":
    main()
