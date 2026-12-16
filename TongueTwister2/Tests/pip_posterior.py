#!/usr/bin/env python3
"""The exact posterior distribution of the insertion rate and the deletion
rate under the Poisson Indel Process, for a case small enough that every
alignment of every word can be listed.

Sequences of three taxa are drawn from the process (pip_reference.simulate)
on the tree of toy3.json; a word is kept if each of its sequences has one
or two residues. The probability of the sequences of a word, for given
rates, is the sum of the probabilities of its column-ordered alignments
(pip_reference.alignment). The posterior density of (lambda, mu) is that,
multiplied over the words, times the prior: independent exponential
distributions with the rates that Model.cpp uses under PIP. Its means and
standard deviations are computed on a grid and written, with the words,
to pip_posterior.json. The C++ test "rates" runs the indel-rate move and
the alignment move together on that file, with the tree held fixed, and
compares what it samples with these values.

It also writes pip_sim4.json: 200 words drawn from the process on the
tree of toy4.json, with an insertion rate of 4 and a deletion rate of 0.8
(sequences of five residues on average), each with the alignment that was
drawn. A word with a sequence of no residues is drawn again. The C++ test
"columns" runs the alignment move on these words.

Run it with

    python3 pip_posterior.py
"""
import json
import math
import os
import random

import pip_reference as P
from tkf91_reference import ADJ, ADJ4, NAMES, NAMES4, NEWICK, NEWICK4, NSTATES, all_ordered_alignments

SIM_LAMBDA, SIM_MU = 1.2, 0.8
NUM_WORDS = 60
PRIOR_LAMBDA, PRIOR_MU = 0.2, 2.0       # the rates of the exponential priors (Model.cpp)


def simulated_words(adj, names, start, lam, mu, num_words, rng):
    """words drawn from the process, each with its alignment: the columns
    are the characters, in an order that keeps every sequence in order"""
    words = []
    while len(words) < num_words:
        tips = P.simulate(adj, names, start, lam, mu, NSTATES, rng)
        if any(len(tips[x]) == 0 for x in names):
            continue
        after, waiting = {}, {}
        for x in names:
            ids = [c for c, _ in tips[x]]
            for c in ids:
                after.setdefault(c, set())
                waiting.setdefault(c, 0)
            for a, b in zip(ids, ids[1:]):
                if b not in after[a]:
                    after[a].add(b)
                    waiting[b] += 1
        order, ready = [], sorted(c for c in waiting if waiting[c] == 0)
        while ready:
            c = ready.pop(0)
            order.append(c)
            for b in sorted(after[c]):
                waiting[b] -= 1
                if waiting[b] == 0:
                    ready.append(b)
        assert len(order) == len(waiting)
        data = [{"Taxon": x, "Segments": [dict(tips[x]).get(c, -1) for c in order]} for x in names]
        words.append({"Name": f"w{len(words)}", "Data": data})
    return words


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    rng = random.Random(20261216)
    tr = P.Rooted(ADJ, NAMES, NAMES[0])
    seen = [c for c in P.all_columns(NAMES, NSTATES) if c]
    keys = [tuple(sorted(c.items())) for c in seen]

    words = []
    while len(words) < NUM_WORDS:
        tips = P.simulate(ADJ, NAMES, "x", SIM_LAMBDA, SIM_MU, NSTATES, rng)
        if all(1 <= len(tips[x]) <= 2 for x in NAMES):
            words.append({x: [s for _, s in tips[x]] for x in NAMES})
    # every alignment of every word, as the numbers of its columns
    index = {k: i for i, k in enumerate(keys)}
    alignments = []
    for seqs in words:
        alignments.append([[index[tuple(sorted(c.items()))] for c in a] for a in all_ordered_alignments(seqs, NAMES)])
    print("words:", NUM_WORDS, " alignments for a word:", min(len(a) for a in alignments), "to", max(len(a) for a in alignments))

    def ln_posterior(lam, mu):
        nu = lam * (tr.tree_length + 1.0 / mu)
        p0 = P.column(tr, {}, lam, mu, NSTATES)
        q = [nu * P.column(tr, c, lam, mu, NSTATES) for c in seen]
        empty = math.exp(-nu * (1.0 - p0))
        total = -PRIOR_LAMBDA * lam - PRIOR_MU * mu
        for word in alignments:
            s = 0.0
            for a in word:
                p = empty
                for i, c in enumerate(a):
                    p *= q[c] / (i + 1)
                s += p
            total += math.log(s)
        return total

    def moments(lams, mus):
        ln = [[ln_posterior(l, m) for m in mus] for l in lams]
        top = max(max(row) for row in ln)
        w = [[math.exp(v - top) for v in row] for row in ln]
        z = sum(sum(row) for row in w)
        ml = sum(l * sum(row) for l, row in zip(lams, w)) / z
        mm = sum(m * w[i][j] for i in range(len(lams)) for j, m in enumerate(mus)) / z
        vl = sum((l - ml) ** 2 * sum(row) for l, row in zip(lams, w)) / z
        vm = sum((m - mm) ** 2 * w[i][j] for i in range(len(lams)) for j, m in enumerate(mus)) / z
        edge = (sum(w[0]) + sum(w[-1]) + sum(row[0] + row[-1] for row in w)) / z
        return ml, math.sqrt(vl), mm, math.sqrt(vm), edge

    def grid(lo, hi, n):
        return [lo + (hi - lo) * (i + 0.5) / n for i in range(n)]

    ml, sl, mm, sm, edge = moments(grid(0.05, 6.0, 30), grid(0.05, 4.0, 30))
    print(f"coarse grid: lambda {ml:.4f} (sd {sl:.4f}), mu {mm:.4f} (sd {sm:.4f})")
    for n in (40, 80):
        ml, sl, mm, sm, edge = moments(grid(max(1e-3, ml - 6 * sl), ml + 8 * sl, n), grid(max(1e-3, mm - 6 * sm), mm + 8 * sm, n))
        print(f"grid of {n} x {n}: lambda {ml:.5f} (sd {sl:.5f}), mu {mm:.5f} (sd {sm:.5f}); weight on the edge of the grid {edge:.1e}")

    out = {"Taxa": NAMES, "NumberOfStates": NSTATES, "Tree": NEWICK,
           "TestBrlens": {"B": ADJ["B"]["x"], "C": ADJ["C"]["x"], "B,C": ADJ["A"]["x"]},
           "TestLambda": SIM_LAMBDA, "TestMu": SIM_MU,
           "PosteriorLambdaMean": ml, "PosteriorLambdaSd": sl, "PosteriorMuMean": mm, "PosteriorMuSd": sm,
           "Words": []}
    for k, (seqs, word) in enumerate(zip(words, alignments)):
        # the first alignment of the word, as its starting alignment
        cols = [dict(keys[c]) for c in word[0]]
        out["Words"].append({"Name": f"w{k}", "Data": [{"Taxon": x, "Segments": [c.get(x, -1) for c in cols]} for x in NAMES]})
    with open(os.path.join(here, "pip_posterior.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote pip_posterior.json")

    sim = {"Taxa": NAMES4, "NumberOfStates": NSTATES, "Tree": NEWICK4,
           "TestBrlens": {"C": ADJ4["C"]["y"], "D": ADJ4["D"]["y"], "B": ADJ4["B"]["x"], "C,D": ADJ4["x"]["y"], "B,C,D": ADJ4["A"]["x"]},
           "TestLambda": 4.0, "TestMu": 0.8,
           "Words": simulated_words(ADJ4, NAMES4, "x", 4.0, 0.8, 200, random.Random(20261217))}
    with open(os.path.join(here, "pip_sim4.json"), "w") as f:
        json.dump(sim, f)
    print("wrote pip_sim4.json")


if __name__ == "__main__":
    main()
