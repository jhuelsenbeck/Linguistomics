#!/usr/bin/env python3
"""The exact posterior distribution of the branch lengths under the Poisson
Indel Process, for the test "branches" of the branch-length move.

120 words of three taxa are drawn from the process and kept with their
true alignments. From every third word one taxon is taken away, in turn
A, B and C, so that the data have words on the whole tree and words on
each of its three two-taxon trees, whose single branch is the sum of two
branches of the whole tree. With the alignments and the two rates fixed,
the posterior density of the three branch lengths is

    prior(b_A) prior(b_B) prior(b_C)  *  product over the words of p(alignment)

with the prior of the program on a branch length: exponential with rate
10, cut off at 2. The means and standard deviations of the three branch
lengths are found by summing the density over a grid of Gauss-Legendre
points around the highest point of the density, with 16, 20 and 28
points for a branch, each grid placed by the result of the one before.
The last two agree to a thousandth of a posterior standard deviation.

Run it with

    python3 pip_branches.py

It writes pip_branches.json, which has the words, the rates and the
exact means and standard deviations ("PosteriorBrlenMean",
"PosteriorBrlenSd"), and the log of the posterior density at five sets of
branch lengths ("DensityCheck"), which the test compares with the
program's log likelihood plus log prior before it runs the move.
"""
import json
import math
import os
import random
from multiprocessing import Pool

import pip_reference as P
from pip_mapping import columns_in_order, simulate_history
from tkf91_reference import ADJ, NAMES, NEWICK, NSTATES

SIM_LAMBDA, SIM_MU = 3.0, 0.8
NUM_WORDS = 120
PRIOR_RATE, MAX_BRLEN = 10.0, 2.0
KEYS = {"A": "B,C", "B": "B", "C": "C"}     # the branch to a tip, as "TestBrlens" names it (the tree is rooted at A)


def make_words(rng):
    """the words: [(taxa, columns)], a column being {taxon: state}"""
    words = []
    while len(words) < NUM_WORDS:
        tips, _ = simulate_history(ADJ, NAMES, "x", SIM_LAMBDA, SIM_MU, NSTATES, rng)
        k = len(words)
        taxa = list(NAMES)
        if k % 3 == 2:
            taxa.remove(NAMES[(k // 3) % 3])
        if any(len(tips[x]) == 0 for x in taxa):
            continue
        order = columns_in_order(tips, NAMES)
        cols = [{x: dict(tips[x])[c] for x in taxa if c in dict(tips[x])} for c in order]
        words.append((taxa, [c for c in cols if c]))
    return words


def summary(words):
    """for every set of taxa: the number of words, of columns, and how often each column is seen"""
    out = {}
    for taxa, cols in words:
        s = out.setdefault(tuple(taxa), {"words": 0, "columns": 0, "seen": {}})
        s["words"] += 1
        s["columns"] += len(cols)
        for c in cols:
            key = tuple(sorted(c.items()))
            s["seen"][key] = s["seen"].get(key, 0) + 1
    return out


SUMMARY = None


def set_summary(s):
    global SUMMARY
    SUMMARY = s


def ln_posterior(b):
    """log of the posterior density at the branch lengths b = (to A, to B, to C), up to a constant"""
    adj = {"A": {"x": b[0]}, "B": {"x": b[1]}, "C": {"x": b[2]}, "x": {"A": b[0], "B": b[1], "C": b[2]}}
    total = -PRIOR_RATE * sum(b)
    for taxa, s in SUMMARY.items():
        tr = P.Rooted(P.pruned(adj, NAMES, list(taxa)), list(taxa), taxa[0])
        nu = SIM_LAMBDA * (tr.tree_length + 1.0 / SIM_MU)
        p0 = P.column(tr, {}, SIM_LAMBDA, SIM_MU, NSTATES)
        total += s["words"] * (-nu * (1.0 - p0)) + s["columns"] * math.log(nu)
        for key, n in s["seen"].items():
            total += n * math.log(P.column(tr, dict(key), SIM_LAMBDA, SIM_MU, NSTATES))
    return total


def moments(ranges, n, pool):
    """means and standard deviations over a grid of n Gauss-Legendre points for each branch"""
    xs, ws = P.gauss_legendre(n)        # on (0, 1)
    axes = [[(lo + (hi - lo) * x, w * (hi - lo)) for x, w in zip(xs, ws)] for lo, hi in ranges]
    points = [(a, b, c) for a in axes[0] for b in axes[1] for c in axes[2]]
    ln = pool.map(ln_posterior, [(a[0], b[0], c[0]) for a, b, c in points], chunksize=64)
    top = max(ln)
    weight = [math.exp(v - top) * a[1] * b[1] * c[1] for v, (a, b, c) in zip(ln, points)]
    z = sum(weight)
    mean = [sum(w * p[i][0] for w, p in zip(weight, points)) / z for i in range(3)]
    sd = [math.sqrt(sum(w * (p[i][0] - mean[i]) ** 2 for w, p in zip(weight, points)) / z) for i in range(3)]
    # the weight of the points on the faces of the grid, a sign of a range that is too small
    edge = sum(w for w, p in zip(weight, points) if any(p[i][0] in (min(a[0] for a in axes[i]), max(a[0] for a in axes[i])) for i in range(3))) / z
    return mean, sd, edge


def main():
    global SUMMARY
    here = os.path.dirname(os.path.abspath(__file__))
    words = make_words(random.Random(20261219))
    SUMMARY = summary(words)
    for taxa, s in SUMMARY.items():
        print(f"taxa {''.join(taxa)}: {s['words']} words, {s['columns']} columns, {len(s['seen'])} different columns")

    # the log probability of the words by alignment() equals the sum that ln_posterior uses
    b = (ADJ["A"]["x"], ADJ["B"]["x"], ADJ["C"]["x"])
    direct = -PRIOR_RATE * sum(b)
    for taxa, cols in words:
        tr = P.Rooted(P.pruned(ADJ, NAMES, taxa), taxa, taxa[0])
        direct += math.log(P.alignment(tr, cols, SIM_LAMBDA, SIM_MU, NSTATES)) + math.lgamma(len(cols) + 1)
    print(f"log density at the simulated branch lengths: {ln_posterior(b):.9f}; word by word {direct:.9f}")
    ok = abs(ln_posterior(b) - direct) < 1e-8

    with Pool(initializer=set_summary, initargs=(SUMMARY,)) as pool:
        # where the density is: its highest point, one branch at a time, and its curvature there
        mean = list(b)
        for _ in range(8):
            for i in range(3):
                lo, hi = 1e-5, MAX_BRLEN
                for _ in range(60):
                    x1, x2 = lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0
                    f1, f2 = (ln_posterior(mean[:i] + [x] + mean[i + 1:]) for x in (x1, x2))
                    lo, hi = (x1, hi) if f1 < f2 else (lo, x2)
                mean[i] = 0.5 * (lo + hi)
        sd = []
        for i in range(3):
            h = 0.02 * mean[i]
            f = [ln_posterior(mean[:i] + [mean[i] + d] + mean[i + 1:]) for d in (-h, 0.0, h)]
            sd.append(1.0 / math.sqrt(-(f[0] - 2.0 * f[1] + f[2]) / (h * h)))
        print("highest point and curvature:", " ".join(f"{m:.4f} ({s:.4f})" for m, s in zip(mean, sd)))
        results = []
        for n in (16, 20, 28):
            ranges = [(max(1e-5, m - 7 * s), min(MAX_BRLEN, m + 9 * s)) for m, s in zip(mean, sd)]
            mean, sd, edge = moments(ranges, n, pool)
            results.append((mean, sd))
            print(f"{n} points for a branch:", " ".join(f"{m:.6f} ({s:.6f})" for m, s in zip(mean, sd)), f"; weight on the faces of the grid {edge:.1e}")
    change = max(abs(a - b) / s for (m1, s1), (m2, s2) in [results[-2:]] for a, b, s in zip(m1 + s1, m2 + s2, s2 + s2))
    print(f"largest change from 20 to 28 points: {change:.1e} posterior standard deviations")
    ok = ok and change < 1e-3 and edge < 1e-6

    out = {"Taxa": NAMES, "NumberOfStates": NSTATES, "Tree": NEWICK,
           "TestBrlens": {KEYS[x]: ADJ[x]["x"] for x in NAMES},
           "TestLambda": SIM_LAMBDA, "TestMu": SIM_MU,
           "PosteriorBrlenMean": {KEYS[x]: mean[i] for i, x in enumerate(NAMES)},
           "PosteriorBrlenSd": {KEYS[x]: sd[i] for i, x in enumerate(NAMES)},
           # the log of the posterior density, up to a constant, at five sets of branch lengths
           "DensityCheck": [{"Brlens": {KEYS[x]: v[i] for i, x in enumerate(NAMES)}, "LnDensity": ln_posterior(v)}
                            for v in (b, tuple(mean), (0.05, 0.9, 0.3), (1.5, 0.02, 0.6), (0.3, 0.3, 1.9))],
           "Words": [{"Name": f"w{k}", "Data": [{"Taxon": x, "Segments": [c.get(x, -1) for c in cols]} for x in taxa]}
                     for k, (taxa, cols) in enumerate(words)]}
    with open(os.path.join(here, "pip_branches.json"), "w") as f:
        json.dump(out, f)
    print("wrote pip_branches.json" if ok else "THE CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
