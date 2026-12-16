"""The exact posterior of the insertion and deletion rates of the Poisson
Indel Process, for a check of an MCMC program.

The words are those of pip_branches.json (120 words of three taxa; every
third word lacks a taxon), on its tree with the branch lengths "TestBrlens".
With the alignments and the tree fixed, the posterior density of the two
rates is

    prior(lambda) prior(mu)  *  product over the words of p(alignment)

with an exponential prior of rate 1 on each rate. The means, the standard
deviations and the correlation are found by summing the density over a grid
of Gauss-Legendre points, with 24 and 40 points for a rate.

    python3 pip_rates.py [directory]

With a directory, it also writes each word there as a file word_<i>.tsv (a
line for each taxon that has the word: its name and the states, "-" for a
gap, separated by tabs), the input format of RevBayes.
"""
import json
import math
import os
import sys

import pip_reference as P
from pip_branches import KEYS, summary
from pip_mapping import columns_in_order  # noqa: F401  (pip_branches needs it)
from tkf91_reference import NAMES, NSTATES

PRIOR_RATE = 1.0
HERE = os.path.dirname(os.path.abspath(__file__))


def ln_posterior(lam, mu, adj, s_all):
    total = -PRIOR_RATE * (lam + mu)
    for taxa, s in s_all.items():
        tr = P.Rooted(P.pruned(adj, NAMES, list(taxa)), list(taxa), taxa[0])
        nu = lam * (tr.tree_length + 1.0 / mu)
        p0 = P.column(tr, {}, lam, mu, NSTATES)
        total += s["words"] * (-nu * (1.0 - p0)) + s["columns"] * math.log(nu)
        for key, n in s["seen"].items():
            total += n * math.log(P.column(tr, dict(key), lam, mu, NSTATES))
    return total


def moments(ranges, n, adj, s_all):
    xs, ws = P.gauss_legendre(n)
    axes = [[(lo + (hi - lo) * x, w * (hi - lo)) for x, w in zip(xs, ws)] for lo, hi in ranges]
    pts = [(a, b) for a in axes[0] for b in axes[1]]
    ln = [ln_posterior(a[0], b[0], adj, s_all) for a, b in pts]
    top = max(ln)
    w = [math.exp(v - top) * a[1] * b[1] for v, (a, b) in zip(ln, pts)]
    z = sum(w)
    mean = [sum(wi * p[i][0] for wi, p in zip(w, pts)) / z for i in range(2)]
    sd = [math.sqrt(sum(wi * (p[i][0] - mean[i]) ** 2 for wi, p in zip(w, pts)) / z) for i in range(2)]
    cov = sum(wi * (p[0][0] - mean[0]) * (p[1][0] - mean[1]) for wi, p in zip(w, pts)) / z
    edge = max(wi for wi, p in zip(w, pts) if p[0] in (axes[0][0], axes[0][-1]) or p[1] in (axes[1][0], axes[1][-1])) / max(w)
    return mean, sd, cov / (sd[0] * sd[1]), edge


def main():
    j = json.load(open(os.path.join(HERE, "pip_branches.json")))
    b = {t: j["TestBrlens"][KEYS[t]] for t in "ABC"}
    adj = {"A": {"x": b["A"]}, "B": {"x": b["B"]}, "C": {"x": b["C"]}, "x": dict(b)}
    words = []
    for w in j["Words"]:
        taxa = [d["Taxon"] for d in w["Data"]]
        n = len(w["Data"][0]["Segments"])
        cols = [{d["Taxon"]: d["Segments"][c] for d in w["Data"] if d["Segments"][c] >= 0} for c in range(n)]
        words.append((taxa, cols))
    s_all = summary(words)
    print("tree: (A:%r,B:%r,C:%r);" % (b["A"], b["B"], b["C"]))

    # the highest point, by a search on each rate in turn, then the width from the curvature
    x = [j["TestLambda"], j["TestMu"]]
    f = lambda v: ln_posterior(v[0], v[1], adj, s_all)
    for _ in range(40):
        for i in range(2):
            step = 0.1 * x[i]
            while step > 1e-7:
                for d in (step, -step):
                    y = list(x); y[i] += d
                    if y[i] > 0 and f(y) > f(x):
                        x = y
                        break
                else:
                    step /= 2
    width = []
    for i in range(2):
        h = 1e-3 * x[i]
        up = list(x); up[i] += h
        dn = list(x); dn[i] -= h
        width.append(1.0 / math.sqrt(-(f(up) - 2 * f(x) + f(dn)) / h ** 2))
    print("highest point: lambda %.5f, mu %.5f" % tuple(x))
    for n in (24, 40):
        ranges = [(max(1e-6, x[i] - 9 * width[i]), x[i] + 11 * width[i]) for i in range(2)]
        mean, sd, corr, edge = moments(ranges, n, adj, s_all)
        print("%d points: mean lambda %.6f mu %.6f, sd %.6f %.6f, correlation %.5f (largest weight on the edge of the grid %.1e)" % (n, mean[0], mean[1], sd[0], sd[1], corr, edge))

    if len(sys.argv) > 1:
        for i, w in enumerate(j["Words"]):
            with open(os.path.join(sys.argv[1], "word_%d.tsv" % (i + 1)), "w") as out:
                for d in w["Data"]:
                    out.write(d["Taxon"] + "\t" + "\t".join("-" if v < 0 else str(v) for v in d["Segments"]) + "\n")
        print("wrote %d words" % len(j["Words"]))


if __name__ == "__main__":
    main()
