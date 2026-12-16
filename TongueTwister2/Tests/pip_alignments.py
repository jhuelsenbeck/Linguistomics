"""The exact posterior of the alignment of a few short sequences under the
Poisson Indel Process, for a check of an alignment move.

With the tree, the rates and the sequences fixed, the posterior probability
of a column-ordered alignment is its probability (pip_reference.alignment)
divided by the sum over every column-ordered alignment of the sequences.
The script lists every alignment with its posterior probability, and gives
the distribution of the number of columns.

    python3 pip_alignments.py <case> [file]

Cases: "three" (taxa A, B, C) and "four" (A, B, C, D). With a file, the
alignments are written there, one on a line: the rows of the taxa separated
by tabs ("-" for a gap), as the alignment monitor of RevBayes writes them,
then the posterior probability.
"""
import sys

import pip_reference as P
from tkf91_reference import all_ordered_alignments

NS = 4
CASES = {
    "three": dict(names=["A", "B", "C"], lam=2.0, mu=1.0,
                  adj={"A": {"x": 0.3}, "B": {"x": 0.5}, "C": {"x": 0.4}, "x": {"A": 0.3, "B": 0.5, "C": 0.4}},
                  seqs={"A": [0, 2, 1], "B": [0, 1], "C": [1, 2, 1]}),
    "four": dict(names=["A", "B", "C", "D"], lam=1.5, mu=1.0,
                 adj={"A": {"x": 0.3}, "B": {"x": 0.15}, "C": {"y": 0.25}, "D": {"y": 0.4},
                      "x": {"A": 0.3, "B": 0.15, "y": 0.2}, "y": {"C": 0.25, "D": 0.4, "x": 0.2}},
                 seqs={"A": [0, 2], "B": [0], "C": [1, 2], "D": [0, 2]}),
}


def rows(cols, names):
    return ["".join(str(c[x]) if x in c else "-" for c in cols) for x in names]


def posterior(case):
    c = CASES[case]
    names = c["names"]
    tr = P.Rooted(c["adj"], names, names[0])
    nu = c["lam"] * (tr.tree_length + 1.0 / c["mu"])
    known = {}

    def pc(col):
        key = tuple(sorted(col.items()))
        if key not in known:
            known[key] = P.column(tr, col, c["lam"], c["mu"], NS)
        return known[key]

    out = []
    for cols in all_ordered_alignments(c["seqs"], names):
        p = 1.0                              # without exp(-nu(1-p0)), the same for all
        for i, col in enumerate(cols):
            p *= nu * pc(col) / (i + 1)
        out.append((rows(cols, names), p))
    z = sum(p for _, p in out)
    return names, sorted(((r, p / z) for r, p in out), key=lambda v: -v[1])


if __name__ == "__main__":
    names, post = posterior(sys.argv[1])
    print("%d alignments; the most probable has probability %.5f" % (len(post), post[0][1]))
    by_n = {}
    for r, p in post:
        by_n[len(r[0])] = by_n.get(len(r[0]), 0.0) + p
    print("number of columns:", ", ".join("%d: %.5f" % (n, by_n[n]) for n in sorted(by_n)))
    print("mean number of columns: %.6f" % sum(n * p for n, p in by_n.items()))
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w") as f:
            for r, p in post:
                f.write("\t".join(r) + "\t%r\n" % p)
