"""The Poisson Indel Process with any time-reversible substitution model,
from the definition: a sum over every assignment of a state or "deleted" to
the nodes below the insertion, and a numerical integral over the time of the
insertion on its branch. A tip of a column has a set of allowed states
(one state, or the states of an ambiguity code).

This generalizes column_by_definition of TongueTwister2/Tests/pip_reference.py,
which is for Jukes-Cantor; with Jukes-Cantor the two are compared below.
"""
import itertools
import math
import os
import sys

import numpy as np
from scipy.linalg import expm
from scipy.stats import gamma as gamma_dist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pip_reference as P

GL_X, GL_W = P.gauss_legendre(48)       # on (0, 1)


def gtr(exchange, pi):
    """Q with rates r_ij pi_j (order 01, 02, 03, 12, 13, 23 for four states), mean rate one"""
    n = len(pi)
    Q = np.zeros((n, n))
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            Q[i, j] = exchange[k] * pi[j]
            Q[j, i] = exchange[k] * pi[i]
            k += 1
    for i in range(n):
        Q[i, i] = -Q[i].sum()
    return Q / -sum(pi[i] * Q[i, i] for i in range(n))


def jc(n):
    return gtr([1.0] * (n * (n - 1) // 2), [1.0 / n] * n)


def gamma_rates_mean(alpha, ncat):
    """discrete gamma, the mean of each category (Yang 1994), mean one"""
    cuts = [gamma_dist.ppf(i / ncat, alpha, scale=1.0 / alpha) for i in range(ncat + 1)]
    upper = [gamma_dist.cdf(c, alpha + 1.0, scale=1.0 / alpha) for c in cuts]
    return [(upper[i + 1] - upper[i]) * ncat for i in range(ncat)]


def with_deletion(Q, t, mu, rate):
    n = Q.shape[0]
    Pm = expm(Q * t * rate)
    alive = math.exp(-mu * t)
    M = np.zeros((n + 1, n + 1))
    M[:n, :n] = alive * Pm
    M[:n, n] = 1.0 - alive
    M[n, n] = 1.0
    return M


def pattern_below(tr, node, state, col, Q, mu, rate):
    n = Q.shape[0]
    nodes = tr.below(node)
    inner = nodes[1:]
    M = {v: with_deletion(Q, tr.length[v], mu, rate) for v in inner}
    parent = {c: v for v in nodes for c in tr.children[v]}

    def shows(v, s):
        if v not in tr.tips:
            return True
        if v not in col:
            return s == n
        return s != n and s in col[v]

    if not shows(node, state):
        return 0.0
    total = 0.0
    for assignment in itertools.product(range(n + 1), repeat=len(inner)):
        at = dict(zip(inner, assignment))
        at[node] = state
        p = 1.0
        for v in inner:
            if not shows(v, at[v]):
                p = 0.0
                break
            p *= M[v][at[parent[v]], at[v]]
        total += p
    return total


def column(tr, col, Q, pi, lam, mu, rates=(1.0,)):
    """p(c): col is {tip: set of allowed states}; a tip that is not in col has no residue"""
    n = Q.shape[0]
    weight = tr.tree_length + 1.0 / mu
    total = 0.0
    for rate in rates:
        for v in tr.order:
            elsewhere = [x for x in tr.tips if x not in tr.below(v)]
            if any(x in col for x in elsewhere):
                continue
            if v == tr.root:
                total += (1.0 / mu) / weight * sum(pi[s] * pattern_below(tr, v, s, col, Q, mu, rate) for s in range(n))
                continue
            b = tr.length[v]
            below = [pattern_below(tr, v, s, col, Q, mu, rate) for s in range(n + 1)]
            integral = 0.0
            for x, w in zip(GL_X, GL_W):
                M = with_deletion(Q, x * b, mu, rate)
                integral += w * sum(pi[s0] * M[s0, s1] * below[s1] for s0 in range(n) for s1 in range(n + 1))
            total += b / weight * integral
    return total / len(rates)


def ln_alignment(adj, names, rows, Q, pi, lam, mu, rates=(1.0,), root=None):
    """log probability of the column-ordered alignment: rows is {taxon: list of sets or None (gap)};
    a taxon of the tree that is not in rows does not have the sequence"""
    taxa = [x for x in names if x in rows]
    tr = P.Rooted(P.pruned(adj, names, taxa), taxa, root if root is not None else taxa[0])
    ncol = len(next(iter(rows.values())))
    cols = [{x: rows[x][j] for x in taxa if rows[x][j] is not None} for j in range(ncol)]
    cols = [c for c in cols if c]
    nu = lam * (tr.tree_length + 1.0 / mu)
    p0 = column(tr, {}, Q, pi, lam, mu)
    value = -nu * (1.0 - p0) + len(cols) * math.log(nu) - math.lgamma(len(cols) + 1)
    for c in cols:
        value += math.log(column(tr, c, Q, pi, lam, mu, rates))
    return value


def read_rows(text, symbols, codes=None):
    """rows of a matrix: "-" a gap; a row of "?" only is a taxon without the sequence"""
    rows = {}
    n = len(symbols)
    for line in text.strip().splitlines():
        name, seq = line.split()
        if set(seq) == {"?"}:
            continue
        row = []
        for ch in seq:
            if ch == "-":
                row.append(None)
            elif ch in symbols:
                row.append({symbols.index(ch)})
            elif ch in ("?", "N"):
                row.append(set(range(n)))
            else:
                row.append({symbols.index(x) for x in codes[ch]})
        rows[name] = row
    return rows


if __name__ == "__main__":
    lam, mu = 0.6, 1.1
    names = ["A", "B", "C", "D"]
    adj = {"A": {"x": 0.3}, "B": {"x": 0.15}, "C": {"y": 0.25}, "D": {"y": 0.4},
           "x": {"A": 0.3, "B": 0.15, "y": 0.2}, "y": {"C": 0.25, "D": 0.4, "x": 0.2}}
    data = {
        "TKF91_4state_1": "A 02-\nB 0-3\nC 12-\nD 02-",
        "TKF91_4state_2": "A 01-\nC 0-2\nD 0-3",
        "TKF91_4state_2_missing": "A 01-\nB ???\nC 0-2\nD 0-3",
        "TKF91_4state_3": "A 0-2\nB 12-",
    }
    Qjc, pijc = jc(4), [0.25] * 4
    pig = [0.1, 0.2, 0.3, 0.4]
    Qg = gtr([x / 21.0 for x in (1, 2, 3, 4, 5, 6)], pig)
    rates = [float(x) for x in sys.argv[1:5]] if len(sys.argv) >= 5 else gamma_rates_mean(0.5, 4)
    print("gamma rates:", " ".join(f"{r:.12f}" for r in rates))

    # with Jukes-Cantor and one rate: equal to pip_reference.py (toy4, which has these alignments)
    worst = 0.0
    for key, text in data.items():
        rows = read_rows(text, "0123")
        taxa = [x for x in names if x in rows]
        tr = P.Rooted(P.pruned(adj, names, taxa), taxa, taxa[0])
        cols = [{x: next(iter(rows[x][j])) for x in taxa if rows[x][j] is not None} for j in range(3)]
        ref = math.log(P.alignment(tr, cols, lam, mu, 4))
        mine = ln_alignment(adj, names, rows, Qjc, pijc, lam, mu)
        worst = max(worst, abs(ref - mine))
    print(f"Jukes-Cantor against pip_reference.py: largest difference {worst:.1e}")

    for key, text in data.items():
        rows = read_rows(text, "0123")
        a = ln_alignment(adj, names, rows, Qjc, pijc, lam, mu)
        g = ln_alignment(adj, names, rows, Qg, pig, lam, mu, rates)
        # another root: the same value
        g2 = ln_alignment(adj, names, rows, Qg, pig, lam, mu, rates, root=[x for x in names if x in rows][-1])
        print(f"{key}: JC {a!r}, GTR+G {g!r}   (GTR+G from the last taxon as the root: difference {abs(g - g2):.1e})")

    codes = {"R": "AG", "Y": "CT"}
    for key, text in (("TKF91_ambiguous", "A AR-G\nB A-CN\nC ?GC-\nD -GYT"),):
        rows = read_rows(text, "ACGT", codes)
        print(f"{key}: GTR {ln_alignment(adj, names, rows, Qg, pig, lam, mu)!r}")
    rows = read_rows(data["TKF91_4state_1"], "0123")
    print(f"lambda above mu (1.1, 0.6), JC, TKF91_4state_1: {ln_alignment(adj, names, rows, Qjc, pijc, 1.1, 0.6)!r}")
