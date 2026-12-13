"""Independent reference for the TKF91 likelihood in TongueTwister2.

This script does not use any of the C++ code. It was written from
Lunter et al. (2003), "An efficient algorithm for statistical multiple
alignment on arbitrary phylogenetic trees", J. Comput. Biol. 10:869-889.

theorem1(...)  Theorem 1 of the paper: the probability of the sequences,
               summed over every alignment. It is used here on a tree
               whose root is an unobserved node with two descendants, as
               in the paper.
chain(...)     The Markov chain of Appendix C, restricted to one alignment
               with its columns in a given order. This is the quantity that
               LikelihoodCalculator.cpp computes. It is used here on a tree
               rooted at a tip, which is how the C++ code holds a tree: the
               root is one of the observed sequences and has one descendant
               (see Tree.hpp).

Run it with

    python3 tkf91_reference.py

It makes seven checks, five on a three-taxon case, one on a two-taxon
case and one on gamma-distributed substitution rates, and then writes the
data files that the C++ tests read:

    toy3.json            every column-ordered alignment of the toy sequences,
                         one "word" per alignment
    toy3_reference.txt   the log of chain(...) for each of those alignments
    toy4.json            a four-taxon case in which most words lack one or
                         two of the taxa
    toy4_reference.txt   the log of chain(...) for each word of toy4.json,
                         on the tree of the taxa that the word has
    toy5.json            a five-taxon case for the test of the topology move
                         (that test needs no reference values)
    toy3_gamma_reference.txt, toy4_gamma_reference.txt
                         as toy3_reference.txt and toy4_reference.txt, with
                         gamma-distributed substitution rates. The first
                         lines give the shape parameter, the number of
                         categories and the rates of the categories.
    branch_factors_reference.txt
                         B, E, H and N of equation (1) for a grid of rates
                         and branch lengths, computed with 300 digits
    tiprobs_reference.txt
                         transition probabilities exp(Qt) of two
                         time-reversible rate matrices for branch lengths
                         from 1e-9 to 50, computed with 80 digits

The checks are:

  1. Theorem 1 gives the same value wherever the root is placed on the
     tree (the model is time reversible).
  2. On a tree rooted at a tip, the sum of chain(...) over all
     column-ordered alignments equals that value. This holds for every
     choice of the root tip and of the order of the descendants.
  3. The probability of a homology structure (the sum of chain(...) over
     the column orders of one alignment) does not depend on the root tip.
  4. Two alignments that differ only in the order of their columns can
     have different values of chain(...).
  5. The value of chain(...) for one alignment can change when the two
     descendants of a node are swapped, and when another tip is the root.

  6. With two taxa the sum of chain(...) over all column-ordered
     alignments also equals Theorem 1, and some of the alignments have
     probability zero: a column with a residue in the root tip only cannot
     be followed directly by a column with a residue in the other taxon
     only. (A link of the root sequence that is deleted has no
     descendants. One that leaves descendants is in the same column as
     its first descendant.) With three or more taxa no order of the
     columns has probability zero, because a link can be alive at an
     interior node without a residue below it.

  7. Gamma-distributed substitution rates (Yang 1994). A column of the
     alignment has the rate of one of K categories, each with probability
     1/K, and the rate multiplies the substitution rate of the column on
     every branch. The insertion and deletion rates do not change.
     (a) The rates of the categories for alpha = 0.5 and K = 4 are the
         published ones, and they have mean one.
     (b) chain(...) with the weight of every event averaged over the
         categories equals the average of chain(...) over every way of
         giving one category to each column.
     (c) The sum of chain(...) over all column-ordered alignments is the
         same for every root tip and order of the descendants, and so is
         the probability of every homology structure.

Checks 4 and 5 are the reason a state of the MCMC is a column-ordered
alignment (see UpdateAlignment.hpp), and the reason the C++ code fixes the
root tip and the order of the descendants by rule (see Tree.hpp).
"""
import itertools
import json
import math
import os
import random
from decimal import Decimal, localcontext


def branch_factors(lam, mu, t, digits=300):
    """B, E, H, N of equation (1) for one branch, as Decimals.

    The formulas are used exactly as printed in the paper. They subtract
    nearly equal numbers when the branch is short or lambda is close to mu,
    so the arithmetic is done with many more digits than a double holds."""
    with localcontext() as ctx:
        ctx.prec = digits
        lam, mu, t = Decimal(lam), Decimal(mu), Decimal(t)
        ex = ((lam - mu) * t).exp()
        beta = (1 - ex) / (mu - lam * ex)
        emt = (-mu * t).exp()
        B = lam * beta
        E = mu * beta
        H = emt * (1 - lam * beta)
        N = (1 - emt - mu * beta) * (1 - lam * beta)
        return B, E, H, N


def incomplete_gamma(a, x):
    """The regularized incomplete gamma function P(a, x): the probability
    that a gamma variable with shape a and rate 1 is less than x. By the
    series for x < a + 1 and by the continued fraction otherwise."""
    if x <= 0.0:
        return 0.0
    lead = math.exp(a * math.log(x) - x - math.lgamma(a))
    if x < a + 1.0:
        term = 1.0 / a
        total = term
        n = a
        while abs(term) > abs(total) * 1e-17:
            n += 1.0
            term *= x / n
            total += term
        return total * lead
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return 1.0 - lead * h


def gamma_rates(alpha, ncat):
    """The rates of ncat categories of equal probability for a gamma
    distribution with shape alpha and mean one (Yang 1994): each rate is
    the mean of the distribution over its category."""
    def cdf(q):
        return incomplete_gamma(alpha, alpha * q)

    cuts = [0.0]
    for i in range(1, ncat):
        target = i / ncat
        lo, hi = 0.0, 1.0
        while cdf(hi) < target:
            hi *= 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if cdf(mid) < target:
                lo = mid
            else:
                hi = mid
        cuts.append(0.5 * (lo + hi))
    # the mean over (q1, q2) of a gamma(alpha, alpha) variable, times the
    # probability of the category, is P(alpha + 1, alpha q2) - P(alpha + 1, alpha q1)
    upper = [incomplete_gamma(alpha + 1.0, alpha * q) for q in cuts[1:]] + [1.0]
    lower = [0.0] + upper[:-1]
    return [ncat * (u - l) for u, l in zip(upper, lower)]


def reversible_rate_matrix(rates, freqs):
    """The rate matrix with q_ij = r_ij pi_j, scaled so that the average
    rate is one, in exact decimal arithmetic. rates[i][j] (i < j) are the
    exchangeabilities and freqs the stationary frequencies, as floats; the
    floats are taken as the exact numbers they are. The caller sets the
    number of digits of the decimal context."""
    n = len(freqs)
    f = [Decimal(x) for x in freqs]
    Q = [[Decimal(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                Q[i][j] = Decimal(rates[min(i, j)][max(i, j)]) * f[j]
        Q[i][i] = -sum(Q[i][j] for j in range(n) if j != i)
    average = sum(f[i] * -Q[i][i] for i in range(n))
    return [[x / average for x in row] for row in Q]


def matrix_exponential(Q, t, digits=80):
    """exp(Q t) by the Taylor series with scaling and squaring, in decimal
    arithmetic with the given number of digits."""
    n = len(Q)
    with localcontext() as ctx:
        ctx.prec = digits
        A = [[x * Decimal(t) for x in row] for row in Q]
        norm = max(sum(abs(x) for x in row) for row in A)
        squarings = 0
        while norm > Decimal("0.5"):
            norm /= 2
            squarings += 1
        A = [[x / (2 ** squarings) for x in row] for row in A]

        def mul(X, Y):
            return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

        P = [[Decimal(1) if i == j else Decimal(0) for j in range(n)] for i in range(n)]
        term = [row[:] for row in P]
        for k in range(1, 200):
            term = [[x / k for x in row] for row in mul(term, A)]
            P = [[P[i][j] + term[i][j] for j in range(n)] for i in range(n)]
            if max(abs(x) for row in term for x in row) < Decimal(10) ** (-(digits - 5)):
                break
        for _ in range(squarings):
            P = mul(P, P)
        return P


def tiprobs_cases():
    """The two rate matrices of tiprobs_reference.txt: six states with
    ordinary frequencies, and twelve states whose frequencies differ by a
    factor of about 100,000, with some exchangeabilities equal to zero."""
    rng = random.Random(2003)
    cases = []
    for n, spread, zeros in ((6, 1.5, 0), (12, 11.5, 5)):
        raw = [math.exp(-spread * i / (n - 1.0)) * (0.5 + rng.random()) for i in range(n)]
        freqs = [x / sum(raw) for x in raw]
        rates = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                rates[i][j] = 0.05 + 3.0 * rng.random() ** 2
        for _ in range(zeros):
            i = rng.randrange(n - 1)
            j = rng.randrange(i + 1, n)
            rates[i][j] = 0.0
        cases.append((n, freqs, rates))
    return cases


TIPROBS_TIMES = [1e-9, 1e-6, 1e-3, 0.01, 0.1, 1.0, 10.0, 50.0]


class Tree:
    """A tree with the TKF91 quantities for each branch.

    shape is a leaf name or a pair (left, right) of shapes. Without
    root_tip the tree is shape itself: its root is an unobserved node with
    two descendants. With root_tip, the root is the tip of that name, and
    shape is its one descendant.

    Nodes are numbered in post-order: left subtree, right subtree, node
    (Appendix A.1 of the paper), so the root has the largest number. The
    length of the branch above a node is brlen[names of the tips below the
    node, sorted and joined by commas]. The substitution model is
    Jukes-Cantor on nstates states. rates lists the substitution rates of
    the rate categories; without it there is one category of rate one."""

    def __init__(self, shape, brlen, lam, mu, nstates, root_tip=None, rates=None):
        self.children, self.leafname, self.leafset = [], [], []

        def build(x):
            if isinstance(x, str):
                self.children.append([])
                self.leafname.append(x)
                self.leafset.append((x,))
            else:
                kids = [build(x[0]), build(x[1])]
                self.children.append(kids)
                self.leafname.append(None)
                self.leafset.append(tuple(sorted(self.leafset[kids[0]] + self.leafset[kids[1]])))
            return len(self.children) - 1

        top = build(shape)
        if root_tip is not None:
            self.children.append([top])
            self.leafname.append(root_tip)
            self.leafset.append(None)
        self.n = len(self.children)
        self.root = self.n - 1
        self.ns = nstates
        self.pi = [1.0 / nstates] * nstates
        # B, E, H, N of equation (1); at the root the branch is infinitely long
        # Pk[i][k] is the transition matrix of rate category k on the branch
        # above node i; P[i] is that of the first category
        self.rates = [1.0] if rates is None else list(rates)
        self.B, self.E, self.H, self.N, self.P, self.Pk = [], [], [], [], [], []
        for i in range(self.n):
            if i == self.root:
                B, E, H, N = lam / mu, 1.0, 0.0, 0.0
                Pk = [None] * len(self.rates)
            else:
                t = brlen[",".join(self.leafset[i])]
                B, E, H, N = (float(z) for z in branch_factors(lam, mu, t))
                Pk = []
                for rate in self.rates:
                    e = math.exp(-nstates * t * rate / (nstates - 1.0))
                    Pk.append([[(1.0 / nstates + (1 - 1.0 / nstates) * e) if a == g else (1 - e) / nstates
                                for g in range(nstates)] for a in range(nstates)])
            self.B.append(B)
            self.E.append(E)
            self.H.append(H)
            self.N.append(N)
            self.Pk.append(Pk)
            self.P.append(Pk[0])
        # the nodes with an observed sequence: every tip, the root tip included
        self.tips = [i for i in range(self.n) if self.leafname[i] is not None]
        self.sub = []
        for i in range(self.n):
            below = {i}
            for c in self.children[i]:
                below |= self.sub[c]
            self.sub.append(below)

    def immortal(self):
        """probability that the immortal link has no descendants: prod (1 - B_n)"""
        p = 1.0
        for n in range(self.n):
            p *= (1 - self.B[n])
        return p


# ---------------------------------------------------------------- Theorem 1

def theorem1(tr, seqs):
    """seqs: dict leaf name -> list of states. Returns P(sequences).
    For a tree whose root is an unobserved node with two descendants."""
    assert tr.leafname[tr.root] is None
    assert len(tr.rates) == 1, "Theorem 1 is used here without rate variation"
    leaves = tr.tips
    L = [len(seqs[tr.leafname[i]]) for i in leaves]
    k = len(leaves)
    A = range(tr.ns)

    def G(K, v):
        # G^v(root, -) at position K, by the post-order recursion of Theorem 1
        ga = [None] * tr.n
        gm = [None] * tr.n
        for n in range(tr.n):
            if not tr.children[n]:
                j = leaves.index(n)
                if v[j] == 1:
                    c = seqs[tr.leafname[n]][K[j] - 1]
                    ga[n] = [1.0 if a == c else 0.0 for a in A]
                    gm[n] = -tr.B[n] * tr.pi[c]
                else:
                    ga[n] = [0.0] * tr.ns
                    gm[n] = 1.0
            else:
                lft, rht = tr.children[n]

                def side(c, a):
                    return tr.E[c] * gm[c] + sum((tr.H[c] * tr.P[c][a][g] + tr.N[c] * tr.pi[g]) * ga[c][g] for g in A)

                ga[n] = [side(lft, a) * side(rht, a) for a in A]
                gm[n] = gm[lft] * gm[rht] - tr.B[n] * sum(tr.pi[g] * ga[n][g] for g in A)
        return gm[tr.root]

    zero = tuple([0] * k)
    G0 = G(zero, zero)          # does not depend on K
    P = {zero: tr.immortal() / G0}
    for K in itertools.product(*[range(x + 1) for x in L]):
        if K == zero:
            continue
        s = 0.0
        for v in itertools.product((0, 1), repeat=k):
            if v == zero or any(K[j] - v[j] < 0 for j in range(k)):
                continue
            s += -G(K, v) * P[tuple(K[j] - v[j] for j in range(k))]
        P[K] = s / G0
    return P[tuple(L)]


# ------------------------------------------------------- Appendix C chain

def events_for(tr, emit, chars, category=None):
    """All events that make the tips in emit, and only those, emit a residue.

    emit: frozenset of tip node numbers; chars: tip number -> state.
    Returns a list of (node where the link is born, set of nodes where it is
    alive, probability). With emit empty these are the silent events.

    The probability is computed with the transition matrices of the rate
    category that is given. Without a category it is the average over the
    categories: the column has each rate with the same probability.

    A tip is observed: a link is alive there exactly when the column has a
    residue there. This holds for the root tip too, so no link is born at
    the root tip unless the root sequence has a residue in the column."""
    A = range(tr.ns)
    out = []

    def alive_sets(n):
        # sets of alive nodes in the subtree of n, given that n is alive
        if tr.leafname[n] is not None and n not in emit:
            return []
        res = [frozenset([n])]
        for c in tr.children[n]:
            o = []
            if not (tr.sub[c] & emit):
                o.append(frozenset())
            o += alive_sets(c)
            res = [a | b for a in res for b in o]
        return res

    def W(n, alive, k):
        if tr.leafname[n] is not None:
            res = [1.0 if a == chars[n] else 0.0 for a in A]
        else:
            res = [1.0] * tr.ns
        for c in tr.children[n]:
            if c not in alive:
                res = [x * tr.E[c] for x in res]
            else:
                wc = W(c, alive, k)
                res = [res[a] * sum((tr.H[c] * tr.Pk[c][k][a][g] + tr.N[c] * tr.pi[g]) * wc[g] for g in A) for a in A]
        return res

    cats = range(len(tr.rates)) if category is None else [category]
    for r in range(tr.n):
        if emit - tr.sub[r]:
            continue
        for alive in alive_sets(r):
            p = 0.0
            for k in cats:
                w = W(r, alive, k)
                p += tr.B[r] * sum(tr.pi[a] * w[a] for a in A) / len(cats)
            out.append((r, alive, p))
    return out


def chain(tr, columns, categories=None):
    """Probability of one alignment with its columns in the given order.

    categories, if given, lists one rate category for each column, and the
    result is the probability given those categories. Without it every
    column has each of the categories with the same probability.

    columns: list of dict tip name -> state (only the tips with a residue
    in that column). The state of the chain is the set S of nodes at which
    a new link may be born; an event born at node r is legal when r is in S,
    and it replaces S by (S minus the subtree of r, minus the nodes that are
    unrelated to r and come before it) plus the nodes where the link is alive."""
    name2leaf = {tr.leafname[i]: i for i in tr.tips}

    def related(a, b):
        return a in tr.sub[b] or b in tr.sub[a]

    def step(S, ev):
        r, alive, _ = ev
        drop = tr.sub[r] | {n for n in S if (not related(n, r)) and n < r}
        return (S - drop) | alive

    silent = events_for(tr, frozenset(), {})

    def closure(dist):
        # add any number of silent events
        total = dict(dist)
        cur = dict(dist)
        for _ in range(100000):
            nxt = {}
            for S, a in cur.items():
                for ev in silent:
                    if ev[0] in S:
                        S2 = step(S, ev)
                        nxt[S2] = nxt.get(S2, 0.0) + a * ev[2]
            if not nxt:
                break
            add = sum(nxt.values())
            for S, a in nxt.items():
                total[S] = total.get(S, 0.0) + a
            if add < 1e-17 * sum(total.values()):
                break
            cur = nxt
        return total

    dist = closure({frozenset(range(tr.n)): tr.immortal()})
    for j, col in enumerate(columns):
        emit = frozenset(name2leaf[x] for x in col)
        chars = {name2leaf[x]: s for x, s in col.items()}
        evs = events_for(tr, emit, chars, None if categories is None else categories[j])
        nxt = {}
        for S, a in dist.items():
            for ev in evs:
                if ev[0] in S:
                    S2 = step(S, ev)
                    nxt[S2] = nxt.get(S2, 0.0) + a * ev[2]
        dist = closure(nxt)
    return sum(dist.values())


# ------------------------------------------------------------ alignments

def all_ordered_alignments(seqs, names):
    """every list of non-empty columns that spells out the sequences"""
    L = [len(seqs[x]) for x in names]
    k = len(names)
    res = []

    def rec(K, cols):
        if all(K[j] == L[j] for j in range(k)):
            res.append(list(cols))
            return
        for v in itertools.product((0, 1), repeat=k):
            if not any(v) or any(K[j] + v[j] > L[j] for j in range(k)):
                continue
            col = {names[j]: seqs[names[j]][K[j]] for j in range(k) if v[j]}
            cols.append(col)
            rec(tuple(K[j] + v[j] for j in range(k)), cols)
            cols.pop()

    rec(tuple([0] * k), [])
    return res


def colstr(cols, names):
    """an alignment as text: columns separated by |, one character per taxon"""
    return "|".join("".join(str(c[x]) if x in c else "-" for x in names) for c in cols)


def structure_key(cols, names):
    """the homology structure of an alignment: its set of columns, each given
    by the positions of its residues, so that column order does not matter"""
    pos = {x: 0 for x in names}
    key = []
    for c in cols:
        key.append(tuple(sorted((x, pos[x]) for x in c)))
        for x in c:
            pos[x] += 1
    return frozenset(key)


# ------------------------------------------------------- trees by rule

def tip_rooted(adj, taxa, names, lam, mu, nstates, root=None, swap=(), rates=None):
    """The tree for the taxa in taxa, as the C++ code holds it.

    adj describes the unrooted tree of all the taxa: node -> {neighbor:
    length of the branch between them}. Taxa that are not in taxa are
    removed, and a node left with two branches is taken out, its two
    branches becoming one. The tree is rooted at the taxon that comes
    first in names (or at root, if given), and the first descendant of a
    node is the one with the taxon that comes first in names below it.
    swap lists nodes (as sorted tuples of the taxa below them) whose
    descendants are put in the other order."""
    if root is None:
        root = min(taxa, key=names.index)
    brlen = {}

    def first(shape):
        return names.index(shape) if isinstance(shape, str) else min(first(x) for x in shape)

    def below(shape):
        return (shape,) if isinstance(shape, str) else tuple(sorted(below(shape[0]) + below(shape[1])))

    def build(node, parent):
        # returns (shape, length of the branch from the shape's top node up to parent)
        if node in names:
            return (node, adj[parent][node]) if node in taxa else None
        kids = [k for k in (build(nb, node) for nb in adj[node] if nb != parent) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            return (kids[0][0], kids[0][1] + adj[parent][node])
        kids.sort(key=lambda k: first(k[0]))
        for shape, length in kids:
            brlen[",".join(below(shape))] = length
        shape = (kids[0][0], kids[1][0])
        if below(shape) in swap:
            shape = (shape[1], shape[0])
        return (shape, adj[parent][node])

    (nb,) = adj[root]
    shape, length = build(nb, root)
    brlen[",".join(below(shape))] = length
    return Tree(shape, brlen, lam, mu, nstates, root_tip=root, rates=rates), brlen


# ------------------------------------------------------------------ main

# The three-taxon case. The unrooted tree has one interior node, x.
LAMBDA, MU, NSTATES = 0.6, 1.1, 4
ALPHA, NCAT = 0.5, 4        # gamma-distributed substitution rates, for check 7
NAMES = ["A", "B", "C"]
SEQS = {"A": [0, 1], "B": [1], "C": [2, 1]}
ADJ = {"A": {"x": 0.45}, "B": {"x": 0.35}, "C": {"x": 0.2},
       "x": {"A": 0.45, "B": 0.35, "C": 0.2}}
NEWICK = "(A,(B,C));"

# The four-taxon case. The unrooted tree is A and B on x, C and D on y.
NAMES4 = ["A", "B", "C", "D"]
ADJ4 = {"A": {"x": 0.3}, "B": {"x": 0.15}, "C": {"y": 0.25}, "D": {"y": 0.4},
        "x": {"A": 0.3, "B": 0.15, "y": 0.2}, "y": {"C": 0.25, "D": 0.4, "x": 0.2}}
NEWICK4 = "((A,B),(C,D));"
WORDS4 = [    # one alignment per word; a word has the taxa that are listed
    [{"A": 0, "B": 0, "C": 1, "D": 0}, {"A": 2, "C": 2, "D": 2}, {"B": 3}],
    [{"A": 1}, {"B": 1, "C": 1, "D": 3}, {"C": 0, "D": 0}],
    [{"B": 0, "C": 0, "D": 1}, {"D": 2}, {"B": 2, "C": 2}],
    [{"C": 3}, {"B": 0, "D": 0}, {"B": 1, "C": 1, "D": 1}],
    [{"A": 0, "C": 0, "D": 0}, {"A": 1}, {"C": 2, "D": 3}],
    [{"D": 1}, {"A": 0, "C": 0}, {"A": 3, "C": 3, "D": 3}],
    [{"A": 0, "B": 0, "D": 0}, {"B": 2}, {"A": 1, "D": 1}, {"D": 3}],
    [{"A": 2, "B": 2, "C": 1}, {"C": 0}, {"A": 3, "B": 3}],
    [{"A": 0, "B": 1}, {"B": 2}, {"A": 2}],
    [{"C": 0, "D": 0}, {"D": 1}, {"C": 3, "D": 3}],
    [{"A": 0, "D": 0}, {"A": 1, "D": 2}, {"A": 3}],
    [{"B": 2}, {"B": 1, "C": 1}, {"C": 0}],
    [{"B": 3, "D": 3}, {"D": 0}, {"B": 0}],
    [{"A": 1, "C": 1}, {"C": 2}, {"A": 0, "C": 0}],
]

# The five-taxon case, for the test of the topology move. The unrooted tree
# is A and B on x, C on y, D and E on z, with x joined to y and y to z.
NAMES5 = ["A", "B", "C", "D", "E"]
ADJ5 = {"A": {"x": 0.1}, "B": {"x": 0.08}, "C": {"y": 0.12}, "D": {"z": 0.1}, "E": {"z": 0.09},
        "x": {"A": 0.1, "B": 0.08, "y": 0.05}, "y": {"x": 0.05, "C": 0.12, "z": 0.07},
        "z": {"y": 0.07, "D": 0.1, "E": 0.09}}
NEWICK5 = "((A,B),(C,(D,E)));"
WORDS5 = [    # few words, so that the data leave several topologies with some probability
    [{"A": 0, "B": 0, "C": 1, "D": 1, "E": 1}, {"A": 2, "B": 2, "C": 2, "D": 3, "E": 3}, {"A": 1, "B": 3, "C": 1, "D": 3, "E": 1}],
    [{"B": 0, "C": 0, "D": 1, "E": 1}, {"B": 2, "C": 2, "D": 2, "E": 2}],
    [{"A": 1, "C": 3, "D": 1, "E": 3}, {"C": 0, "D": 0}],
    [{"A": 0, "B": 0, "D": 1}, {"B": 2}],
]


def write_json(path, names, newick, brlens, words):
    """words: list of (taxa of the word, alignment as a list of columns)"""
    head = {"Taxa": names, "NumberOfStates": NSTATES, "Tree": newick,
            "TestBrlens": brlens, "TestLambda": LAMBDA, "TestMu": MU}

    def word(i, taxa, cols):
        data = [{"Taxon": x, "Segments": [c.get(x, -1) for c in cols]} for x in names if x in taxa]
        return {"Name": f"w{i}", "Data": data}

    with open(path, "w") as f:
        f.write("{\n")
        for key, value in head.items():
            f.write(f' "{key}": {json.dumps(value)},\n')
        f.write(' "Words": [\n')
        f.write(",\n".join("  " + json.dumps(word(i, taxa, cols)) for i, (taxa, cols) in enumerate(words)))
        f.write("\n ]\n}\n")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    alns = all_ordered_alignments(SEQS, NAMES)
    print("column-ordered alignments:", len(alns))
    print("homology structures:      ", len({structure_key(a, NAMES) for a in alns}))
    ok = True

    print()
    print("Check 1: Theorem 1 does not depend on where the root is placed")
    placements = (
        ("on the branch to A, 0.2 from A  ", ("A", ("B", "C")), {"A": 0.2, "B": 0.35, "C": 0.2, "B,C": 0.25}),
        ("on the branch to A, 1e-10 from A", ("A", ("B", "C")), {"A": 1e-10, "B": 0.35, "C": 0.2, "B,C": 0.45 - 1e-10}),
        ("on the branch to B, 0.1 from B  ", ("B", ("A", "C")), {"B": 0.1, "A": 0.45, "C": 0.2, "A,C": 0.25}),
        ("on the branch to C, 0.15 from C ", ("C", ("A", "B")), {"C": 0.15, "A": 0.45, "B": 0.35, "A,B": 0.05}))
    th = [theorem1(Tree(shape, br, LAMBDA, MU, NSTATES), SEQS) for _, shape, br in placements]
    for (label, _, _), v in zip(placements, th):
        print(f"  root {label}  Theorem 1 = {v:.15e}")
    good = max(th) / min(th) - 1.0 < 1e-10
    ok = ok and good
    print("  the same value for every placement:", "PASS" if good else "FAIL")
    target = th[0]

    print()
    print("Check 2: on a tree rooted at a tip, the sum of chain over all alignments equals Theorem 1")
    trees = {}
    for root in NAMES:
        others = tuple(x for x in NAMES if x != root)
        for label, swap in ((f"({root},({others[0]},{others[1]}))", ()), (f"({root},({others[1]},{others[0]}))", (others,))):
            tr, _ = tip_rooted(ADJ, NAMES, NAMES, LAMBDA, MU, NSTATES, root=root, swap=swap)
            vals = {colstr(a, NAMES): chain(tr, a) for a in alns}
            trees[(root, bool(swap))] = vals
            tot = sum(vals.values())
            good = abs(tot / target - 1.0) < 1e-10
            ok = ok and good
            print(f"  root tip {root}, tree {label}   sum of chain = {tot:.15e}   {'PASS' if good else 'FAIL'}")
    tr1, brlen1 = tip_rooted(ADJ, NAMES, NAMES, LAMBDA, MU, NSTATES)     # the tree the C++ tests use
    ref = trees[("A", False)]

    print()
    print("Check 3: the probability of a homology structure does not depend on the root tip")

    def by_structure(vals):
        out = {}
        for a in alns:
            k = structure_key(a, NAMES)
            out[k] = out.get(k, 0.0) + vals[colstr(a, NAMES)]
        return out

    sa = by_structure(ref)
    for root in ("B", "C"):
        so = by_structure(trees[(root, False)])
        d = max(abs(sa[k] / so[k] - 1.0) for k in sa)
        good = d < 1e-10
        ok = ok and good
        print(f"  root tip A against root tip {root}: largest relative difference over {len(sa)} structures = {d:.1e}   {'PASS' if good else 'FAIL'}")

    print()
    print("Check 4: chain depends on the order of the columns")
    a1 = [{"A": 0, "B": 1}, {"A": 1}, {"C": 2}, {"C": 1}]
    a2 = [{"A": 0, "B": 1}, {"C": 2}, {"A": 1}, {"C": 1}]
    a3 = [{"A": 0, "B": 1}, {"C": 2}, {"C": 1}, {"A": 1}]
    same = len({structure_key(a, NAMES) for a in (a1, a2, a3)}) == 1
    vals = [math.log(ref[colstr(a, NAMES)]) for a in (a1, a2, a3)]
    for a, v in zip((a1, a2, a3), vals):
        print(f"  {colstr(a, NAMES):18s} ln chain = {v:.6f}")
    good = same and max(vals) - min(vals) > 1.0
    ok = ok and good
    print("  same homology structure, different values:", "PASS" if good else "FAIL")

    print()
    print("Check 5: chain depends on the order of the descendants and on the root tip")
    for label, other in (("B and C are swapped", trees[("A", True)]),
                         ("B is the root tip", trees[("B", False)]),
                         ("C is the root tip", trees[("C", False)])):
        ndiff = sum(1 for k in ref if abs(math.log(ref[k]) - math.log(other[k])) > 1e-9)
        good = ndiff > 0
        ok = ok and good
        print(f"  {ndiff} of {len(alns)} alignments change when {label}:", "PASS" if good else "FAIL")

    print()
    print("Check 6: two taxa")
    names2 = ["A", "B"]
    seqs2 = {"A": [0, 1], "B": [1, 2]}
    adj2 = {"A": {"B": 0.5}, "B": {"A": 0.5}}
    th2 = theorem1(Tree(("A", "B"), {"A": 0.2, "B": 0.3}, LAMBDA, MU, NSTATES), seqs2)
    alns2 = all_ordered_alignments(seqs2, names2)
    tr2, _ = tip_rooted(adj2, names2, names2, LAMBDA, MU, NSTATES)
    vals2 = [chain(tr2, a) for a in alns2]

    def root_then_other(cols):
        return any(list(cols[i]) == ["A"] and list(cols[i + 1]) == ["B"] for i in range(len(cols) - 1))

    good = abs(sum(vals2) / th2 - 1.0) < 1e-10
    ok = ok and good
    print(f"  Theorem 1 = {th2:.15e}   sum of chain = {sum(vals2):.15e}   {'PASS' if good else 'FAIL'}")
    good = all((v == 0.0) == root_then_other(a) for a, v in zip(alns2, vals2))
    ok = ok and good
    nzero = sum(1 for v in vals2 if v == 0.0)
    print(f"  {nzero} of {len(alns2)} alignments have probability zero, the ones in which a column")
    print("  with A only is followed directly by a column with B only:", "PASS" if good else "FAIL")

    print()
    print("Check 7: gamma-distributed substitution rates")
    rates = gamma_rates(ALPHA, NCAT)
    published = [0.0334, 0.2519, 0.8203, 2.8944]       # Yang (1994), alpha = 0.5, four categories
    good = (abs(sum(rates) / NCAT - 1.0) < 1e-12 and all(abs(r - q) < 5e-5 for r, q in zip(rates, published))
            and gamma_rates(3.7, 1) == [1.0])
    ok = ok and good
    print(f"  (a) rates for alpha = {ALPHA}, {NCAT} categories: " + " ".join(f"{r:.6f}" for r in rates) +
          f"   mean {sum(rates) / NCAT:.12f}   {'PASS' if good else 'FAIL'}")
    rates3 = gamma_rates(0.8, 3)
    tr3, _ = tip_rooted(ADJ, NAMES, NAMES, LAMBDA, MU, NSTATES, rates=rates3)
    worst = 0.0
    picks = [a for a in alns if len(a) == 5][:3] + [a for a in alns if len(a) == 3][:3]
    for a in picks:
        mixed = chain(tr3, a)
        brute = sum(chain(tr3, a, cats) for cats in itertools.product(range(3), repeat=len(a))) / 3 ** len(a)
        worst = max(worst, abs(mixed / brute - 1.0))
    good = worst < 1e-10
    ok = ok and good
    print(f"  (b) averaged events against every assignment of 3 categories to the columns, {len(picks)} alignments:"
          f" largest relative difference = {worst:.1e}   {'PASS' if good else 'FAIL'}")
    gtrees = {}
    for root in NAMES:
        others = tuple(x for x in NAMES if x != root)
        for swap in ((), (others,)):
            tr, _ = tip_rooted(ADJ, NAMES, NAMES, LAMBDA, MU, NSTATES, root=root, swap=swap, rates=rates)
            gtrees[(root, bool(swap))] = {colstr(a, NAMES): chain(tr, a) for a in alns}
    gref = gtrees[("A", False)]
    sums = [sum(v.values()) for v in gtrees.values()]
    ga = by_structure(gref)
    dmax = max(abs(ga[k] / by_structure(gtrees[(root, False)])[k] - 1.0) for root in ("B", "C") for k in ga)
    good = max(sums) / min(sums) - 1.0 < 1e-10 and dmax < 1e-10
    ok = ok and good
    print(f"  (c) sum of chain over all alignments = {sums[0]:.15e} for every root tip and order"
          f" (largest relative difference {max(sums) / min(sums) - 1.0:.1e});")
    print(f"      homology structures against root tips B and C: {dmax:.1e}   {'PASS' if good else 'FAIL'}")
    nchanged = sum(1 for k in ref if abs(math.log(ref[k]) - math.log(gref[k])) > 1e-6)
    print(f"      {nchanged} of {len(alns)} alignments have a different probability than without rate variation")

    def gamma_header(f):
        f.write("# Gamma-distributed substitution rates. The next lines are read by the tests.\n")
        f.write(f"#gamma alpha {ALPHA!r} categories {NCAT}\n")
        for k, r in enumerate(rates):
            f.write(f"#rate {k} {r:.17g}\n")

    # data for the C++ tests: every ordered alignment is one word
    write_json(os.path.join(here, "toy3.json"), NAMES, NEWICK, brlen1, [(NAMES, a) for a in alns])
    with open(os.path.join(here, "toy3_reference.txt"), "w") as f:
        f.write("# Written by tkf91_reference.py. Do not edit.\n")
        f.write("# One line per column-ordered alignment of the toy sequences, in the\n")
        f.write("# order of the words in toy3.json: the alignment (columns separated\n")
        f.write("# by |, taxa A B C within a column) and the log of its probability.\n")
        for a in alns:
            f.write(f"{colstr(a, NAMES)} {math.log(ref[colstr(a, NAMES)]):.15f}\n")

    with open(os.path.join(here, "toy3_gamma_reference.txt"), "w") as f:
        f.write("# Written by tkf91_reference.py. Do not edit.\n")
        f.write("# As toy3_reference.txt, with gamma-distributed substitution rates.\n")
        gamma_header(f)
        for a in alns:
            f.write(f"{colstr(a, NAMES)} {math.log(gref[colstr(a, NAMES)]):.15f}\n")

    # the four-taxon case: the words lack taxa, so each has its own tree
    _, brlen4 = tip_rooted(ADJ4, NAMES4, NAMES4, LAMBDA, MU, NSTATES)
    words4 = []
    with open(os.path.join(here, "toy4_reference.txt"), "w") as f:
        f.write("# Written by tkf91_reference.py. Do not edit.\n")
        f.write("# One line per word of toy4.json, in order: the taxa of the word, the\n")
        f.write("# tip its tree is rooted at, the alignment (columns separated by |,\n")
        f.write("# the taxa of the word within a column) and the log of its probability.\n")
        for cols in WORDS4:
            taxa = [x for x in NAMES4 if any(x in c for c in cols)]
            tr, _ = tip_rooted(ADJ4, taxa, NAMES4, LAMBDA, MU, NSTATES)
            words4.append((taxa, cols))
            assert chain(tr, cols) > 0.0, "choose test words with a probability greater than zero"
            f.write(f"{''.join(taxa)} {tr.leafname[tr.root]} {colstr(cols, taxa)} {math.log(chain(tr, cols)):.15f}\n")
    write_json(os.path.join(here, "toy4.json"), NAMES4, NEWICK4, brlen4, words4)
    with open(os.path.join(here, "toy4_gamma_reference.txt"), "w") as f:
        f.write("# Written by tkf91_reference.py. Do not edit.\n")
        f.write("# As toy4_reference.txt, with gamma-distributed substitution rates.\n")
        gamma_header(f)
        for cols in WORDS4:
            taxa = [x for x in NAMES4 if any(x in c for c in cols)]
            tr, _ = tip_rooted(ADJ4, taxa, NAMES4, LAMBDA, MU, NSTATES, rates=rates)
            f.write(f"{''.join(taxa)} {tr.leafname[tr.root]} {colstr(cols, taxa)} {math.log(chain(tr, cols)):.15f}\n")

    # the five-taxon case
    _, brlen5 = tip_rooted(ADJ5, NAMES5, NAMES5, LAMBDA, MU, NSTATES)
    words5 = []
    for cols in WORDS5:
        taxa = [x for x in NAMES5 if any(x in c for c in cols)]
        tr, _ = tip_rooted(ADJ5, taxa, NAMES5, LAMBDA, MU, NSTATES)
        assert chain(tr, cols) > 0.0, "choose test words with a probability greater than zero"
        words5.append((taxa, cols))
    write_json(os.path.join(here, "toy5.json"), NAMES5, NEWICK5, brlen5, words5)

    # reference values for the branch factors
    with open(os.path.join(here, "branch_factors_reference.txt"), "w") as f:
        f.write("# Written by tkf91_reference.py. Do not edit.\n")
        f.write("# lambda mu t, then B E H N of equation (1) of Lunter et al. (2003),\n")
        f.write("# computed with 300 digits.\n")
        for lam in (0.01, 0.6, 1.0, 5.0):
            for d in (1e-12, 1e-9, 1e-6, 1e-3, 0.05, 0.5, 3.0, 40.0):
                for t in (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 0.1, 0.35, 0.99, 1.0, 1.7, 3.0, 10.0):
                    mu = lam + d
                    vals = branch_factors(lam, mu, t)
                    f.write(f"{lam!r} {mu!r} {t!r} " + " ".join(f"{v:.20e}" for v in vals) + "\n")
    print()
    # transition probabilities of two time-reversible rate matrices
    worst_row, worst_balance, worst_semigroup = Decimal(0), Decimal(0), Decimal(0)
    with localcontext() as ctx:
        ctx.prec = 80
        with open(os.path.join(here, "tiprobs_reference.txt"), "w") as f:
            f.write("# Written by tkf91_reference.py. Do not edit.\n")
            f.write("# Transition probabilities exp(Qt) of time-reversible rate matrices, q_ij = r_ij pi_j,\n")
            f.write("# scaled to an average rate of one. Computed with 80 digits.\n")
            f.write("# matrix <number> <states> / freqs <number> pi_0 ... / rates <number> r_01 r_02 ... (i < j, by rows)\n")
            f.write("# P <number> <t> <row> p_row,0 p_row,1 ...\n")
            for m, (n, freqs, rates) in enumerate(tiprobs_cases()):
                f.write(f"matrix {m} {n}\n")
                f.write(f"freqs {m} " + " ".join(repr(x) for x in freqs) + "\n")
                f.write(f"rates {m} " + " ".join(repr(rates[i][j]) for i in range(n) for j in range(i + 1, n)) + "\n")
                Q = reversible_rate_matrix(rates, freqs)
                known = {}
                for t in TIPROBS_TIMES:
                    P = matrix_exponential(Q, t)
                    known[t] = P
                    for i in range(n):
                        f.write(f"P {m} {t!r} {i} " + " ".join(f"{float(x):.17e}" for x in P[i]) + "\n")
                        worst_row = max(worst_row, abs(sum(P[i]) - 1))
                        for j in range(n):
                            worst_balance = max(worst_balance, abs(Decimal(freqs[i]) * P[i][j] - Decimal(freqs[j]) * P[j][i]))
                # exp(Q 0.11) = exp(Q 0.1) exp(Q 0.01)
                both = matrix_exponential(Q, Decimal("0.1") + Decimal("0.01"))
                a = matrix_exponential(Q, Decimal("0.1"))
                b = matrix_exponential(Q, Decimal("0.01"))
                for i in range(n):
                    for j in range(n):
                        worst_semigroup = max(worst_semigroup, abs(both[i][j] - sum(a[i][k] * b[k][j] for k in range(n))))
    good = worst_row < Decimal("1e-60") and worst_balance < Decimal("1e-60") and worst_semigroup < Decimal("1e-60")
    ok = ok and good
    print()
    print("Transition probabilities for tiprobs_reference.txt")
    print(f"  rows sum to one within {float(worst_row):.1e}, pi_i p_ij = pi_j p_ji within {float(worst_balance):.1e},")
    print(f"  exp(Q 0.11) = exp(Q 0.1) exp(Q 0.01) within {float(worst_semigroup):.1e}   {'PASS' if good else 'FAIL'}")

    print("wrote toy3.json, toy4.json, toy5.json, the four reference files for toy3 and toy4,")
    print("branch_factors_reference.txt and tiprobs_reference.txt")
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
