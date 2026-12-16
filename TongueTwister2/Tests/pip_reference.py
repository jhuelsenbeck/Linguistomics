"""Independent reference for the likelihood of the Poisson Indel Process
(PIP) in TongueTwister2.

This script does not use any of the C++ code. It was written from
Bouchard-Cote and Jordan (2013), "Evolutionary inference via the Poisson
Indel Process", PNAS 110:1160-1166.

The process. Insertions arrive on the tree as a Poisson process with rate
lambda for each unit of branch length, whatever the length of the
sequence. The sequence at the root is that of the process at
stationarity, which is the same as insertions arriving at the root with
weight 1/mu. Each inserted character has a state drawn from the
stationary frequencies, is put at a place of the sequence chosen with the
same probability for each, changes state by the substitution model, and
is deleted at rate mu. The number of characters ever inserted is Poisson
with mean nu = lambda * (tree length + 1/mu), and each of them makes one
column of the alignment, independently. A column in which no tip has a
residue is not seen.

An alignment here is a list of columns in an order, as in the rest of
TongueTwister2. Its probability is

    nu^n * exp(-nu * (1 - p0)) / n! * product over the columns of p(c)

for n columns, where p(c) is the probability that one inserted character
makes column c, and p0 that it makes the column with no residue. The
order of the columns does not change the value, which is not so under
TKF91.

Three functions compute p(c):

column_by_definition(...)   from the description above: a sum over where
                            the character is inserted (the root, or a
                            place on a branch, by numerical integration
                            along the branch) and over every assignment
                            of a state or "deleted" to the nodes below.
column_by_recursion(...)    the algorithm of the paper: one pass up the
                            tree, with the probability of survival on a
                            branch in closed form. This is what the C++
                            code does.
simulate(...)               draws sequences from the process itself, with
                            the characters kept in their places, and is
                            compared with the two functions above.

Run it with

    python3 pip_reference.py

It makes seven checks and then writes the files that the C++ tests read:

    toy3_pip_reference.txt, toy4_pip_reference.txt
                         the log of the probability of each alignment of
                         toy3.json and toy4.json (which tkf91_reference.py
                         writes) under PIP, with the same rates
    toy3_pip_gamma_reference.txt, toy4_pip_gamma_reference.txt
                         the same with gamma-distributed substitution
                         rates

The checks are:

  1. The two ways to compute p(c) agree, for every column of three and
     four taxa, with and without missing taxa.
  2. The probabilities of all the columns, the one with no residue
     included, sum to one.
  3. p(c) does not depend on where the tree is rooted: at any tip or at
     an interior node.
  4. With two taxa p(c) has a simple closed form.
  5. The probability of an alignment does not depend on the order of its
     columns, and the sum over every alignment of up to a number of
     columns is the Poisson probability of that many columns or fewer.
  6. Sequences drawn from the process have each set of homologous
     residues (a homology structure, with its states) as often as the
     sum of the probabilities of the column-ordered alignments that show
     it. This is the check of the factor 1/n!.
  7. Gamma-distributed substitution rates: a column has the rate of one
     category, which multiplies its substitution rate on every branch.
     The deletion rate does not change. The probability of the column
     with no residue is the same with and without rate variation.
"""
import itertools
import math
import os
import random

from tkf91_reference import (ADJ, ADJ4, ALPHA, LAMBDA, MU, NAMES, NAMES4, NCAT, NSTATES, SEQS, WORDS4,
                             all_ordered_alignments, colstr, gamma_rates, structure_key)

GAP = -1


# ------------------------------------------------------------------ trees

def pruned(adj, names, taxa):
    """The unrooted tree with only the taxa in taxa: the others are taken
    off, and a node left with two branches is taken out, its two branches
    becoming one."""
    adj = {a: dict(b) for a, b in adj.items()}
    changed = True
    while changed:
        changed = False
        for node in list(adj):
            is_tip = node in names
            if (is_tip and node not in taxa) or (not is_tip and len(adj[node]) == 1):
                for nb in adj[node]:
                    del adj[nb][node]
                del adj[node]
                changed = True
            elif not is_tip and len(adj[node]) == 2:
                (a, la), (b, lb) = adj[node].items()
                del adj[a][node], adj[b][node], adj[node]
                adj[a][b] = adj[b][a] = la + lb
                changed = True
    return adj


class Rooted:
    """An unrooted tree (node -> {neighbor: length}) rooted at one of its
    nodes, a tip or an interior node. order lists the nodes with every
    node after the nodes below it."""

    def __init__(self, adj, names, root):
        self.root = root
        self.children, self.length, self.order = {}, {}, []
        self.tips = [x for x in adj if x in names]

        def build(node, parent):
            self.children[node] = [nb for nb in adj[node] if nb != parent]
            for c in self.children[node]:
                self.length[c] = adj[node][c]
                build(c, node)
            self.order.append(node)

        build(root, None)
        self.tree_length = sum(self.length.values())

    def below(self, node):
        out = [node]
        for c in self.children[node]:
            out += self.below(c)
        return out


# ------------------------------------------------------- substitution model

def jc(t, ns):
    """Jukes-Cantor on ns states: a character leaves its state at rate one"""
    e = math.exp(-ns * t / (ns - 1.0))
    return [[(1.0 / ns + (1.0 - 1.0 / ns) * e) if a == b else (1.0 - e) / ns for b in range(ns)] for a in range(ns)]


def with_deletion(t, mu, ns, rate):
    """Transition probabilities over a time t of a character that changes
    state at the given rate and is deleted at rate mu. The last state is
    "deleted", which is never left."""
    P = jc(t * rate, ns)
    alive = math.exp(-mu * t)
    M = [[alive * P[a][b] for b in range(ns)] + [1.0 - alive] for a in range(ns)]
    M.append([0.0] * ns + [1.0])
    return M


# ------------------------------------------------- p(c), from the definition

def gauss_legendre(n):
    """nodes and weights on (0, 1)"""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        xs.append(0.5 * (x + 1.0))
        ws.append(1.0 / ((1.0 - x * x) * dp * dp))
    return xs, ws


GL_X, GL_W = gauss_legendre(48)


def pattern_below(tr, node, state, col, mu, ns, rate):
    """The probability of what the column shows at the tips at and below
    node, given the state of the character at node (ns for "deleted"):
    a sum over every assignment of a state or "deleted" to the nodes
    below node."""
    nodes = tr.below(node)
    inner = nodes[1:]
    M = {v: with_deletion(tr.length[v], mu, ns, rate) for v in inner}
    parent = {c: v for v in nodes for c in tr.children[v]}

    def shows(v, s):
        if v not in tr.tips:
            return True
        return (col.get(v, GAP) == GAP) == (s == ns) and (s == ns or col[v] == s)

    if not shows(node, state):
        return 0.0
    total = 0.0
    for assignment in itertools.product(range(ns + 1), repeat=len(inner)):
        at = dict(zip(inner, assignment))
        at[node] = state
        p = 1.0
        for v in inner:
            if not shows(v, at[v]):
                p = 0.0
                break
            p *= M[v][at[parent[v]]][at[v]]
        total += p
    return total


def column_by_definition(tr, col, lam, mu, ns, rate=1.0):
    """The probability that one inserted character makes the column col
    (tip -> state; a tip that is not in col has no residue)."""
    pi = 1.0 / ns
    weight = tr.tree_length + 1.0 / mu
    total = 0.0
    for v in tr.order:
        elsewhere = [x for x in tr.tips if x not in tr.below(v)]
        if any(col.get(x, GAP) != GAP for x in elsewhere):
            continue            # a residue that does not descend from a character inserted here
        if v == tr.root:
            total += (1.0 / mu) / weight * sum(pi * pattern_below(tr, v, s, col, mu, ns, rate) for s in range(ns))
            continue
        # inserted on the branch above v, a time s before v
        b = tr.length[v]
        below = [pattern_below(tr, v, s, col, mu, ns, rate) for s in range(ns + 1)]
        integral = 0.0
        for x, w in zip(GL_X, GL_W):
            M = with_deletion(x * b, mu, ns, rate)
            integral += w * sum(pi * M[s0][s1] * below[s1] for s0 in range(ns) for s1 in range(ns + 1))
        total += b / weight * integral
    return total


# --------------------------------------------- p(c), by the paper's recursion

def column_by_recursion(tr, col, lam, mu, ns, rate=1.0):
    pi = 1.0 / ns
    weight = tr.tree_length + 1.0 / mu
    residues = [x for x in tr.tips if col.get(x, GAP) != GAP]
    partial = {}        # node -> the probability of the tips at and below it, for each state of the node
    for v in tr.order:
        L = [1.0] * (ns + 1)
        for c in tr.children[v]:
            M = with_deletion(tr.length[c], mu, ns, rate)
            for s in range(ns + 1):
                L[s] *= sum(M[s][s1] * partial[c][s1] for s1 in range(ns + 1))
        if v in tr.tips:
            seen = col.get(v, GAP)
            for s in range(ns + 1):
                if (s if s < ns else GAP) != seen:
                    L[s] = 0.0
        partial[v] = L
    total = 0.0
    for v in tr.order:
        under = tr.below(v)
        if any(x not in under for x in residues):
            continue
        if v == tr.root:
            iota, beta = (1.0 / mu) / weight, 1.0
        else:
            b = tr.length[v]
            iota, beta = b / weight, (1.0 - math.exp(-mu * b)) / (mu * b)
        present = sum(pi * partial[v][s] for s in range(ns))
        # (a character deleted on the branch it was inserted on shows no residue anywhere)
        total += iota * (beta * present + ((1.0 - beta) if not residues else 0.0))
    return total


def column(tr, col, lam, mu, ns, rates=(1.0,), how=column_by_recursion):
    """p(c) with one rate category for the column, each with the same probability"""
    return sum(how(tr, col, lam, mu, ns, r) for r in rates) / len(rates)


def alignment(tr, cols, lam, mu, ns, rates=(1.0,), how=column_by_recursion):
    """The probability of a column-ordered alignment"""
    nu = lam * (tr.tree_length + 1.0 / mu)
    p0 = column(tr, {}, lam, mu, ns, rates, how)
    p = math.exp(-nu * (1.0 - p0))
    for i, c in enumerate(cols):
        p *= nu * column(tr, c, lam, mu, ns, rates, how) / (i + 1)
    return p


def all_columns(tips, ns):
    for v in itertools.product([GAP] + list(range(ns)), repeat=len(tips)):
        yield {x: s for x, s in zip(tips, v) if s != GAP}


# -------------------------------------------------------------- simulation

def simulate(adj, names, start, lam, mu, ns, rng):
    """One draw of the sequences at the tips. The process starts at the
    node start with a sequence at stationarity. A sequence is a list of
    (character, state); a character keeps its number from its insertion
    on, so that residues of the same character are known to be homologous."""
    counter = itertools.count()
    n = 0
    L = math.exp(-lam / mu)         # Poisson(lam/mu) characters, by multiplying uniforms
    p = rng.random()
    while p > L:
        n += 1
        p *= rng.random()
    first = [(next(counter), rng.randrange(ns)) for _ in range(n)]
    tips = {}

    def along(seq, t):
        seq = list(seq)
        while True:
            total = lam + len(seq) * (mu + 1.0)
            t -= rng.expovariate(total)
            if t < 0.0:
                return seq
            u = rng.random() * total
            if u < lam:
                seq.insert(rng.randrange(len(seq) + 1), (next(counter), rng.randrange(ns)))
            else:
                i = rng.randrange(len(seq))
                if rng.random() * (mu + 1.0) < mu:
                    del seq[i]
                else:
                    seq[i] = (seq[i][0], rng.choice([s for s in range(ns) if s != seq[i][1]]))

    def visit(node, parent, seq):
        if node in names:
            tips[node] = seq
        for nb, length in adj[node].items():
            if nb != parent:
                visit(nb, node, along(seq, length))

    visit(start, None, first)
    return tips


def outcome_of_draw(tips, names):
    """the homology structure of a draw, with the states: a set of columns,
    each the (taxon, place in its sequence, state) of its residues"""
    cols = {}
    for x in names:
        for place, (character, state) in enumerate(tips[x]):
            cols.setdefault(character, []).append((x, place, state))
    return frozenset(tuple(sorted(c)) for c in cols.values())


def outcome_of_alignment(cols, names):
    place = {x: 0 for x in names}
    out = []
    for c in cols:
        out.append(tuple(sorted((x, place[x], c[x]) for x in c)))
        for x in c:
            place[x] += 1
    return frozenset(out)


# ------------------------------------------------------------------- main

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ok = True
    lam, mu, ns = LAMBDA, MU, NSTATES

    def report(good, text):
        nonlocal ok
        ok = ok and good
        print(f"  {text}   {'PASS' if good else 'FAIL'}")

    print("Check 1: p(c) from the definition and by the recursion")
    worst, count = 0.0, 0
    cases = [(ADJ, NAMES, NAMES, root) for root in NAMES + ["x"]]
    cases += [(ADJ4, NAMES4, taxa, taxa[0]) for taxa in (NAMES4, ["A", "B", "C"], ["B", "C", "D"], ["A", "D"])]
    cases += [(ADJ4, NAMES4, NAMES4, "y")]
    for adj, names, taxa, root in cases:
        tr = Rooted(pruned(adj, names, taxa), names, root)
        for small in ((2, 0.4, 1.3), (ns, lam, mu)) if len(taxa) < 4 else ((2, lam, mu),):
            for col in all_columns(tr.tips, small[0]):
                a = column_by_definition(tr, col, small[1], small[2], small[0])
                b = column_by_recursion(tr, col, small[1], small[2], small[0])
                worst = max(worst, abs(a / b - 1.0))
                count += 1
    report(worst < 1e-10, f"{count} columns on {len(cases)} trees, largest relative difference {worst:.1e}")

    print()
    print("Check 2: the probabilities of all columns sum to one")
    for adj, names, taxa in ((ADJ, NAMES, NAMES), (ADJ4, NAMES4, NAMES4), (ADJ4, NAMES4, ["A", "C", "D"])):
        tr = Rooted(pruned(adj, names, taxa), names, taxa[0])
        total = sum(column_by_recursion(tr, col, lam, mu, ns) for col in all_columns(tr.tips, ns))
        report(abs(total - 1.0) < 1e-12, f"taxa {''.join(taxa)}: sum over {(ns + 1) ** len(taxa)} columns = {total:.15f}")

    print()
    print("Check 3: p(c) does not depend on where the tree is rooted")
    for adj, names, roots in ((ADJ, NAMES, NAMES + ["x"]), (ADJ4, NAMES4, NAMES4 + ["x", "y"])):
        trees = [Rooted(adj, names, root) for root in roots]
        worst = 0.0
        for col in all_columns(names, ns):
            values = [column_by_recursion(tr, col, lam, mu, ns) for tr in trees]
            worst = max(worst, max(values) / min(values) - 1.0)
        report(worst < 1e-10, f"{len(names)} taxa, roots {' '.join(roots)}: largest relative difference {worst:.1e}")

    print()
    print("Check 4: two taxa, against the closed form")
    t = 0.37
    two = Rooted({"A": {"B": t}, "B": {"A": t}}, ["A", "B"], "A")
    weight = t + 1.0 / mu
    P = jc(t, ns)
    worst = 0.0
    for col in all_columns(["A", "B"], ns):
        if "A" in col and "B" in col:
            exact = (1.0 / mu) / weight / ns * math.exp(-mu * t) * P[col["A"]][col["B"]]
        elif col:
            exact = (1.0 - math.exp(-mu * t)) / (mu * weight * ns)
        else:
            exact = (t - (1.0 - math.exp(-mu * t)) / mu) / weight
        worst = max(worst, abs(column_by_recursion(two, col, lam, mu, ns) / exact - 1.0))
    report(worst < 1e-12, f"largest relative difference {worst:.1e}")

    print()
    print("Check 5: the order of the columns, and the sum over the alignments")
    tr3 = Rooted(ADJ, NAMES, "A")
    alns = all_ordered_alignments(SEQS, NAMES)
    by_columns = {}
    for a in alns:
        by_columns.setdefault(tuple(sorted(colstr([c], NAMES) for c in a)), []).append(alignment(tr3, a, lam, mu, ns))
    spread = max(max(v) / min(v) - 1.0 for v in by_columns.values())
    report(spread < 1e-12, f"{len(alns)} alignments of the toy sequences, {len(by_columns)} different sets of columns: "
                           f"the same value for every order (largest difference {spread:.1e})")
    ns2 = 2
    nu = lam * (tr3.tree_length + 1.0 / mu)
    p0 = column_by_recursion(tr3, {}, lam, mu, ns2)
    seen = [c for c in all_columns(NAMES, ns2) if c]
    for most in (1, 2, 3):
        total = sum(alignment(tr3, list(cols), lam, mu, ns2) for n in range(most + 1) for cols in itertools.product(seen, repeat=n))
        m = nu * (1.0 - p0)
        poisson = sum(math.exp(-m) * m ** n / math.factorial(n) for n in range(most + 1))
        report(abs(total / poisson - 1.0) < 1e-12, f"every alignment of up to {most} columns (two states): {total:.12f}, Poisson {poisson:.12f}")

    print()
    print("Check 6: sequences drawn from the process")
    rng = random.Random(20261215)
    draws = 400000
    for label, adj, names, start in (("three taxa, from the interior node", ADJ, NAMES, "x"), ("three taxa, from tip B", ADJ, NAMES, "B"),
                                     ("four taxa, from the interior node y", ADJ4, NAMES4, "y")):
        tr = Rooted(adj, names, names[0])
        counts = {}
        for _ in range(draws):
            key = outcome_of_draw(simulate(adj, names, start, lam, mu, ns2, rng), names)
            counts[key] = counts.get(key, 0) + 1
        frequent = sorted(counts.items(), key=lambda kv: -kv[1])[:60]
        chi, worst_z = 0.0, 0.0
        for key, seen_count in frequent:
            seqs = {x: [s for _, _, s in sorted((place, 0, state) for col in key for (y, place, state) in col if y == x)] for x in names}
            p = sum(alignment(tr, a, lam, mu, ns2) for a in all_ordered_alignments(seqs, names) if outcome_of_alignment(a, names) == key)
            expected = p * draws
            z = (seen_count - expected) / math.sqrt(expected * (1.0 - p))
            chi += z * z
            worst_z = max(worst_z, abs(z))
        # (60 outcomes: a chi-square of 60 on average, above 100 once in a thousand times)
        report(chi < 100.0 and worst_z < 4.5, f"{label}: {draws} draws, {len(counts)} outcomes; the 60 most frequent: chi-square {chi:.1f}, largest |z| {worst_z:.2f}")
        lengths = sum(sum(len(col) for col in key) * n for key, n in counts.items()) / draws / len(names)
        report(abs(lengths - lam / mu) < 0.01, f"    mean length of a sequence {lengths:.4f}, lambda/mu = {lam / mu:.4f}")

    print()
    print("Check 7: gamma-distributed substitution rates")
    rates = gamma_rates(ALPHA, NCAT)
    worst, changed = 0.0, 0
    for col in all_columns(NAMES, ns):
        plain = column(tr3, col, lam, mu, ns)
        gamma = column(tr3, col, lam, mu, ns, rates)
        by_def = column(tr3, col, lam, mu, ns, rates, how=column_by_definition)
        worst = max(worst, abs(gamma / by_def - 1.0))
        changed += abs(gamma / plain - 1.0) > 1e-6
    report(worst < 1e-10, f"from the definition and by the recursion: largest relative difference {worst:.1e}")
    total = sum(column(tr3, col, lam, mu, ns, rates) for col in all_columns(NAMES, ns))
    report(abs(total - 1.0) < 1e-12, f"sum over the columns = {total:.15f}")
    same = abs(column(tr3, {}, lam, mu, ns, rates) / column(tr3, {}, lam, mu, ns) - 1.0)
    report(same < 1e-13, f"the column with no residue is as without rate variation; {changed} of {(ns + 1) ** 3} columns are not")

    # ---- the files for the C++ tests
    def write(name, lines, gamma):
        with open(os.path.join(here, name), "w") as f:
            f.write("# Written by pip_reference.py. Do not edit.\n")
            for line in lines[0]:
                f.write(f"# {line}\n")
            if gamma:
                f.write("# Gamma-distributed substitution rates. The next lines are read by the tests.\n")
                f.write(f"#gamma alpha {ALPHA!r} categories {NCAT}\n")
                for k, r in enumerate(rates):
                    f.write(f"#rate {k} {r:.17g}\n")
            for line in lines[1]:
                f.write(line + "\n")

    for gamma, tag in ((False, ""), (True, "_gamma")):
        use = rates if gamma else (1.0,)
        head3 = ["One line per column-ordered alignment of the toy sequences, in the", "order of the words in toy3.json: the alignment (columns separated",
                 "by |, taxa A B C within a column) and the log of its probability", "under the Poisson Indel Process."]
        write(f"toy3_pip{tag}_reference.txt", (head3, [f"{colstr(a, NAMES)} {math.log(alignment(tr3, a, lam, mu, ns, use)):.15f}" for a in alns]), gamma)
        head4 = ["One line per word of toy4.json, in order: the taxa of the word, the", "tip its tree is rooted at, the alignment (columns separated by |,",
                 "the taxa of the word within a column) and the log of its probability", "under the Poisson Indel Process."]
        lines4 = []
        for cols in WORDS4:
            taxa = [x for x in NAMES4 if any(x in c for c in cols)]
            tr = Rooted(pruned(ADJ4, NAMES4, taxa), NAMES4, taxa[0])
            lines4.append(f"{''.join(taxa)} {taxa[0]} {colstr(cols, taxa)} {math.log(alignment(tr, cols, lam, mu, ns, use)):.15f}")
        write(f"toy4_pip{tag}_reference.txt", (head4, lines4), gamma)

    print()
    print("All checks passed." if ok else "SOME CHECKS FAILED.")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
