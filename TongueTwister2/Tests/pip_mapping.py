#!/usr/bin/env python3
"""Reference values for the stochastic mapping of the Poisson Indel Process.

A history of a word under PIP is, for every character, where it was
inserted (at the root, or at a time on a branch), its state at every node
it reaches, where it was deleted, and its substitutions. The tree is
rooted at a tip, the first taxon of the word, as the program holds it; the
sequence at that tip is at stationarity and the process runs away from it.

Given the alignment the characters are independent. For a column, the
part of a history that this file calls its pattern is the set of nodes at
which the character is present, each with its state. The topmost of them
is the node above which the character was inserted (or the root). The
probability of a pattern is

    iota(v) beta(v) pi(s_v)  *  product over the branches below v of
                                p(state at the lower end | state at the upper end)

divided by the probability of the column, where the lower end of a branch
is a state (the character survives, e^{-mu b} P_b(s, s')) or "deleted"
(1 - e^{-mu b}), and below "deleted" everything is "deleted". iota and beta
are as in pip_reference.py. With gamma-distributed rates the numerator and
the denominator are averages over the rate categories.

The characters that reach no tip are not in the alignment. Their number
is Poisson; the expected number inserted on the branch above a node v is

    nu iota(v) (1 - beta(v))            deleted on that branch ("hidden")
    nu iota(v) beta(v) none(v)          present at v, with no residue below

with none(v) the probability that a character at v leaves no residue at a
tip (zero when v is a tip).

simulate_history(...) draws a word from the process itself and keeps the
whole history. The checks compare the formulas above with what it draws.

Run it with

    python3 pip_mapping.py

It makes four checks and then writes, for the C++ tests of the mapper,

    toy3_pip_patterns.txt, toy4_pip_patterns.txt
    toy3_pip_gamma_patterns.txt, toy4_pip_gamma_patterns.txt
                         for every column of every word of toy3.json and
                         toy4.json, every pattern with its probability,
                         and for every word the expected numbers of
                         characters that reach no tip
    pip_histories.json   300 words of four taxa drawn from the process
                         with a tip as the root, each with its alignment
                         and with seven counts of its true history
"""
import itertools
import json
import math
import os
import random

import pip_reference as P
from tkf91_reference import (ADJ, ADJ4, ALPHA, LAMBDA, MU, NAMES, NAMES4, NCAT, NEWICK4, NSTATES, SEQS, WORDS4,
                             all_ordered_alignments, colstr, gamma_rates)

COUNTS = ["insertions", "deletions", "substitutions", "hidden", "silent", "insertionTimes", "deletionTimes"]


def labels(tr, names):
    """the name of a node: the tips at and below it, sorted, with commas
    (the root tip is named by itself, as the C++ tests name it)"""
    lab = {}
    for node in tr.order:
        if node in names:
            lab[node] = node
        else:
            lab[node] = ",".join(sorted(x for x in tr.below(node) if x in names))
    return lab


def none_below(tr, names, mu):
    """none[v]: a character at v leaves no residue at a tip"""
    none = {}
    for node in tr.order:
        if node in names:
            none[node] = 0.0
        else:
            p = 1.0
            for c in tr.children[node]:
                s = math.exp(-mu * tr.length[c])
                p *= (1.0 - s) + s * none[c]
            none[node] = p
    return none


def iota_beta(tr, mu):
    weight = tr.tree_length + 1.0 / mu
    iota, beta = {}, {}
    for node in tr.order:
        if node == tr.root:
            iota[node], beta[node] = (1.0 / mu) / weight, 1.0
        else:
            b = tr.length[node]
            iota[node], beta[node] = b / weight, (1.0 - math.exp(-mu * b)) / (mu * b)
    return iota, beta


def patterns(tr, names, col, lam, mu, ns, rates=(1.0,)):
    """every pattern of the column with its probability: {pattern: p},
    a pattern being a frozenset of (node, state)"""
    iota, beta = iota_beta(tr, mu)
    residues = set(col)
    total = {}
    for rate in rates:
        tp = {c: P.jc(tr.length[c] * rate, ns) for c in tr.length}

        def below(node, state):
            """the ways the character, with this state at the node, is at the nodes below it"""
            ways = [({node: state}, 1.0)]
            for c in tr.children[node]:
                alive = math.exp(-mu * tr.length[c])
                tips_below = [x for x in tr.below(c) if x in names]
                options = []
                if not any(x in residues for x in tips_below):
                    options.append(({}, 1.0 - alive))
                if c in names:
                    if c in residues:
                        options.append(({c: col[c]}, alive * tp[c][state][col[c]]))
                else:
                    for s in range(ns):
                        for sub, p in below(c, s):
                            options.append((sub, alive * tp[c][state][s] * p))
                ways = [({**a, **b}, p * q) for a, p in ways for b, q in options if q > 0.0]
            return ways

        for v in tr.order:
            if not residues <= set(x for x in tr.below(v) if x in names):
                continue
            if v in names and v not in residues:
                continue
            states = [col[v]] if v in names else range(ns)
            for s in states:
                for assignment, p in below(v, s):
                    if set(x for x in assignment if x in names) != residues:
                        continue
                    key = frozenset(assignment.items())
                    total[key] = total.get(key, 0.0) + iota[v] * beta[v] * (1.0 / ns) * p / len(rates)
    return total


def silent_expectations(tr, names, lam, mu):
    """the expected numbers of characters that reach no tip, by the node
    above which they are inserted: {node: (hidden, present at the node)}"""
    iota, beta = iota_beta(tr, mu)
    none = none_below(tr, names, mu)
    nu = lam * (tr.tree_length + 1.0 / mu)
    return {v: (nu * iota[v] * (1.0 - beta[v]), nu * iota[v] * beta[v] * none[v]) for v in tr.order if v != tr.root}


# ---------------------------------------------------------------- simulation

def simulate_history(adj, names, root, lam, mu, ns, rng):
    """One word drawn from the process that starts at the node root, with
    its history. Returns the sequences at the tips (lists of (character,
    state)) and the characters: {character: {"nodes": {node: state},
    "born": (node below the branch, time) or None, "died": a list of the
    same, one for every branch the character is deleted on,
    "substitutions": n}}."""
    counter = itertools.count()
    chars = {}

    def new(state, born):
        c = next(counter)
        chars[c] = {"nodes": {}, "born": born, "died": [], "substitutions": 0}
        return [c, state]

    n, limit, p = 0, math.exp(-lam / mu), rng.random()
    while p > limit:
        n += 1
        p *= rng.random()
    first = [new(rng.randrange(ns), None) for _ in range(n)]
    tips = {}

    def along(seq, length, child):
        seq = [list(x) for x in seq]
        t = 0.0
        while True:
            total = lam + len(seq) * (mu + 1.0)
            t += rng.expovariate(total)
            if t > length:
                return seq
            u = rng.random() * total
            if u < lam:
                seq.insert(rng.randrange(len(seq) + 1), new(rng.randrange(ns), (child, t)))
            else:
                i = rng.randrange(len(seq))
                if rng.random() * (mu + 1.0) < mu:
                    chars[seq[i][0]]["died"].append((child, t))
                    del seq[i]
                else:
                    seq[i][1] = rng.choice([s for s in range(ns) if s != seq[i][1]])
                    chars[seq[i][0]]["substitutions"] += 1

    def visit(node, parent, seq):
        for c, s in seq:
            chars[c]["nodes"][node] = s
        if node in names:
            tips[node] = [(c, s) for c, s in seq]
        for nb, length in adj[node].items():
            if nb != parent:
                visit(nb, node, along(seq, length, nb))

    visit(root, None, first)
    return tips, chars


def counts_of(chars, names):
    """the seven counts of a history (COUNTS)"""
    out = dict.fromkeys(COUNTS, 0.0)
    for ch in chars.values():
        out["substitutions"] += ch["substitutions"]
        if ch["born"] is not None:
            out["insertions"] += 1
            out["insertionTimes"] += ch["born"][1]
        for _, t in ch["died"]:
            out["deletions"] += 1
            out["deletionTimes"] += t
        if not ch["nodes"]:
            out["hidden"] += 1
        if not any(x in names for x in ch["nodes"]):
            out["silent"] += 1
    return out


def columns_in_order(tips, names):
    """the characters at the tips in an order that keeps every sequence in order"""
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
    return order


# ---------------------------------------------------------------------- main

def pattern_text(key, lab):
    return "|".join(f"{lab[node]}:{state}" for node, state in sorted(key, key=lambda ns: lab[ns[0]]))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ok = True
    lam, mu, ns = LAMBDA, MU, NSTATES

    def report(good, text):
        nonlocal ok
        ok = ok and good
        print(f"  {text}   {'PASS' if good else 'FAIL'}")

    tr3 = P.Rooted(ADJ, NAMES, NAMES[0])
    tr4 = P.Rooted(ADJ4, NAMES4, NAMES4[0])
    rates = gamma_rates(ALPHA, NCAT)

    print("Check 1: the probabilities of the patterns of a column sum to the probability of the column")
    worst, count = 0.0, 0
    for tr, names in ((tr3, NAMES), (tr4, NAMES4)):
        for col in P.all_columns(names, 2):
            if not col:
                continue
            for r in ((1.0,), rates):
                total = sum(patterns(tr, names, col, lam, mu, 2, r).values())
                worst = max(worst, abs(total / P.column(tr, col, lam, mu, 2, r) - 1.0))
                count += 1
    report(worst < 1e-12, f"{count} columns of three and four taxa, one rate and gamma rates: largest relative difference {worst:.1e}")

    print()
    print("Check 2: the expected number of characters that reach no tip")
    for tr, names in ((tr3, NAMES), (tr4, NAMES4)):
        nu = lam * (tr.tree_length + 1.0 / mu)
        p0 = P.column(tr, {}, lam, mu, ns)
        total = sum(a + b for a, b in silent_expectations(tr, names, lam, mu).values())
        report(abs(total / (nu * p0) - 1.0) < 1e-12, f"{len(names)} taxa: by node {total:.12f}, nu p0 {nu * p0:.12f}")

    print()
    print("Check 3: histories drawn from the process, given the alignment")
    rng = random.Random(20261216)
    draws = 600000
    ns2 = 2
    for label, adj, names in (("three taxa", ADJ, NAMES), ("four taxa", ADJ4, NAMES4)):
        tr = P.Rooted(adj, names, names[0])
        lab = labels(tr, names)
        seen = {}           # alignment (as its set of columns with places) -> {column: {pattern: count}}
        numbers = {}
        silent = {v: [0, 0] for v in tr.order if v != tr.root}
        for _ in range(draws):
            tips, chars = simulate_history(adj, names, names[0], lam, mu, ns2, rng)
            place = {(x, c): i for x in names for i, (c, _) in enumerate(tips[x])}
            cols = {}
            for c, ch in chars.items():
                at_tips = tuple(sorted((x, place[(x, c)], ch["nodes"][x]) for x in ch["nodes"] if x in names))
                if at_tips:
                    cols[at_tips] = frozenset(ch["nodes"].items())
                elif ch["nodes"]:
                    top = [v for v in ch["nodes"] if v == tr.root or all(v not in tr.children[u] for u in ch["nodes"])]
                    silent[top[0]][1] += 1
                else:
                    silent[ch["born"][0]][0] += 1
            key = frozenset(cols)
            numbers[key] = numbers.get(key, 0) + 1
            table = seen.setdefault(key, {})
            for at_tips, pattern in cols.items():
                t = table.setdefault(at_tips, {})
                t[pattern] = t.get(pattern, 0) + 1
        chi, cells, worst_z = 0.0, 0, 0.0
        for key, n in sorted(numbers.items(), key=lambda kv: -kv[1])[:25]:
            for at_tips, table in seen[key].items():
                col = {x: s for x, _, s in at_tips}
                exact = patterns(tr, names, col, lam, mu, ns2)
                pc = sum(exact.values())
                for pattern, p in exact.items():
                    expected = n * p / pc
                    if expected < 5.0:
                        continue
                    z = (table.get(pattern, 0) - expected) / math.sqrt(expected * (1.0 - p / pc))
                    chi += z * z
                    cells += 1
                    worst_z = max(worst_z, abs(z))
                if any(pattern not in exact for pattern in table):
                    report(False, "a pattern was drawn that the formula does not have")
        # (a chi-square of about the number of cells; far above it when the formula is wrong)
        report(abs(chi - cells) < 5.0 * math.sqrt(2.0 * cells) and worst_z < 5.0,
               f"{label}: {draws} draws, the 25 most frequent alignments: {cells} patterns, chi-square {chi:.1f}, largest z {worst_z:.2f}")
        exact = silent_expectations(tr, names, lam, mu)
        worst = 0.0
        for v in silent:
            for k in (0, 1):
                e = exact[v][k] * draws
                if e > 0.0:
                    worst = max(worst, abs(silent[v][k] - e) / math.sqrt(e))
                elif silent[v][k] != 0:
                    worst = 99.0
        report(worst < 4.5, f"    characters that reach no tip, by node and kind: largest z {worst:.2f}")

    print()
    print("Check 4: a wrong formula is found (the patterns without the factor beta)")
    tr = P.Rooted(ADJ, NAMES, NAMES[0])
    col = {"C": 0}          # inserted above C, or above the node of B and C and deleted on the way to B
    exact = patterns(tr, NAMES, col, lam, mu, ns2)
    iota, beta = iota_beta(tr, mu)
    wrong = {}
    for key, p in exact.items():
        top = [v for v, _ in key if v == tr.root or all(v not in tr.children[u] for u, _ in key)][0]
        wrong[key] = p / beta[top]
    z1, z2 = sum(exact.values()), sum(wrong.values())
    largest = max(abs(exact[k] / z1 - wrong[k] / z2) for k in exact)
    report(largest > 0.01, f"column with a residue of C alone: the probability of a pattern changes by up to {largest:.3f}")

    # ------------------------------------------------------------ the files
    def write_patterns(name, cases, r, gamma):
        with open(os.path.join(here, name), "w") as f:
            f.write("# Written by pip_mapping.py: the histories of the Poisson Indel Process given the alignment.\n")
            f.write("# pattern <word> <column> <nodes at which the character is present, each with its state> <probability>\n")
            f.write("# silent <word> <node> <expected number inserted above the node and deleted on that branch> <and present at the node>\n")
            f.write("# A node is named by the tips at and below it. lambda %.10g mu %.10g states %d\n" % (lam, mu, ns))
            if gamma:
                f.write("#gamma alpha %.10g categories %d\n" % (ALPHA, NCAT))
            for w, (adj, names, cols) in enumerate(cases):
                tr = P.Rooted(adj, names, names[0])
                lab = labels(tr, names)
                for j, col in enumerate(cols):
                    exact = patterns(tr, names, col, lam, mu, ns, r)
                    z = sum(exact.values())
                    for key, p in sorted(exact.items(), key=lambda kv: -kv[1]):
                        f.write("pattern %d %d %s %.12g\n" % (w, j, pattern_text(key, lab), p / z))
                for v, (hidden, present) in silent_expectations(tr, names, lam, mu).items():
                    f.write("silent %d %s %.12g %.12g\n" % (w, lab[v], hidden, present))

    cases3 = [(ADJ, NAMES, cols) for cols in all_ordered_alignments(SEQS, NAMES)]
    cases4 = []
    for cols in WORDS4:
        taxa = [x for x in NAMES4 if any(x in c for c in cols)]
        cases4.append((P.pruned(ADJ4, NAMES4, taxa), taxa, cols))
    for tag, r, gamma in (("", (1.0,), False), ("_gamma", rates, True)):
        write_patterns(f"toy3_pip{tag}_patterns.txt", cases3, r, gamma)
        write_patterns(f"toy4_pip{tag}_patterns.txt", cases4, r, gamma)

    rng = random.Random(20261218)
    sim_lam, sim_mu = 4.0, 0.8
    words, true = [], []
    while len(words) < 300:
        tips, chars = simulate_history(ADJ4, NAMES4, NAMES4[0], sim_lam, sim_mu, ns, rng)
        if any(len(tips[x]) == 0 for x in NAMES4):
            continue
        order = columns_in_order(tips, NAMES4)
        words.append({"Name": f"w{len(words)}", "Data": [{"Taxon": x, "Segments": [dict(tips[x]).get(c, -1) for c in order]} for x in NAMES4]})
        true.append(counts_of(chars, NAMES4))
    out = {"Taxa": NAMES4, "NumberOfStates": ns, "Tree": NEWICK4,
           "TestBrlens": {"C": ADJ4["C"]["y"], "D": ADJ4["D"]["y"], "B": ADJ4["B"]["x"], "C,D": ADJ4["x"]["y"], "B,C,D": ADJ4["A"]["x"]},
           "TestLambda": sim_lam, "TestMu": sim_mu, "TrueHistoryCounts": COUNTS,
           "TrueHistories": [[t[k] for k in COUNTS] for t in true], "Words": words}
    with open(os.path.join(here, "pip_histories.json"), "w") as f:
        json.dump(out, f)
    print()
    print("True histories of the 300 words of pip_histories.json, mean for a word:")
    for k in COUNTS:
        print(f"   {k:15s} {sum(t[k] for t in true) / len(true):.4f}")

    print()
    print("All checks passed" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
