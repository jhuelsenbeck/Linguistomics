#!/usr/bin/env python3
"""
Convert a TongueTwister2 data file (JSON) into input for dnPhyloTKF91 in RevBayes.

    python3 tt2rev.py config.json outdir [--model jc69|f81|gtr|custom] [--gamma K]
                                         [--topology fixed|free] [--generations N]
                                         [--burnin N]

Written to outdir:
    words/word_<i>.tsv   one file for each word: a line for each taxon that has the
                         word, with the taxon name and the segments of the alignment
                         (numbers from 0, "-" for a gap), separated by tabs
    word_names.tsv       the number and the name of each word
    tree.nwk             the tree of the data file, unrooted, with branch lengths 0.1
    state_classes.tsv    for each segment, the number of its class (from 1); only
                         if the data file has "PartitionSets"
    class_names.tsv      the number and the name of each class
    analysis.Rev         a RevBayes script with the model, the priors and the moves
                         of TongueTwister2
"""

import argparse
import json
import os
import sys


def fail(msg):
    sys.exit("tt2rev: " + msg)


def parse_newick(s):
    """A nested list of taxon names from a Newick string without branch lengths."""
    s = s.strip().rstrip(";").strip()
    pos = 0

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            if s[pos] != ")":
                fail("cannot read the tree at position %d" % pos)
            pos += 1
            skip_label()
            return kids
        start = pos
        while pos < len(s) and s[pos] not in ",():":
            pos += 1
        name = s[start:pos].strip()
        skip_length()
        return name

    def skip_label():
        nonlocal pos
        while pos < len(s) and s[pos] not in ",()":
            pos += 1

    def skip_length():
        nonlocal pos
        if pos < len(s) and s[pos] == ":":
            while pos < len(s) and s[pos] not in ",()":
                pos += 1

    t = node()
    return t


def write_newick(t, length):
    """Newick string of the unrooted tree, each branch with the same length."""
    def sub(n):
        if isinstance(n, str):
            return "%s:%g" % (n, length)
        return "(" + ",".join(sub(k) for k in n) + "):%g" % length

    if isinstance(t, str):
        fail("the tree has one taxon only")
    kids = list(t)
    # a root with two descendants is not a node of the unrooted tree
    while len(kids) == 2:
        if not isinstance(kids[0], str):
            kids = list(kids[0]) + [kids[1]]
        elif not isinstance(kids[1], str):
            kids = [kids[0]] + list(kids[1])
        else:
            break
    return "(" + ",".join(sub(k) for k in kids) + ");"


def leaves(t):
    if isinstance(t, str):
        return [t]
    out = []
    for k in t:
        out += leaves(k)
    return out


def main():
    ap = argparse.ArgumentParser(description="TongueTwister2 data file to RevBayes input")
    ap.add_argument("json")
    ap.add_argument("outdir")
    ap.add_argument("--model", choices=["jc69", "f81", "gtr", "custom"], default=None)
    ap.add_argument("--gamma", type=int, default=1, help="number of rate categories for substitution")
    ap.add_argument("--topology", choices=["fixed", "free"], default="fixed")
    ap.add_argument("--generations", type=int, default=10000)
    ap.add_argument("--burnin", type=int, default=None,
                    help="generations before the run in which the moves are tuned (default: a tenth of the generations)")
    args = ap.parse_args()

    if args.burnin is None:
        args.burnin = args.generations // 10

    with open(args.json) as f:
        d = json.load(f)

    for key in ("Taxa", "Tree", "NumberOfStates", "Words"):
        if key not in d:
            fail('the data file has no "%s"' % key)

    taxa = d["Taxa"]
    n_states = int(d["NumberOfStates"])
    settings = d.get("McmcSettings", {})
    model = args.model
    if model is None:
        model = str(settings.get("Model", "jc69")).lower()
        if model not in ("jc69", "f81", "gtr", "custom"):
            fail('unknown model "%s" in the data file' % model)
    only_complete = str(settings.get("OnlyCompleteWords", "No")).lower() == "yes"
    brlen_lambda = float(d.get("BranchLengthLambda", 10.0))

    tree = parse_newick(d["Tree"])
    tree_taxa = leaves(tree)
    if sorted(tree_taxa) != sorted(taxa):
        fail("the taxa of the tree are not the taxa of the list")

    os.makedirs(os.path.join(args.outdir, "words"), exist_ok=True)

    # the words
    names = []
    for w in d["Words"]:
        rows = []
        n_columns = None
        for entry in w["Data"]:
            taxon = entry["Taxon"]
            if taxon not in taxa:
                fail('word "%s": unknown taxon "%s"' % (w["Name"], taxon))
            seg = entry.get("Segments")
            if seg is None:
                continue
            if n_columns is None:
                n_columns = len(seg)
            elif len(seg) != n_columns:
                fail('word "%s": the rows differ in length' % w["Name"])
            for x in seg:
                if x < -1 or x >= n_states:
                    fail('word "%s": segment %d is not a state' % (w["Name"], x))
            if all(x == -1 for x in seg):
                continue                        # a taxon without the word
            rows.append((taxon, seg))
        if len(rows) == 0:
            fail('word "%s": no taxon has it' % w["Name"])
        if only_complete and len(rows) != len(taxa):
            continue
        names.append(w["Name"])
        with open(os.path.join(args.outdir, "words", "word_%d.tsv" % len(names)), "w") as f:
            for taxon, seg in rows:
                f.write(taxon + "\t" + "\t".join("-" if x == -1 else str(x) for x in seg) + "\n")
    with open(os.path.join(args.outdir, "word_names.tsv"), "w") as f:
        for i, name in enumerate(names):
            f.write("%d\t%s\n" % (i + 1, name))

    # the tree
    with open(os.path.join(args.outdir, "tree.nwk"), "w") as f:
        f.write(write_newick(tree, 1.0 / brlen_lambda) + "\n")

    # the classes of the segments
    n_classes = 0
    if "PartitionSets" in d:
        sets = d["PartitionSets"]
        n_classes = len(sets)
        cls = [0] * n_states
        for c, s in enumerate(sets):
            for x in s["Set"]:
                if x < 0 or x >= n_states:
                    fail('class "%s": %d is not a state' % (s["Name"], x))
                if cls[x] != 0:
                    fail("state %d is in two classes" % x)
                cls[x] = c + 1
        if 0 in cls:
            fail("state %d is in no class" % cls.index(0))
        # number the classes as TongueTwister2 does, in the order of their lowest
        # state, so that the class rates have the same order in both programs
        order = []
        for x in range(n_states):
            if cls[x] not in order:
                order.append(cls[x])
        if len(order) != n_classes:
            fail("a class has no states")
        number = {old: new + 1 for new, old in enumerate(order)}
        cls = [number[v] for v in cls]
        sets = [sets[old - 1] for old in order]
        with open(os.path.join(args.outdir, "state_classes.tsv"), "w") as f:
            for x in range(n_states):
                f.write("%d\n" % cls[x])
        with open(os.path.join(args.outdir, "class_names.tsv"), "w") as f:
            for c, s in enumerate(sets):
                f.write("%d\t%s\n" % (c + 1, s["Name"]))
    elif model == "custom":
        fail('the custom model needs "PartitionSets" in the data file')

    with open(os.path.join(args.outdir, "analysis.Rev"), "w") as f:
        f.write(rev_script(os.path.basename(args.json), taxa, n_states, len(names), n_classes, model,
                           args.gamma, args.topology, args.generations, args.burnin, brlen_lambda))

    print("%d words, %d taxa, %d states, model %s, written to %s" % (len(names), len(taxa), n_states, model, args.outdir))


def rev_script(source, taxa, n_states, n_words, n_classes, model, n_cats, topology, generations, burnin, brlen_lambda):
    L = []
    a = L.append
    a("################################################################################")
    a("#")
    a("# TKF91 analysis of the words of %s" % source)
    a("# (written by tt2rev.py; run it from this directory)")
    a("#")
    a("# The model, the priors and the starting tree are those of TongueTwister2.")
    a("#")
    a("################################################################################")
    a("")
    a("n_states <- %d" % n_states)
    a("n_words  <- %d" % n_words)
    a("")
    a("moves    = VectorMoves()")
    a("monitors = VectorMonitors()")
    a("")
    a("# The tree: every topology has the same probability, the branch lengths are")
    a("# exponential. The chain starts at the tree of the data file.")
    a("taxa <- v(" + ", ".join('taxon("%s")' % t for t in taxa) + ")")
    a("n_branches <- 2 * taxa.size() - 3")
    a("psi ~ dnUniformTopologyBranchLength(taxa, branchLengthDistribution=dnExponential(%g))" % brlen_lambda)
    a('psi.setValue( readBranchLengthTrees("tree.nwk")[1] )')
    a("moves.append( mvBranchLengthScale(psi, weight=n_branches) )")
    if topology == "free":
        a("moves.append( mvNNI(psi, weight=taxa.size()) )")
        a("moves.append( mvSPR(psi, weight=taxa.size()/2.0) )")
    a("")
    a("# The insertion rate and the deletion rate. The insertion rate has to be the")
    a("# smaller one; the probability of the data is 0 otherwise.")
    a("insertion_rate ~ dnExponential(2.0)")
    a("deletion_rate  ~ dnExponential(2.0)")
    a("insertion_rate.setValue(0.4)")
    a("deletion_rate.setValue(0.5)")
    a("moves.append( mvScale(insertion_rate, lambda=0.1, weight=5) )")
    a("moves.append( mvScale(deletion_rate, lambda=0.1, weight=5) )")
    a("")
    a("# The two rates are strongly correlated, so they are also changed together.")
    a("indel_move = mvUpDownScale(lambda=0.1, weight=5)")
    a("indel_move.addVariable(insertion_rate, up=TRUE)")
    a("indel_move.addVariable(deletion_rate, up=TRUE)")
    a("moves.append( indel_move )")
    a("")
    a("# The substitution model")
    if model == "jc69":
        a("Q <- fnJC(n_states)")
    elif model == "f81":
        a("pi ~ dnDirichlet( rep(1.0, n_states) )")
        a("moves.append( mvBetaSimplex(pi, weight=8) )")
        a("Q := fnF81(pi)")
    elif model == "gtr":
        a("pi ~ dnDirichlet( rep(1.0, n_states) )")
        a("er ~ dnDirichlet( rep(1.0, n_states * (n_states - 1) / 2) )")
        a("moves.append( mvBetaSimplex(pi, weight=8) )")
        a("moves.append( mvBetaSimplex(er, weight=8) )")
        a("Q := fnGTR(er, pi)")
    else:
        a("# The segments are in classes. Two pairs of segments have the same")
        a("# exchangeability when their classes are the same: class_rates has one rate")
        a("# for each pair of classes (and one for two segments of the same class).")
        a("pi ~ dnDirichlet( rep(1.0, n_states) )")
        a("moves.append( mvBetaSimplex(pi, weight=8) )")
        a('state_class <- readDelimitedDataFile("state_classes.tsv")')
        a("n_classes <- %d" % n_classes)
        a("n_class_rates <- n_classes * (n_classes + 1) / 2")
        a("class_rates ~ dnDirichlet( rep(1.0, n_class_rates) )")
        a("moves.append( mvBetaSimplex(class_rates, weight=8) )")
        a("k = 0")
        a("for (c1 in 1:n_classes) {")
        a("    for (c2 in c1:n_classes) {")
        a("        k = k + 1")
        a("        rate_of_classes[c1][c2] = k")
        a("        rate_of_classes[c2][c1] = k")
        a("    }")
        a("}")
        a("k = 0")
        a("for (i in 1:(n_states-1)) {")
        a("    for (j in (i+1):n_states) {")
        a("        k = k + 1")
        a("        er_all[k] := class_rates[ rate_of_classes[ state_class[i][1] ][ state_class[j][1] ] ]")
        a("    }")
        a("}")
        a("er := simplex(er_all)")
        a("Q := fnGTR(er, pi)")
    a("")
    if n_cats > 1:
        a("# Substitution rates that differ among the columns of an alignment")
        a("alpha ~ dnExponential(1.0, offset=0.05)")
        a("moves.append( mvScale(alpha, weight=2) )")
        a("site_rates := fnDiscretizeGamma(alpha, alpha, %d)" % n_cats)
        a("")
    a("# The words. A taxon that is not in the file of a word does not have the word.")
    a("# All words are given the same Q, so that they share their matrices of")
    a("# transition probabilities.")
    a("for (i in 1:n_words) {")
    a('    data[i] = readCharacterDataDelimited("words/word_" + i + ".tsv", type="NaturalNumbers", stateLabels=n_states, header=FALSE)')
    sr = ", siteRates=site_rates" if n_cats > 1 else ""
    a('    word[i] ~ dnPhyloTKF91(tree=psi, Q=Q, insertionRate=insertion_rate, deletionRate=deletion_rate%s, type="NaturalNumbers")' % sr)
    a("    word[i].clamp( data[i] )")
    a("    moves.append( mvTKF91Alignment(word[i], tune=FALSE, weight=5) )")
    a('    monitors.append( mnAlignment(word[i], filename="output/alignments/word_" + i + ".aln", printgen=100) )')
    a("}")
    a("")
    a("mymodel = model(psi)")
    a("")
    excl = {"f81": '"pi"', "gtr": '"pi", "er"', "custom": '"pi", "er", "er_all"'}.get(model)
    a('monitors.append( mnModel(filename="output/analysis.log", printgen=10%s) )' % ("" if excl is None else ", exclude=[%s]" % excl))
    a('monitors.append( mnFile(psi, filename="output/analysis.trees", printgen=10) )')
    if model in ("f81", "gtr", "custom"):
        a('monitors.append( mnFile(pi, filename="output/frequencies.log", printgen=10) )')
    a("monitors.append( mnScreen(insertion_rate, deletion_rate, printgen=10) )")
    a("")
    a("mymcmc = mcmc(mymodel, monitors, moves)")
    if burnin > 0:
        a("mymcmc.burnin(generations=%d, tuningInterval=20)" % burnin)
    a('mymcmc.run(generations=%d, checkpointFile="output/analysis.state", checkpointInterval=100)' % generations)
    a("mymcmc.operatorSummary()")
    a("")
    a("q()")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
