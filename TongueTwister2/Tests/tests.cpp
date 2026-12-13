/* Tests for the TKF91 likelihood, the trees and the MCMC moves.

   Most of the tests use a three-taxon case that is small enough to
   enumerate: the file toy3.json holds every column-ordered alignment of
   three short sequences (101 of them), one per word, and
   toy3_reference.txt holds the log probability of each, computed by the
   independent Python version in tkf91_reference.py.

   usage: tt2tests <test> toy3.json toy3_reference.txt
          tt2tests subtrees toy4.json toy4_reference.txt
          tt2tests topology toy5.json
          tt2tests branchfactors branch_factors_reference.txt

   where <test> is one of

     likelihood    LikelihoodCalculator gives the reference value for
                   every alignment.
     alignment     The alignment move (UpdateAlignment), run with the tree
                   and the rates held fixed, visits the alignments with
                   the frequencies the likelihood says it should, and it
                   uses its tuning parameter.
     branchprior   A branch-length draw from the prior
                   (UpdateBranchLength::updateFromPrior) returns the log
                   proposal ratio that cancels the log prior ratio.
     indelrates    The indel-rate moves (UpdateIndelRates), run with the
                   prior alone as the target, give the exact means and
                   variances of the prior.

   The test "subtrees" uses a four-taxon case, toy4.json, in which most
   words lack one or two of the taxa. It checks the tree that is made for
   each word: that it is rooted at the first taxon of the word, that its
   descendants are in the standard order, that its branch lengths agree
   with those of the full tree (also after the branch lengths of the full
   tree are changed, kept and restored), and that the likelihood of the
   word on that tree is the reference value.

   The test "topology" uses a five-taxon case, toy5.json, with four words,
   three of which lack taxa. It runs the topology move (UpdateTopology) in
   three ways:

     - with the prior alone as the target. The 15 topologies must be
       equally frequent, and the branch lengths must have the mean and the
       variance of their prior.
     - the move that is used in place of a draw from the prior
       (updateFromPrior), which must also visit the 15 topologies equally
       often and must leave every branch length as it is.
     - with the data, together with the branch-length move and with the
       alignments held fixed. The posterior probabilities of the topologies
       and the posterior mean of the tree length must agree with values
       found by importance sampling from the prior.

   During these runs it checks that the trees of the words still agree
   with the full tree, and that the likelihood the chain carries along is
   the likelihood computed from nothing. The two likelihoods can differ
   by about 1e-7: a substitution matrix is stored under its branch length
   cut off at nine decimal places, so a matrix that was computed for a
   length that differs in the tenth place can be used again.

   The test "branchfactors" does not use the toy case. It compares B, E, H
   and N of TKF91BranchFactors.hpp with values computed with 300 digits,
   for a grid of rates and branch lengths that includes very short branches
   and insertion rates very close to the deletion rate.

   The program returns 0 when the test passes and 1 when it fails.
   Run all of them with "make test". */

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "Alignment.hpp"
#include "JsonData.hpp"
#include "LikelihoodCalculator.hpp"
#include "Model.hpp"
#include "Node.hpp"
#include "ParameterAlignment.hpp"
#include "ParameterIndelRates.hpp"
#include "ParameterTree.hpp"
#include "RandomVariable.hpp"
#include "TKF91BranchFactors.hpp"
#include "Threads.hpp"
#include "TransitionProbabilities.hpp"
#include "Tree.hpp"
#include "UpdateAlignment.hpp"
#include "UpdateBranchLength.hpp"
#include "UpdateIndelRates.hpp"
#include "UpdateManager.hpp"
#include "UpdateTopology.hpp"
#include "UserSettings.hpp"

/* The names of the leaves below a node, sorted and separated by commas.
   This is the key of a branch in the "TestBrlens" entry of the JSON file. */
static std::string leafSet(Node* p) {

    std::vector<std::string> names;
    std::vector<Node*> stack{p};
    while (!stack.empty())
        {
        Node* q = stack.back();
        stack.pop_back();
        if (q->getIsLeaf() == true)
            names.push_back(q->getName());
        else
            {
            for (size_t i=0; i<q->numDescendants(); i++)
                stack.push_back(q->getDescendant(i));
            }
        }
    std::sort(names.begin(), names.end());
    std::string s;
    for (size_t i=0; i<names.size(); i++)
        {
        if (i > 0)
            s += ",";
        s += names[i];
        }
    return s;
}

/* An alignment as text, in the format of toy3_reference.txt: columns
   separated by |, one character per taxon, - for a gap. */
static std::string alignmentString(Alignment* a, size_t gapCode) {

    std::ostringstream os;
    for (size_t j=0; j<a->getNumSegments(); j++)
        {
        if (j > 0)
            os << "|";
        for (size_t i=0; i<a->getNumTaxa(); i++)
            {
            size_t c = static_cast<size_t>((*a)(i,j));
            if (c == gapCode)
                os << "-";
            else
                os << c;
            }
        }
    return os.str();
}

/* Read toy3_reference.txt: alignment -> log probability. */
static std::map<std::string,double> readReference(const std::string& fileName) {

    std::map<std::string,double> ref;
    std::ifstream ifs(fileName);
    std::string line;
    while (std::getline(ifs, line))
        {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream is(line);
        std::string aln;
        double lnP;
        if (is >> aln >> lnP)
            ref[aln] = lnP;
        }
    return ref;
}

/* Set the branch lengths and the insertion and deletion rates to the
   values in the JSON file ("TestBrlens", "TestLambda", "TestMu"). */
static bool setTestValues(Model& model) {

    JsonData& jd = JsonData::jsonInstance();
    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    ParameterIndelRates* indelParm = model.findParameter<ParameterIndelRates>();
    nlohmann::json brlens = *jd.getJsonPointer("TestBrlens");
    Tree* t = treeParm->getTree();
    for (Node* p : t->getPostOrder())
        {
        if (p == t->getRoot())
            continue;
        std::string key = leafSet(p);
        if (brlens.contains(key) == false)
            {
            std::cout << "No branch length for \"" << key << "\" in the JSON file" << std::endl;
            return false;
            }
        treeParm->setBranchLength(p, brlens[key].get<double>());
        }
    treeParm->keep();
    indelParm->setInsertionRate(jd.getValue<double>("TestLambda"));
    indelParm->setDeletionRate(jd.getValue<double>("TestMu"));
    indelParm->keep();
    model.getTiProbs()->updateAllBranches();
    model.getTiProbs()->keep();
    return true;
}

static std::vector<ParameterAlignment*> alignmentParameters(Model& model) {

    std::vector<ParameterAlignment*> alns;
    for (Parameter* p : model.getParameters())
        {
        ParameterAlignment* a = dynamic_cast<ParameterAlignment*>(p);
        if (a != nullptr)
            alns.push_back(a);
        }
    return alns;
}

static bool report(const std::string& name, bool passed) {

    std::cout << (passed ? "PASS  " : "FAIL  ") << name << std::endl;
    return passed;
}

/* Test "likelihood": every word of toy3.json is one alignment. Compare the
   log likelihood of each word with the reference value. */
static bool testLikelihood(Model& model, std::map<std::string,double>& ref) {

    model.lnLikelihood();
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    size_t gapCode = model.getNumStates();
    double maxDiff = 0.0;
    size_t numCompared = 0, numMissing = 0;
    for (ParameterAlignment* a : alns)
        {
        std::string s = alignmentString(a->getAlignment(), gapCode);
        std::map<std::string,double>::iterator it = ref.find(s);
        if (it == ref.end())
            {
            numMissing++;
            continue;
            }
        double lnL = model.getCalculators()[a->getCognateIndex()]->getResult();
        maxDiff = std::max(maxDiff, std::fabs(lnL - it->second));
        numCompared++;
        }
    std::cout << "   alignments compared: " << numCompared << " of " << ref.size() << std::endl;
    std::cout << "   largest difference in log likelihood: " << maxDiff << " (limit 1e-8)" << std::endl;
    return numCompared == ref.size() && numMissing == 0 && numCompared > 0 && maxDiff < 1.0e-8;
}

/* Run the alignment move on one word for numIterations iterations, with
   everything else fixed. Returns the total variation distance between the
   frequencies of the alignments visited and the exact distribution, which
   is half the sum of |frequency - probability|. An alignment that is not
   in the reference counts in full. */
static double runAlignmentMove(Model& model, RandomVariable& rng, std::map<std::string,double>& ref,
                               UpdateAlignment& move, ParameterAlignment* a, long numIterations, double& acceptanceRate) {

    // the exact distribution: probability proportional to the likelihood
    double maxLnP = -1.0e300;
    for (auto& [aln, lnP] : ref)
        maxLnP = std::max(maxLnP, lnP);
    double sum = 0.0;
    for (auto& [aln, lnP] : ref)
        sum += std::exp(lnP - maxLnP);

    size_t gapCode = model.getNumStates();
    double curLnL = model.lnLikelihood();
    double curLnP = model.lnPrior();
    std::map<std::string,long> counts;
    long numAccepted = 0;
    for (long n=0; n<numIterations; n++)
        {
        double lnProposalRatio = move.update();
        model.markCognateDirty(a->getCognateIndex());
        double newLnL = model.lnLikelihood();
        double newLnP = model.lnPrior();
        double lnR = (newLnL - curLnL) + (newLnP - curLnP) + lnProposalRatio;
        if (std::log(rng.uniformRv()) < lnR)
            {
            curLnL = newLnL;
            curLnP = newLnP;
            a->keep();
            model.keepLikelihoodCache();
            numAccepted++;
            }
        else
            {
            a->restore();
            model.restoreLikelihoodCache();
            }
        counts[alignmentString(a->getAlignment(), gapCode)]++;
        }
    acceptanceRate = static_cast<double>(numAccepted) / numIterations;

    double distance = 0.0;
    for (auto& [aln, lnP] : ref)
        {
        double p = std::exp(lnP - maxLnP) / sum;
        std::map<std::string,long>::iterator it = counts.find(aln);
        double f = (it == counts.end()) ? 0.0 : static_cast<double>(it->second) / numIterations;
        distance += std::fabs(f - p);
        }
    for (auto& [aln, count] : counts)
        {
        if (ref.find(aln) == ref.end())
            distance += static_cast<double>(count) / numIterations;
        }
    return 0.5 * distance;
}

/* Test "alignment": the chain should visit each column-ordered alignment
   with probability proportional to its likelihood. A correct sampler
   gives a distance of about 0.005 with 2,000,000 iterations; each of the
   errors this test was written to catch gave 0.1 or more.

   The move is run twice, with two values of its tuning parameter (the
   probability of extending the region to realign by one column). Both
   runs must sample the same distribution. Their acceptance rates must
   differ, which shows that the move uses the value the tuner sets. */
static bool testAlignmentMove(Model& model, RandomVariable& rng, std::map<std::string,double>& ref) {

    const double limit = 0.02;
    const double extensionProb[2] = { 0.5, 0.9999 };
    const long   numIterations[2] = { 2000000, 1000000 };

    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    if (alns.empty() == true)
        return false;
    ParameterAlignment* a = alns[0];
    UpdateAlignment move(&model, &rng, a);

    bool passed = true;
    double acceptanceRate[2] = { 0.0, 0.0 };
    for (int i=0; i<2; i++)
        {
        move.setUpdateTuningParameter(0, extensionProb[i]);
        double distance = runAlignmentMove(model, rng, ref, move, a, numIterations[i], acceptanceRate[i]);
        std::cout << "   extension probability " << extensionProb[i] << ", " << numIterations[i] << " iterations" << std::endl;
        std::cout << "      acceptance rate: " << acceptanceRate[i] << std::endl;
        std::cout << "      total variation distance to the exact distribution: " << distance << " (limit " << limit << ")" << std::endl;
        if (!(distance < limit))
            passed = false;
        }
    double difference = std::fabs(acceptanceRate[0] - acceptanceRate[1]);
    std::cout << "   difference in acceptance rate: " << difference << " (must be more than 0.05)" << std::endl;
    if (!(difference > 0.05))
        passed = false;
    return passed;
}

/* Test "branchprior": when a branch length is drawn from its prior, the
   log proposal ratio is the negative of the log prior ratio, so their sum
   is zero for every draw. */
static bool testBranchPrior(Model& model, RandomVariable& rng) {

    const int numDraws = 100000;
    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    UpdateBranchLength move(&model, &rng, treeParm);
    double curLnP = model.lnPrior();
    double maxSum = 0.0;
    for (int n=0; n<numDraws; n++)
        {
        double lnProposalRatio = move.updateFromPrior();
        double newLnP = model.lnPrior();
        maxSum = std::max(maxSum, std::fabs((newLnP - curLnP) + lnProposalRatio));
        treeParm->keep();
        curLnP = newLnP;
        }
    std::cout << "   draws: " << numDraws << std::endl;
    std::cout << "   largest |log prior ratio + log proposal ratio|: " << maxSum << " (limit 1e-9)" << std::endl;
    return maxSum < 1.0e-9;
}

struct Moments {

    double  n = 0.0, sumLambda = 0.0, sumLambdaSq = 0.0, sumMu = 0.0, sumMuSq = 0.0;

    void add(double lambda, double mu) {
        n += 1.0;
        sumLambda += lambda;
        sumLambdaSq += lambda * lambda;
        sumMu += mu;
        sumMuSq += mu * mu;
    }

    double meanLambda(void) { return sumLambda / n; }
    double meanMu(void)     { return sumMu / n; }
    double varLambda(void)  { return sumLambdaSq / n - meanLambda() * meanLambda(); }
    double varMu(void)      { return sumMuSq / n - meanMu() * meanMu(); }
};

/* Test "indelrates": the prior on the insertion rate (lambda) and the
   deletion rate (mu) is a pair of exponentials with rates a and b,
   conditioned on lambda < mu. Then lambda is exponential with rate a+b,
   and mu is lambda plus an independent exponential with rate b. The test
   uses a different from b, runs the window move with the prior alone as
   the target, then draws from the prior directly, and compares the means
   and variances with the exact ones. */
static bool testIndelRates(Model& model, RandomVariable& rng) {

    const double a = 3.0, b = 1.5;
    const long numIterations = 5000000;
    const long numDraws = 2000000;
    const double limitMean = 0.01, limitVar = 0.02;

    double exactMeanLambda = 1.0 / (a + b);
    double exactVarLambda  = 1.0 / ((a + b) * (a + b));
    double exactMeanMu     = exactMeanLambda + 1.0 / b;
    double exactVarMu      = exactVarLambda + 1.0 / (b * b);

    ParameterIndelRates indelParm(&model, &rng, "Test Indel Rates", a, b);
    UpdateIndelRates move(&model, &rng, &indelParm);
    move.setUpdateTuningParameter(0, 1.0);

    // the window move
    Moments window;
    double curLnP = indelParm.lnPriorProbability();
    for (long n=0; n<numIterations; n++)
        {
        double lnProposalRatio = move.update();
        double newLnP = indelParm.lnPriorProbability();
        if (std::log(rng.uniformRv()) < (newLnP - curLnP) + lnProposalRatio)
            {
            indelParm.keep();
            curLnP = newLnP;
            }
        else
            indelParm.restore();
        window.add(indelParm.getInsertionRate(), indelParm.getDeletionRate());
        }

    // draws from the prior
    Moments prior;
    double maxSum = 0.0;
    curLnP = indelParm.lnPriorProbability();
    for (long n=0; n<numDraws; n++)
        {
        double lnProposalRatio = move.updateFromPrior();
        double newLnP = indelParm.lnPriorProbability();
        maxSum = std::max(maxSum, std::fabs((newLnP - curLnP) + lnProposalRatio));
        indelParm.keep();
        curLnP = newLnP;
        prior.add(indelParm.getInsertionRate(), indelParm.getDeletionRate());
        }

    std::cout << "                 mean lambda  var lambda     mean mu      var mu" << std::endl;
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "   exact        " << std::setw(12) << exactMeanLambda << std::setw(12) << exactVarLambda << std::setw(12) << exactMeanMu << std::setw(12) << exactVarMu << std::endl;
    std::cout << "   window move  " << std::setw(12) << window.meanLambda() << std::setw(12) << window.varLambda() << std::setw(12) << window.meanMu() << std::setw(12) << window.varMu() << std::endl;
    std::cout << "   prior draws  " << std::setw(12) << prior.meanLambda() << std::setw(12) << prior.varLambda() << std::setw(12) << prior.meanMu() << std::setw(12) << prior.varMu() << std::endl;
    std::cout << std::defaultfloat << std::setprecision(6);
    std::cout << "   limits: " << limitMean << " on the means, " << limitVar << " on the variances" << std::endl;
    std::cout << "   prior draws, largest |log prior ratio + log proposal ratio|: " << maxSum << " (limit 1e-9)" << std::endl;

    bool passed = true;
    for (Moments* m : {&window, &prior})
        {
        if (std::fabs(m->meanLambda() - exactMeanLambda) > limitMean || std::fabs(m->meanMu() - exactMeanMu) > limitMean)
            passed = false;
        if (std::fabs(m->varLambda() - exactVarLambda) > limitVar || std::fabs(m->varMu() - exactVarMu) > limitVar)
            passed = false;
        }
    if (maxSum > 1.0e-9)
        passed = false;
    return passed;
}

/* The smallest leaf index at or below a node; sets ordered to false if the
   two descendants of a node below p are not in the standard order. */
static int smallestLeafIndex(Node* p, bool& ordered) {

    int smallest = (p->getIsLeaf() == true) ? p->getIndex() : -1;
    int below[2] = { -1, -1 };
    for (size_t i=0; i<p->numDescendants() && i<2; i++)
        {
        below[i] = smallestLeafIndex(p->getDescendant(i), ordered);
        if (smallest < 0 || below[i] < smallest)
            smallest = below[i];
        }
    if (p->numDescendants() == 2 && below[0] > below[1])
        ordered = false;
    return smallest;
}

/* The largest difference between the distance between two taxa on the
   tree of a word and on the full tree, over all words and pairs of taxa. */
static double largestDistanceDifference(ParameterTree* treeParm, std::vector<ParameterAlignment*>& alns) {

    dMap full = treeParm->getTree()->pairwiseDistances();
    double maxDiff = 0.0;
    for (ParameterAlignment* a : alns)
        {
        dMap sub = treeParm->getTree(a->getTaxonMask())->pairwiseDistances();
        for (auto& [key, val] : sub)
            {
            dMap::iterator it = full.find(key);
            if (it == full.end())
                return 1.0e300;
            maxDiff = std::max(maxDiff, std::fabs(val - it->second));
            }
        }
    return maxDiff;
}

struct SubtreeReference {

    std::string     taxa;       // the first letters of the taxa of the word
    std::string     root;       // the taxon its tree is rooted at
    std::string     alignment;
    double          lnP;
};

/* Test "subtrees": see the comment at the top of the file. Line i of the
   reference file belongs to word i of the JSON file. */
static bool testSubtrees(Model& model, RandomVariable& rng, const std::string& refFileName) {

    std::vector<SubtreeReference> ref;
    std::ifstream ifs(refFileName);
    std::string line;
    while (std::getline(ifs, line))
        {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream is(line);
        SubtreeReference r;
        if (is >> r.taxa >> r.root >> r.alignment >> r.lnP)
            ref.push_back(r);
        }

    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    Tree* fullTree = treeParm->getTree();
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    size_t gapCode = model.getNumStates();
    if (ref.empty() == true || ref.size() != alns.size())
        {
        std::cout << "   the reference file has " << ref.size() << " words and the JSON file has " << alns.size() << std::endl;
        return false;
        }
    bool passed = true;

    // the full tree: rooted at the first taxon, which has one descendant
    Node* fullRoot = fullTree->getRoot();
    bool fullOk = (fullRoot->getIsLeaf() == true && fullRoot->getIndex() == 0 && fullRoot->numDescendants() == 1 &&
                   fullTree->isBinary() == true && fullTree->getNumNodes() == 2 * fullTree->getNumTaxa() - 2 &&
                   fullTree->getPostOrder().size() == fullTree->getNumNodes());
    std::cout << "   full tree: " << fullTree->getNumTaxa() << " taxa, " << fullTree->getNumNodes()
              << " nodes, rooted at the tip \"" << fullRoot->getName() << "\": " << (fullOk ? "ok" : "WRONG") << std::endl;
    if (fullOk == false)
        passed = false;

    // the tree of each word
    size_t numBadRoots = 0, numBadOrder = 0, numBadShape = 0, numBadAlignments = 0;
    for (ParameterAlignment* a : alns)
        {
        const SubtreeReference& r = ref[a->getCognateIndex()];
        Tree* t = treeParm->getTree(a->getTaxonMask());
        Node* root = t->getRoot();
        if (root->getIsLeaf() == false || root->getIndex() != 0 || r.root != root->getName())
            numBadRoots++;
        size_t numTaxa = t->getNumTaxa();
        if (t->isBinary() == false || root->numDescendants() != (numTaxa > 1 ? 1 : 0) ||
            t->getPostOrder().size() != 2 * numTaxa - 2 || numTaxa != r.taxa.size())
            numBadShape++;
        bool ordered = true;
        smallestLeafIndex(root, ordered);
        if (ordered == false)
            numBadOrder++;
        if (alignmentString(a->getAlignment(), gapCode) != r.alignment)
            numBadAlignments++;
        }
    std::cout << "   words: " << alns.size() << std::endl;
    std::cout << "   trees not rooted at the first taxon of the word: " << numBadRoots << std::endl;
    std::cout << "   trees with the wrong number of nodes or descendants: " << numBadShape << std::endl;
    std::cout << "   trees with descendants out of order: " << numBadOrder << std::endl;
    std::cout << "   alignments that differ from the reference file: " << numBadAlignments << std::endl;
    if (numBadRoots + numBadShape + numBadOrder + numBadAlignments > 0)
        passed = false;

    // branch lengths and likelihoods at the test values
    auto largestLnLDifference = [&]() {
        for (ParameterAlignment* a : alns)
            model.markCognateDirty(a->getCognateIndex());
        model.lnLikelihood();
        double maxDiff = 0.0;
        for (ParameterAlignment* a : alns)
            {
            double lnL = model.getCalculators()[a->getCognateIndex()]->getResult();
            maxDiff = std::max(maxDiff, std::fabs(lnL - ref[a->getCognateIndex()].lnP));
            }
        return maxDiff;
    };
    double d = largestDistanceDifference(treeParm, alns);
    std::cout << "   largest difference in the distance between two taxa, tree of a word against the full tree: " << d << " (limit 1e-12)" << std::endl;
    if (!(d < 1.0e-12))
        passed = false;
    double lnLDiff = largestLnLDifference();
    std::cout << "   largest difference in log likelihood: " << lnLDiff << " (limit 1e-8)" << std::endl;
    if (!(lnLDiff < 1.0e-8))
        passed = false;

    // change the branch lengths of the full tree many times; keep some of
    // the changes and restore the others
    const std::vector<Node*>& dp = fullTree->getPostOrder();
    double maxAfterChange = 0.0, maxAfterRestore = 0.0;
    for (int n=0; n<2000; n++)
        {
        Node* p = nullptr;
        do {
            p = dp[static_cast<size_t>(rng.uniformRv() * dp.size())];
            } while (p == fullTree->getRoot());
        treeParm->setBranchLength(p, 0.001 + 1.5 * rng.uniformRv());
        maxAfterChange = std::max(maxAfterChange, largestDistanceDifference(treeParm, alns));
        if (rng.uniformRv() < 0.5)
            treeParm->keep();
        else
            {
            treeParm->restore();
            maxAfterRestore = std::max(maxAfterRestore, largestDistanceDifference(treeParm, alns));
            }
        }
    std::cout << "   the same after 2000 changes of a branch length of the full tree: " << maxAfterChange << " (limit 1e-9)" << std::endl;
    std::cout << "   the same after the changes that were restored: " << maxAfterRestore << " (limit 1e-9)" << std::endl;
    if (!(maxAfterChange < 1.0e-9) || !(maxAfterRestore < 1.0e-9))
        passed = false;

    // back to the test values: the likelihoods must be the reference values again
    if (setTestValues(model) == false)
        return false;
    lnLDiff = largestLnLDifference();
    std::cout << "   largest difference in log likelihood, with the test branch lengths set again: " << lnLDiff << " (limit 1e-8)" << std::endl;
    if (!(lnLDiff < 1.0e-8))
        passed = false;

    return passed;
}

struct RunningMoments {

    double  n = 0.0, sum = 0.0, sumSq = 0.0;

    void add(double x) {
        n += 1.0;
        sum += x;
        sumSq += x * x;
    }

    double mean(void)     { return sum / n; }
    double variance(void) { return sumSq / n - mean() * mean(); }
};

/* The topology of a tree as text. The tree is rooted at its first taxon and
   the descendants of every node are in the standard order, so two trees
   have the same text exactly when they have the same topology. */
static std::string topologyString(Node* p) {

    if (p->numDescendants() == 0)
        return p->getName();
    if (p->numDescendants() == 1)
        return std::string(p->getName()) + topologyString(p->getDescendant(0));
    return "(" + topologyString(p->getDescendant(0)) + "," + topologyString(p->getDescendant(1)) + ")";
}

static double treeLength(Tree* t) {

    double sum = 0.0;
    for (Node* p : t->getPostOrder())
        {
        if (p != t->getRoot())
            sum += p->getBranchLength();
        }
    return sum;
}

/* True if the full tree and the tree of every word are as they should be:
   rooted at the first taxon, descendants in the standard order, and the
   same distances between taxa on the tree of a word as on the full tree.
   (The distances between its tips fix the topology and the branch lengths
   of a tree, so the last check covers both.) */
static bool treesAreConsistent(ParameterTree* treeParm, std::vector<ParameterAlignment*>& alns) {

    Tree* fullTree = treeParm->getTree();
    Node* fullRoot = fullTree->getRoot();
    bool ordered = true;
    smallestLeafIndex(fullRoot, ordered);
    if (fullRoot->getIsLeaf() == false || fullRoot->getIndex() != 0 || fullRoot->numDescendants() != 1 ||
        fullTree->isBinary() == false || ordered == false ||
        fullTree->getPostOrder().size() != 2 * fullTree->getNumTaxa() - 2)
        return false;
    const std::vector<std::string>& taxa = treeParm->getCanonicalTaxonList();
    for (ParameterAlignment* a : alns)
        {
        unsigned mask = a->getTaxonMask();
        Tree* t = treeParm->getTree(mask);
        Node* root = t->getRoot();
        size_t first = 0;
        while (first < taxa.size() && ((mask >> first) & 1) == 0)
            first++;
        ordered = true;
        smallestLeafIndex(root, ordered);
        if (root->getIsLeaf() == false || root->getIndex() != 0 || first >= taxa.size() || taxa[first] != root->getName() ||
            t->isBinary() == false || ordered == false || t->getPostOrder().size() != 2 * t->getNumTaxa() - 2)
            return false;
        }
    return largestDistanceDifference(treeParm, alns) < 1.0e-9;
}

/* Half the sum of |frequency - probability| over the topologies. */
static double topologyDistance(std::map<std::string,double>& f, std::map<std::string,double>& p) {

    double d = 0.0;
    for (auto& [key, val] : f)
        {
        std::map<std::string,double>::iterator it = p.find(key);
        d += std::fabs(val - ((it == p.end()) ? 0.0 : it->second));
        }
    for (auto& [key, val] : p)
        {
        if (f.find(key) == f.end())
            d += val;
        }
    return 0.5 * d;
}

/* Test "topology": see the comment at the top of the file. */
static bool testTopology(Model& model, RandomVariable& rng) {

    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    Tree* t = treeParm->getTree();
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    UpdateTopology topologyMove(&model, &rng, treeParm);
    UpdateBranchLength branchMove(&model, &rng, treeParm);
    UpdateManager manager(&model, &rng);
    bool passed = true;

    // the number of topologies of an unrooted tree of n taxa is 3 x 5 x ... x (2n-5)
    size_t numTopologies = 1;
    for (size_t i=3; i<=t->getNumTaxa(); i++)
        numTopologies *= 2 * i - 5;
    std::map<std::string,double> uniform;

    // the prior of a branch length: exponential with rate lambda, cut off at the maximum
    const double lambda = treeParm->getBrlenLambda();
    const double maxV = treeParm->getMaximumBrlen();
    const double cut = std::exp(-lambda * maxV);
    const double exactMean = 1.0 / lambda - maxV * cut / (1.0 - cut);
    const double exactSecond = 2.0 / (lambda * lambda) - cut * (maxV * maxV + 2.0 * maxV / lambda) / (1.0 - cut);
    const double exactVar = exactSecond - exactMean * exactMean;
    const size_t numBranches = t->getPostOrder().size() - 1;
    const double exactLength = numBranches * exactMean;
    const double exactLengthVar = numBranches * exactVar;

    // 1. the prior alone as the target
    {
    const long numIterations = 3000000;
    std::map<std::string,double> freq;
    RunningMoments length;
    double curLnP = model.lnPrior();
    long numAccepted = 0, numInconsistent = 0;
    for (long n=0; n<numIterations; n++)
        {
        double lnProposalRatio = topologyMove.update();
        double newLnP = model.lnPrior();
        if (std::log(rng.uniformRv()) < (newLnP - curLnP) + lnProposalRatio)
            {
            treeParm->keep();
            curLnP = newLnP;
            numAccepted++;
            }
        else
            treeParm->restore();
        freq[topologyString(t->getRoot())] += 1.0 / numIterations;
        length.add(treeLength(t));
        if (n % 10000 == 0 && treesAreConsistent(treeParm, alns) == false)
            numInconsistent++;
        }
    for (auto& [key, val] : freq)
        uniform[key] = 1.0 / numTopologies;
    double distance = topologyDistance(freq, uniform);
    std::cout << "   The prior alone as the target, " << numIterations << " iterations" << std::endl;
    std::cout << "      acceptance rate: " << static_cast<double>(numAccepted) / numIterations << std::endl;
    std::cout << "      topologies visited: " << freq.size() << " of " << numTopologies << std::endl;
    std::cout << "      total variation distance to equal frequencies: " << distance << " (limit 0.01)" << std::endl;
    std::cout << "      mean tree length: " << length.mean() << ", exact " << exactLength << " (limit 0.01)" << std::endl;
    std::cout << "      variance of the tree length: " << length.variance() << ", exact " << exactLengthVar << " (limit 0.005)" << std::endl;
    std::cout << "      checks of the trees that failed: " << numInconsistent << std::endl;
    if (freq.size() != numTopologies || !(distance < 0.01) || !(std::fabs(length.mean() - exactLength) < 0.01) ||
        !(std::fabs(length.variance() - exactLengthVar) < 0.005) || numInconsistent > 0)
        passed = false;
    }

    // 2. the move used in place of a draw from the prior
    {
    const long numIterations = 300000;
    std::map<std::string,double> freq;
    std::vector<double> before, after;
    for (Node* p : t->getPostOrder())
        if (p != t->getRoot())
            before.push_back(p->getBranchLength());
    std::sort(before.begin(), before.end());
    double curLnP = model.lnPrior(), maxPriorChange = 0.0;
    long numInconsistent = 0;
    for (long n=0; n<numIterations; n++)
        {
        double lnProposalRatio = topologyMove.updateFromPrior();
        double newLnP = model.lnPrior();
        maxPriorChange = std::max(maxPriorChange, std::fabs((newLnP - curLnP) + lnProposalRatio));
        treeParm->keep();
        curLnP = newLnP;
        freq[topologyString(t->getRoot())] += 1.0 / numIterations;
        if (n % 10000 == 0 && treesAreConsistent(treeParm, alns) == false)
            numInconsistent++;
        }
    for (Node* p : t->getPostOrder())
        if (p != t->getRoot())
            after.push_back(p->getBranchLength());
    std::sort(after.begin(), after.end());
    double maxLengthChange = 0.0;
    for (size_t i=0; i<before.size() && i<after.size(); i++)
        maxLengthChange = std::max(maxLengthChange, std::fabs(before[i] - after[i]));
    double distance = topologyDistance(freq, uniform);
    std::cout << "   The move used in place of a draw from the prior, " << numIterations << " iterations" << std::endl;
    std::cout << "      topologies visited: " << freq.size() << " of " << numTopologies << std::endl;
    std::cout << "      total variation distance to equal frequencies: " << distance << " (limit 0.01)" << std::endl;
    std::cout << "      largest |log prior ratio + log proposal ratio|: " << maxPriorChange << " (limit 1e-9)" << std::endl;
    std::cout << "      largest change of a branch length: " << maxLengthChange << " (limit 1e-12)" << std::endl;
    std::cout << "      checks of the trees that failed: " << numInconsistent << std::endl;
    if (freq.size() != numTopologies || !(distance < 0.01) || !(maxPriorChange < 1.0e-9) ||
        !(maxLengthChange < 1.0e-12) || before.size() != after.size() || numInconsistent > 0)
        passed = false;
    }

    // The likelihood of the present state, computed from nothing.
    auto freshLnLikelihood = [&]() {
        model.getTiProbs()->updateAllBranches();
        model.getTiProbs()->keep();
        model.markAllCognatesDirty();
        double lnL = model.lnLikelihood();
        model.keepLikelihoodCache();
        return lnL;
    };

    // 3a. importance sampling: states from the prior, weighted by their likelihood
    std::map<std::string,double> reference;
    double referenceLength = 0.0;
    {
    const long numIterations = 1000000;
    const long every = 5;
    std::vector<std::string> topologies;
    std::vector<double> lnLs, lengths;
    double curLnP = model.lnPrior();
    for (long n=0; n<numIterations; n++)
        {
        double lnProposalRatio = (n % 2 == 0) ? topologyMove.update() : branchMove.update();
        double newLnP = model.lnPrior();
        if (std::log(rng.uniformRv()) < (newLnP - curLnP) + lnProposalRatio)
            {
            treeParm->keep();
            curLnP = newLnP;
            }
        else
            treeParm->restore();
        if (n % every == 0)
            {
            topologies.push_back(topologyString(t->getRoot()));
            lengths.push_back(treeLength(t));
            lnLs.push_back(freshLnLikelihood());
            }
        }
    double maxLnL = *std::max_element(lnLs.begin(), lnLs.end());
    double sumW = 0.0, sumW2 = 0.0;
    for (size_t i=0; i<lnLs.size(); i++)
        {
        double w = std::exp(lnLs[i] - maxLnL);
        sumW += w;
        sumW2 += w * w;
        reference[topologies[i]] += w;
        referenceLength += w * lengths[i];
        }
    for (auto& [key, val] : reference)
        val /= sumW;
    referenceLength /= sumW;
    std::cout << "   Importance sampling from the prior: " << lnLs.size() << " states, effective number " << (sumW * sumW / sumW2) << std::endl;
    }

    // 3b. the topology move and the branch-length move with the data
    {
    const long numIterations = 1000000;
    std::map<std::string,double> freq;
    double meanLength = 0.0;
    double curLnL = freshLnLikelihood();
    double curLnP = model.lnPrior();
    long numProposed[2] = { 0, 0 }, numAccepted[2] = { 0, 0 }, numTopologyChanges = 0, numInconsistent = 0;
    double maxLnLDifference = 0.0;
    std::string curTopology = topologyString(t->getRoot());
    for (long n=0; n<numIterations; n++)
        {
        int which = (rng.uniformRv() < 0.5) ? 0 : 1;
        Update* update = (which == 0) ? static_cast<Update*>(&topologyMove) : static_cast<Update*>(&branchMove);
        double lnProposalRatio = update->update();
        manager.updateDependants(update);
        double newLnL = model.lnLikelihood();
        double newLnP = model.lnPrior();
        numProposed[which]++;
        if (std::log(rng.uniformRv()) < (newLnL - curLnL) + (newLnP - curLnP) + lnProposalRatio)
            {
            curLnL = newLnL;
            curLnP = newLnP;
            manager.accept(update);
            numAccepted[which]++;
            std::string newTopology = topologyString(t->getRoot());
            if (newTopology != curTopology)
                numTopologyChanges++;
            curTopology = newTopology;
            }
        else
            manager.reject(update);
        freq[curTopology] += 1.0 / numIterations;
        meanLength += treeLength(t) / numIterations;
        if (n % 10000 == 0)
            {
            if (treesAreConsistent(treeParm, alns) == false)
                numInconsistent++;
            maxLnLDifference = std::max(maxLnLDifference, std::fabs(freshLnLikelihood() - curLnL));
            }
        }
    double distance = topologyDistance(freq, reference);
    std::string best;
    double bestP = 0.0;
    for (auto& [key, val] : reference)
        if (val > bestP)
            {
            bestP = val;
            best = key;
            }
    std::cout << "   The topology move and the branch-length move with the data, " << numIterations << " iterations" << std::endl;
    std::cout << "      acceptance rate of the topology move: " << static_cast<double>(numAccepted[0]) / numProposed[0] << std::endl;
    std::cout << "      acceptance rate of the branch-length move: " << static_cast<double>(numAccepted[1]) / numProposed[1] << std::endl;
    std::cout << "      changes of topology: " << numTopologyChanges << std::endl;
    std::cout << "      most probable topology: " << best << ", probability " << bestP << " by importance sampling, " << freq[best] << " in the chain" << std::endl;
    std::cout << "      total variation distance between the two sets of topology probabilities: " << distance << " (limit 0.02)" << std::endl;
    std::cout << "      posterior mean of the tree length: " << meanLength << ", by importance sampling " << referenceLength << " (limit 0.01)" << std::endl;
    std::cout << "      largest difference between the likelihood carried along and computed from nothing: " << maxLnLDifference << " (limit 1e-6)" << std::endl;
    std::cout << "      checks of the trees that failed: " << numInconsistent << std::endl;
    if (!(distance < 0.02) || !(std::fabs(meanLength - referenceLength) < 0.01) || !(maxLnLDifference < 1.0e-6) ||
        numInconsistent > 0 || numTopologyChanges == 0)
        passed = false;
    }

    return passed;
}

/* Test "branchfactors": each line of the reference file has lambda, mu
   and the branch length, then B, E, H and N to 21 digits. */
static bool testBranchFactors(const std::string& fileName) {

    const double limit = 1.0e-12;
    std::ifstream ifs(fileName);
    std::string line;
    const char* names[4] = { "B", "E", "H", "N" };
    double maxError[4] = { 0.0, 0.0, 0.0, 0.0 };
    size_t numLines = 0, numNegative = 0;
    while (std::getline(ifs, line))
        {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream is(line);
        double lambda, mu, t, ref[4];
        if (!(is >> lambda >> mu >> t >> ref[0] >> ref[1] >> ref[2] >> ref[3]))
            continue;
        TKF91::BranchFactors f = TKF91::branchFactors(lambda, mu, t);
        double val[4] = { f.birth, f.extinction, f.homologous, f.nonHomologous };
        for (int i=0; i<4; i++)
            {
            if (val[i] < 0.0)
                numNegative++;
            maxError[i] = std::max(maxError[i], std::fabs(val[i] - ref[i]) / ref[i]);
            }
        numLines++;
        }
    std::cout << "   rates and branch lengths compared: " << numLines << std::endl;
    bool passed = (numLines > 0 && numNegative == 0);
    for (int i=0; i<4; i++)
        {
        std::cout << "   largest relative error in " << names[i] << ": " << maxError[i] << " (limit " << limit << ")" << std::endl;
        if (!(maxError[i] < limit))
            passed = false;
        }
    std::cout << "   negative values: " << numNegative << std::endl;
    return passed;
}

int main(int argc, char* argv[]) {

    if (argc == 3 && std::string(argv[1]) == "branchfactors")
        return report("branch factors B, E, H and N", testBranchFactors(argv[2])) ? 0 : 1;

    if (argc != 4 && !(argc == 3 && std::string(argv[1]) == "topology"))
        {
        std::cout << "usage: tt2tests <likelihood|alignment|branchprior|indelrates> toy3.json toy3_reference.txt" << std::endl;
        std::cout << "       tt2tests subtrees toy4.json toy4_reference.txt" << std::endl;
        std::cout << "       tt2tests topology toy5.json" << std::endl;
        std::cout << "       tt2tests branchfactors branch_factors_reference.txt" << std::endl;
        return 1;
        }
    std::string test = argv[1];

    // read the data and the reference values
    JsonData& jd = JsonData::jsonInstance();
    jd.readJsonFile(argv[2]);
    std::map<std::string,double> ref;
    if (test != "subtrees" && test != "topology")
        ref = readReference(argv[3]);
    if (test != "subtrees" && test != "topology" && ref.empty() == true)
        {
        std::cout << "Could not read reference values from \"" << argv[3] << "\"" << std::endl;
        return 1;
        }

    // make the model and set the tree and the rates to the test values
    ThreadPool pool;
    RandomVariable rng(20031);
    Model model(&rng, jc69, &pool);
    if (setTestValues(model) == false)
        return 1;
    std::cout << std::defaultfloat << std::setprecision(6);

    bool passed = false;
    if (test == "likelihood")
        passed = report("likelihood of every alignment", testLikelihood(model, ref));
    else if (test == "alignment")
        passed = report("alignment move", testAlignmentMove(model, rng, ref));
    else if (test == "branchprior")
        passed = report("branch-length draw from the prior", testBranchPrior(model, rng));
    else if (test == "indelrates")
        passed = report("indel-rate moves", testIndelRates(model, rng));
    else if (test == "subtrees")
        passed = report("trees of words that lack taxa", testSubtrees(model, rng, argv[3]));
    else if (test == "topology")
        passed = report("topology move", testTopology(model, rng));
    else
        std::cout << "Unknown test \"" << test << "\"" << std::endl;

    return passed ? 0 : 1;
}
