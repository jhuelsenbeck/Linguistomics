/* Tests for the TKF91 likelihood, the trees and the MCMC moves.

   Most of the tests use a three-taxon case that is small enough to
   enumerate: the file toy3.json holds every column-ordered alignment of
   three short sequences (101 of them), one per word, and
   toy3_reference.txt holds the log probability of each, computed by the
   independent Python version in tkf91_reference.py.

   usage: tt2tests <test> toy3.json toy3_reference.txt
          tt2tests subtrees toy4.json toy4_reference.txt
          tt2tests gammashape toy3.json toy3_gamma_reference.txt
          tt2tests topology toy5.json
          tt2tests branchfactors branch_factors_reference.txt
          tt2tests tiprobs tiprobs_reference.txt
          tt2tests generalmodel toy4.json
          tt2tests paths
          tt2tests families
          tt2tests histories toy4.json [toy4_gamma_reference.txt]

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

   The tests "likelihood", "alignment" and "subtrees" can also be run with
   toy3_gamma_reference.txt and toy4_gamma_reference.txt. Those files give
   a shape parameter and a number of rate categories in their first lines,
   and their values are for gamma-distributed substitution rates. The
   model is then made with that number of categories.

   The test "gammashape" needs one of those files. It checks

     - the rates of the categories against the values in the file;
     - the move on the shape parameter (UpdateGammaShape) with the prior
       alone as the target, and its draw from the prior, against the
       exact mean, variance and one quantile of the prior;
     - the move with the data, everything else held fixed, against the
       posterior of the shape parameter found by numerical integration,
       and the likelihood the chain carries along against the likelihood
       computed from nothing.

   The test "branchfactors" does not use the toy case. It compares B, E, H
   and N of TKF91BranchFactors.hpp with values computed with 300 digits,
   for a grid of rates and branch lengths that includes very short branches
   and insertion rates very close to the deletion rate.

   The test "tiprobs" is about the transition probabilities of the gtr and
   custom models, which come from the eigen system of the rate matrix (see
   RateMatrix.hpp). It needs no model. It checks

     - the probabilities of two rate matrices, for branch lengths from
       1e-9 to 50, against values computed with 80 digits by
       tkf91_reference.py: the error of every entry, and the relative
       error of every entry between states with a positive
       exchangeability;
     - the eigen decomposition from LAPACK against the Jacobi method that
       is used where there is no LAPACK, for 84 states;
     - for 84 states: the Pade method, the closed form when all
       exchangeabilities are equal, P(s) P(t) = P(s + t), detailed
       balance, and the row sums;
     - that the eigen system is marked as not usable when the frequencies
       are very unequal or when it is switched off, and that it is
       restored with the rate matrix.

   The test "generalmodel" makes the model of toy4.json with the gtr
   substitution model, and compares the likelihood of every word computed
   with the eigen system and with the Pade method, for ten draws of the
   frequencies and exchangeabilities.

   The test "paths" is about the substitutions the stochastic mapper puts
   on a branch when the states at both ends are known
   (TKF91StochasticMapping::sampleEndpointConditionedPath). It needs no
   model and no file. For a rate matrix with five states, one of them
   rare, it draws 300,000 histories in each of seven cases and compares

     - the mean time spent in each state,
     - the mean number of substitutions of each kind,
     - the fraction of histories with no substitution

   with their exact values, which are integrals of products of transition
   probabilities (Hobolth and Jensen 2011) and are computed here by
   Simpson's rule. One case has an end state that is reached with
   probability 2e-7, which a method that simulates forward and rejects
   cannot do in a million tries. Every history must also start and end in the given states
   and have its events in order.

   The test "families" is about the insertions and deletions the mapper
   puts on a branch (TKF91StochasticMapping::sampleFamily). It needs no
   model and no file. A family is a link at the upper end of a branch and
   the links inserted, directly or through other inserted links, to its
   right. The mapper draws a family given whether its first link is at the
   lower end and how many of its other links are. The test simulates the
   birth-death process of a family with nothing given, a step at a time,
   sorts the results by those two numbers, and compares each class with
   draws of the mapper for the class:

     - the number of links inserted and the number deleted,
     - the sum of the insertion times and the sum of the lifetimes,
     - the deletion time of the first link,
     - the insertion times of the leftmost and the rightmost link at the
       lower end.

   It does so for a link that can be deleted and for the one that cannot,
   and for three pairs of rates and a branch length. Every family the
   mapper draws must also give its links at the lower end in the right
   order when its insertions are applied one after the other.

   The test "histories" draws histories of every word of toy4.json and
   checks each one through its JSON record, as a reader of the mapping
   files would: on every branch, the events applied in order to the links
   at the upper end must give the links at the lower end, with their
   states; the times must be in order and on the branch; the links at a
   tip must be the residues of the taxon in the alignment; a link must be
   inserted at most once, and deleted at most once on a branch. It prints
   the mean numbers of events. With a gamma reference file the model has that
   number of rate categories.

   The program returns 0 when the test passes and 1 when it fails.
   Run all of them with "make test". */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "Alignment.hpp"
#if defined(__APPLE__)
#include "CtmcAccelerated.hpp"
#endif
#include "JsonData.hpp"
#include "LikelihoodCalculator.hpp"
#include "MathCache.hpp"
#include "Model.hpp"
#include "Node.hpp"
#include "ParameterAlignment.hpp"
#include "ParameterExchangeabilities.hpp"
#include "ParameterFrequencies.hpp"
#include "ParameterGammaShape.hpp"
#include "ParameterIndelRates.hpp"
#include "ParameterTree.hpp"
#include "PIPLikelihood.hpp"
#include "RandomVariable.hpp"
#include "RateMatrix.hpp"
#include "TKF91BranchFactors.hpp"
#include "TKF91StochasticMapping.hpp"
#include "Threads.hpp"
#include "TransitionProbabilities.hpp"
#include "Tree.hpp"
#include "UpdateAlignment.hpp"
#include "UpdateBranchLength.hpp"
#include "UpdateGammaShape.hpp"
#include "UpdateIndelRates.hpp"
#include "UpdateManager.hpp"
#include "UpdateTopology.hpp"
#include "UserSettings.hpp"

/* Gamma-distributed substitution rates, when the reference file asks for
   them: the shape parameter, the number of categories and the rates of
   the categories as computed by tkf91_reference.py. */
static double               testAlpha = 0.0;
static int                  testNumCategories = 1;
static std::vector<double>  testRates;

/* Read the lines "#gamma alpha <a> categories <K>" and "#rate <k> <r>" of
   a reference file. A file without them is for one rate. */
static void readGammaHeader(const std::string& fileName) {

    std::ifstream ifs(fileName);
    std::string line;
    while (std::getline(ifs, line))
        {
        std::istringstream is(line);
        std::string word, key1, key2;
        is >> word;
        if (word == "#gamma")
            is >> key1 >> testAlpha >> key2 >> testNumCategories;
        else if (word == "#rate")
            {
            size_t k = 0;
            double r = 0.0;
            if (is >> k >> r)
                testRates.push_back(r);
            }
        }
}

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
   values in the JSON file ("TestBrlens", "TestLambda", "TestMu"), and
   the gamma shape parameter, if the model has one, to the value in the
   reference file. */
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
    ParameterGammaShape* gammaParm = model.findParameter<ParameterGammaShape>();
    if (gammaParm != nullptr)
        {
        gammaParm->setShape(testAlpha);
        gammaParm->keep();
        }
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

/* Test "pip": the log likelihood of every word under the Poisson Indel
   Process (PIPLikelihood) against the values of Tests/pip_reference.py.
   Line i of the reference file belongs to word i of the JSON file, and
   the last thing on the line is the value. A word that lacks taxa has the
   tree of the taxa it has. */
static bool testPIP(Model& model, const std::string& refFileName) {

    std::vector<double> ref;
    std::ifstream ifs(refFileName);
    std::string line;
    while (std::getline(ifs, line))
        {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream is(line);
        std::string word, last;
        while (is >> word)
            last = word;
        ref.push_back(std::stod(last));
        }
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    if (ref.empty() == true || ref.size() != alns.size())
        {
        std::cout << "   " << ref.size() << " reference values for " << alns.size() << " words" << std::endl;
        return false;
        }
    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    ParameterIndelRates* indelParm = model.findParameter<ParameterIndelRates>();
    ParameterFrequencies* freqParm = model.findParameter<ParameterFrequencies>();
    double maxDiff = 0.0;
    for (size_t i=0; i<alns.size(); i++)
        {
        PIPLikelihood calc(model.getTiProbs(), alns[i], treeParm, indelParm, freqParm);
        calc.run();
        maxDiff = std::max(maxDiff, std::fabs(calc.getResult() - ref[i]));
        // the same value when it is computed again
        const double first = calc.getResult();
        calc.run();
        if (calc.getResult() != first)
            {
            std::cout << "   word " << i << ": another value the second time" << std::endl;
            return false;
            }
        }
    std::cout << "   words compared: " << alns.size() << std::endl;
    std::cout << "   largest difference in log likelihood: " << maxDiff << " (limit 1e-8)" << std::endl;
    return maxDiff < 1.0e-8;
}

/* Test "timing": the time of one likelihood of a word under TKF91
   (LikelihoodCalculator) and under the Poisson Indel Process
   (PIPLikelihood), on one thread, for a case of pip_timing.py. The value
   under PIP is compared with the reference file. TKF91 is left out when
   the tree has more than 32 taxa, which it cannot hold, or when maxTaxaTKF91
   on the command line is smaller than the number of taxa. */
static bool testTiming(Model& model, const std::string& refFileName, size_t maxTaxaTKF91) {

    std::vector<double> ref;
    std::ifstream ifs(refFileName);
    std::string line;
    while (std::getline(ifs, line))
        {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream is(line);
        std::string word, last;
        while (is >> word)
            last = word;
        ref.push_back(std::stod(last));
        }
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    if (ref.size() != alns.size() || alns.empty() == true)
        return false;
    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    ParameterIndelRates* indelParm = model.findParameter<ParameterIndelRates>();
    ParameterFrequencies* freqParm = model.findParameter<ParameterFrequencies>();

    typedef std::chrono::steady_clock Clock;
    double seconds[2] = { 0.0, 0.0 };       // TKF91, PIP
    long numRuns[2] = { 0, 0 };
    double maxDiff = 0.0, numColumns = 0.0;
    size_t numTaxa = 0;
    bool finite = true;
    for (size_t i=0; i<alns.size(); i++)
        {
        numTaxa = alns[i]->getAlignment()->getNumTaxa();
        numColumns += (double)alns[i]->getAlignment()->getNumSegments();
        LikelihoodTask* calc[2] = { nullptr, nullptr };
        if (numTaxa <= 32 && numTaxa <= maxTaxaTKF91)
            calc[0] = new LikelihoodCalculator(model.getTiProbs(), alns[i], treeParm, indelParm, freqParm);
        calc[1] = new PIPLikelihood(model.getTiProbs(), alns[i], treeParm, indelParm, freqParm);
        for (int k=0; k<2; k++)
            {
            if (calc[k] == nullptr)
                continue;
            calc[k]->run();         // (the first run makes what is kept between runs)
            Clock::time_point start = Clock::now();
            double elapsed = 0.0;
            long n = 0;
            do  {
                calc[k]->run();
                n++;
                elapsed = std::chrono::duration<double>(Clock::now() - start).count();
                } while (elapsed < 0.05 || n < 3);
            seconds[k] += elapsed;
            numRuns[k] += n;
            if (calc[k]->getResult() < -1.0e99)
                finite = false;
            }
        maxDiff = std::max(maxDiff, std::fabs(calc[1]->getResult() - ref[i]) / std::fabs(ref[i]));
        delete calc[0];
        delete calc[1];
        }
    std::cout << "   TIMING taxa " << numTaxa << " columns " << numColumns / alns.size();
    if (numRuns[0] > 0)
        std::cout << " tkf91 " << 1.0e6 * seconds[0] / numRuns[0];
    else
        std::cout << " tkf91 -";
    std::cout << " pip " << 1.0e6 * seconds[1] / numRuns[1] << " (microseconds for one likelihood)" << std::endl;
    std::cout << "   largest relative difference of the PIP log likelihood from the reference: " << maxDiff << " (limit 1e-9)" << std::endl;
    return finite && maxDiff < 1.0e-9;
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

/* Test "columns": the words of the JSON file are alignments that were
   simulated under the model, with the tree and the rates of the file.
   With those held fixed, the alignment move is run on every word. The
   alignments it visits are then draws from the same distribution, given
   the sequences, as the alignment that was simulated, so over many words
   the mean number of columns visited is the mean number simulated. The
   difference is reported in units of its standard error (z). */
static bool testColumns(Model& model, RandomVariable& rng) {

    const long numIterations = 4000, burn = 1000;
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    if (alns.size() < 50)
        {
        std::cout << "   this test needs at least 50 words" << std::endl;
        return false;
        }
    double curLnL = model.lnLikelihood();
    model.keepLikelihoodCache();
    double sum = 0.0, sumSq = 0.0, sumTrue = 0.0, sumVisited = 0.0;
    long numAccepted = 0;
    for (ParameterAlignment* a : alns)
        {
        UpdateAlignment move(&model, &rng, a);
        const double numTrue = (double)a->getAlignment()->getNumSegments();
        double curLnP = model.lnPrior();
        double visited = 0.0;
        for (long n=0; n<numIterations; n++)
            {
            double lnProposalRatio = move.update();
            model.markCognateDirty(a->getCognateIndex());
            double newLnL = model.lnLikelihood();
            double newLnP = model.lnPrior();
            if (std::log(rng.uniformRv()) < (newLnL - curLnL) + (newLnP - curLnP) + lnProposalRatio)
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
            if (n >= burn)
                visited += (double)a->getAlignment()->getNumSegments();
            }
        visited /= (double)(numIterations - burn);
        const double d = visited - numTrue;
        sum += d;
        sumSq += d * d;
        sumTrue += numTrue;
        sumVisited += visited;
        }
    const double w = (double)alns.size();
    const double mean = sum / w;
    const double sd = std::sqrt((sumSq - w * mean * mean) / (w - 1.0));
    const double z = mean / (sd / std::sqrt(w));
    std::cout << "   words: " << alns.size() << ", " << numIterations << " iterations each, acceptance rate " << (double)numAccepted / (w * numIterations) << std::endl;
    std::cout << "   mean number of columns simulated: " << sumTrue / w << std::endl;
    std::cout << "   mean number of columns visited:   " << sumVisited / w << std::endl;
    std::cout << "   difference: " << mean << ", standard error " << sd / std::sqrt(w) << ", z = " << z << " (limit 4)" << std::endl;
    return std::fabs(z) < 4.0;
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

/* Test "rates": the words of the JSON file are alignments that were
   simulated under the model, with the tree and the rates of the file.
   With the tree held fixed, the indel-rate move and the alignment move
   are run together, from the simulated values. The rates that are
   sampled should be those of the simulation: each mean is to be within
   four posterior standard deviations of it. With withBranches the
   branch-length move is run too. */
static bool testSimulatedRates(Model& model, RandomVariable& rng, bool withBranches) {

    JsonData& jd = JsonData::jsonInstance();
    // the exact posterior means and standard deviations, if the file has them (pip_posterior.py)
    const bool hasExact = (jd.getJsonPointer("PosteriorLambdaMean") != nullptr);
    // ("TestSweeps" in the file gives another length; the means of ten parts of the run are then printed)
    const bool hasSweeps = (jd.getJsonPointer("TestSweeps") != nullptr);
    const long numSweeps = (hasSweeps == true) ? jd.getValue<long>("TestSweeps") : ((hasExact == true) ? 30000 : 1500);
    const long burn = numSweeps / 5;
    const double trueLambda = jd.getValue<double>("TestLambda");
    const double trueMu = jd.getValue<double>("TestMu");
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    ParameterIndelRates* indelParm = model.findParameter<ParameterIndelRates>();
    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    UpdateIndelRates indelMove(&model, &rng, indelParm);
    indelMove.setUpdateTuningParameter(0, (hasExact == true) ? 0.3 : 0.1);
    UpdateBranchLength branchMove(&model, &rng, treeParm);
    std::vector<UpdateAlignment*> alnMoves;
    for (ParameterAlignment* a : alns)
        alnMoves.push_back(new UpdateAlignment(&model, &rng, a));

    double curLnL = model.lnLikelihood();
    model.keepLikelihoodCache();
    double curLnP = model.lnPrior();
    Moments m, part;
    double sumLength = 0.0, sumColumns = 0.0, firstColumns = 0.0;
    for (ParameterAlignment* a : alns)
        firstColumns += (double)a->getAlignment()->getNumSegments();
    long numTried[3] = {0, 0, 0}, numAccepted[3] = {0, 0, 0};
    for (long sweep=0; sweep<numSweeps; sweep++)
        {
        const int numMoves = (int)alns.size() * 2 + 5 + ((withBranches == true) ? 5 : 0);
        for (int i=0; i<numMoves; i++)
            {
            int kind = 0;
            double lnProposalRatio = 0.0;
            Parameter* parm = nullptr;
            if (i < (int)alns.size() * 2)
                {
                size_t w = (size_t)(i % (int)alns.size());
                lnProposalRatio = alnMoves[w]->update();
                model.markCognateDirty(alns[w]->getCognateIndex());
                parm = alns[w];
                }
            else if (i < (int)alns.size() * 2 + 5)
                {
                kind = 1;
                lnProposalRatio = indelMove.update();
                model.markAllCognatesDirty();
                parm = indelParm;
                }
            else
                {
                kind = 2;
                lnProposalRatio = branchMove.update();
                model.getTiProbs()->updateAllBranches();
                model.markAllCognatesDirty();
                parm = treeParm;
                }
            double newLnL = model.lnLikelihood();
            double newLnP = model.lnPrior();
            numTried[kind]++;
            if (std::log(rng.uniformRv()) < (newLnL - curLnL) + (newLnP - curLnP) + lnProposalRatio)
                {
                curLnL = newLnL;
                curLnP = newLnP;
                parm->keep();
                if (kind == 2)
                    model.getTiProbs()->keep();
                model.keepLikelihoodCache();
                numAccepted[kind]++;
                }
            else
                {
                parm->restore();
                if (kind == 2)
                    {
                    model.getTiProbs()->updateAllBranches();
                    model.getTiProbs()->keep();
                    }
                model.restoreLikelihoodCache();
                }
            }
        part.add(indelParm->getInsertionRate(), indelParm->getDeletionRate());
        if (hasSweeps == true && (sweep + 1) % (numSweeps / 10) == 0)
            {
            double columns = 0.0, length = 0.0;
            for (ParameterAlignment* a : alns)
                columns += (double)a->getAlignment()->getNumSegments();
            Tree* t = treeParm->getTree();
            for (Node* p : t->getPostOrder())
                {
                if (p != t->getRoot())
                    length += p->getBranchLength();
                }
            std::cout << "   sweeps to " << sweep + 1 << ": lambda " << part.meanLambda() << ", mu " << part.meanMu() << ", columns now " << columns / alns.size()
                      << ", tree length now " << length << ", lnL " << curLnL << std::endl;
            part = Moments();
            }
        if (sweep >= burn)
            {
            m.add(indelParm->getInsertionRate(), indelParm->getDeletionRate());
            double length = 0.0;
            Tree* t = treeParm->getTree();
            for (Node* p : t->getPostOrder())
                {
                if (p != t->getRoot())
                    length += p->getBranchLength();
                }
            sumLength += length;
            for (ParameterAlignment* a : alns)
                sumColumns += (double)a->getAlignment()->getNumSegments();
            }
        }
    for (UpdateAlignment* u : alnMoves)
        delete u;

    const double n = (double)(numSweeps - burn);
    const double zLambda = (m.meanLambda() - trueLambda) / std::sqrt(m.varLambda());
    const double zMu = (m.meanMu() - trueMu) / std::sqrt(m.varMu());
    std::cout << "   acceptance rates: alignment " << (double)numAccepted[0] / numTried[0] << ", indel rates " << (double)numAccepted[1] / numTried[1];
    if (withBranches == true)
        std::cout << ", branch lengths " << (double)numAccepted[2] / numTried[2];
    std::cout << std::endl;
    std::cout << "   columns for each word: " << firstColumns / alns.size() << " simulated, " << sumColumns / (n * alns.size()) << " sampled" << std::endl;
    if (withBranches == true)
        std::cout << "   tree length sampled: " << sumLength / n << std::endl;
    std::cout << "   lambda: " << trueLambda << " simulated, " << m.meanLambda() << " sampled, sd " << std::sqrt(m.varLambda()) << ", z = " << zLambda << std::endl;
    std::cout << "   mu:     " << trueMu << " simulated, " << m.meanMu() << " sampled, sd " << std::sqrt(m.varMu()) << ", z = " << zMu << " (limit 4)" << std::endl;
    if (hasExact == true && withBranches == false)
        {
        const double exact[4] = { jd.getValue<double>("PosteriorLambdaMean"), jd.getValue<double>("PosteriorLambdaSd"),
                                  jd.getValue<double>("PosteriorMuMean"), jd.getValue<double>("PosteriorMuSd") };
        const double sampled[4] = { m.meanLambda(), std::sqrt(m.varLambda()), m.meanMu(), std::sqrt(m.varMu()) };
        const char* const what[4] = { "mean of lambda", "sd of lambda  ", "mean of mu    ", "sd of mu      " };
        std::cout << std::fixed << std::setprecision(5);
        std::cout << "   the posterior distribution, from every alignment of every word (pip_posterior.py):" << std::endl;
        bool good = true;
        for (int i=0; i<4; i++)
            {
            // in units of the exact standard deviation of the rate
            const double d = (sampled[i] - exact[i]) / exact[(i / 2) * 2 + 1];
            std::cout << "      " << what[i] << "  exact " << exact[i] << "  sampled " << sampled[i] << "  difference " << d << " sd" << std::endl;
            if (std::fabs(d) > 0.06)
                good = false;
            }
        std::cout << std::defaultfloat << std::setprecision(6);
        std::cout << "   limit: 0.06 sd" << std::endl;
        return good;
        }
    return std::fabs(zLambda) < 4.0 && std::fabs(zMu) < 4.0;
}

static double largestDistanceDifference(ParameterTree* treeParm, std::vector<ParameterAlignment*>& alns);

/* Test "branches": the branch-length move with data. The alignments and
   the two rates are fixed at the values of the JSON file, so only the
   branch lengths change. Some words lack a taxon: their trees have a
   branch that is the sum of two branches of the whole tree. The means and
   standard deviations of the branch lengths visited are compared with
   those of the exact posterior distribution, which pip_branches.py finds
   by summing over a grid ("PosteriorBrlenMean", "PosteriorBrlenSd"). The
   standard error of each mean is from the means of 50 parts of the run. */
static bool testBranches(Model& model, RandomVariable& rng) {

    JsonData& jd = JsonData::jsonInstance();
    if (jd.getJsonPointer("PosteriorBrlenMean") == nullptr || jd.getJsonPointer("PosteriorBrlenSd") == nullptr)
        {
        std::cout << "   this test needs the exact posterior means and standard deviations of the branch lengths" << std::endl;
        return false;
        }
    const nlohmann::json exactMean = *jd.getJsonPointer("PosteriorBrlenMean");
    const nlohmann::json exactSd = *jd.getJsonPointer("PosteriorBrlenSd");
    const long numMoves = (jd.getJsonPointer("TestSweeps") != nullptr) ? jd.getValue<long>("TestSweeps") : 600000;
    const long burn = numMoves / 10, numParts = 50;
    const long partLength = (numMoves - burn) / numParts;

    ParameterTree* treeParm = model.findParameter<ParameterTree>();
    UpdateBranchLength move(&model, &rng, treeParm);
    Tree* t = treeParm->getTree();
    std::vector<Node*> nodes;
    std::vector<std::string> keys;
    for (Node* p : t->getPostOrder())
        {
        if (p == t->getRoot())
            continue;
        nodes.push_back(p);
        keys.push_back(leafSet(p));
        if (exactMean.contains(keys.back()) == false)
            {
            std::cout << "   no exact value for the branch \"" << keys.back() << "\"" << std::endl;
            return false;
            }
        }
    const size_t nb = nodes.size();
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    bool good = true;

    // the target itself: log likelihood plus log prior against the log density of pip_branches.py, as differences from the first set
    if (jd.getJsonPointer("DensityCheck") != nullptr)
        {
        const nlohmann::json sets = *jd.getJsonPointer("DensityCheck");
        std::vector<double> start(nb);
        for (size_t i=0; i<nb; i++)
            start[i] = nodes[i]->getBranchLength();
        double first = 0.0, firstExact = 0.0, largest = 0.0;
        for (size_t k=0; k<=sets.size(); k++)
            {
            for (size_t i=0; i<nb; i++)
                treeParm->setBranchLength(nodes[i], (k < sets.size()) ? sets[k]["Brlens"][keys[i]].get<double>() : start[i]);
            treeParm->keep();
            model.getTiProbs()->updateAllBranches();
            model.getTiProbs()->keep();
            model.markAllCognatesDirty();
            if (k == sets.size())
                break;          // (the branch lengths are back at their starting values)
            const double value = model.lnLikelihood() + model.lnPrior();
            const double exact = sets[k]["LnDensity"].get<double>();
            if (k == 0)
                {
                first = value;
                firstExact = exact;
                }
            largest = std::max(largest, std::fabs((value - first) - (exact - firstExact)));
            }
        std::cout << "   log likelihood + log prior at " << sets.size() << " sets of branch lengths, against pip_branches.py: largest difference " << largest << " (limit 1e-5)" << std::endl;
        if (!(largest < 1.0e-5))
            good = false;
        }

    double curLnL = model.lnLikelihood();
    model.keepLikelihoodCache();
    double curLnP = model.lnPrior();
    double largestDistance = 0.0;
    std::vector<double> sum(nb, 0.0), sumSq(nb, 0.0), partSum(nb, 0.0), partMeans(nb * (size_t)numParts, 0.0);
    long numAccepted = 0, numKept = 0;
    for (long n=0; n<numMoves; n++)
        {
        double lnProposalRatio = move.update();
        model.getTiProbs()->updateAllBranches();
        model.markAllCognatesDirty();
        double newLnL = model.lnLikelihood();
        double newLnP = model.lnPrior();
        if (std::log(rng.uniformRv()) < (newLnL - curLnL) + (newLnP - curLnP) + lnProposalRatio)
            {
            curLnL = newLnL;
            curLnP = newLnP;
            treeParm->keep();
            model.getTiProbs()->keep();
            model.keepLikelihoodCache();
            numAccepted++;
            }
        else
            {
            treeParm->restore();
            model.getTiProbs()->updateAllBranches();
            model.getTiProbs()->keep();
            model.restoreLikelihoodCache();
            }
        // the trees of the words that lack a taxon follow the whole tree, after a move kept and after a move undone
        if (n % 500 == 0)
            largestDistance = std::max(largestDistance, largestDistanceDifference(treeParm, alns));
        if (n < burn || numKept >= partLength * numParts)
            continue;
        for (size_t i=0; i<nb; i++)
            {
            const double v = nodes[i]->getBranchLength();
            sum[i] += v;
            sumSq[i] += v * v;
            partSum[i] += v;
            }
        numKept++;
        if (numKept % partLength == 0)
            {
            for (size_t i=0; i<nb; i++)
                {
                partMeans[i * (size_t)numParts + (size_t)(numKept / partLength - 1)] = partSum[i] / (double)partLength;
                partSum[i] = 0.0;
                }
            }
        }

    // the likelihood kept along the way is the likelihood of the tree as it is now
    model.markAllCognatesDirty();
    const double freshLnL = model.lnLikelihood();
    if (!(std::fabs(freshLnL - curLnL) < 1.0e-6 * std::fabs(curLnL)) || !(largestDistance < 1.0e-9))
        good = false;

    std::cout << "   moves: " << numMoves << ", acceptance rate " << (double)numAccepted / (double)numMoves << std::endl;
    std::cout << "   largest difference between a distance in the tree of a word and in the whole tree: " << largestDistance << " (limit 1e-9)" << std::endl;
    std::cout << "   log likelihood kept " << curLnL << ", computed again " << freshLnL << std::endl;
    std::cout << std::fixed << std::setprecision(5);
    for (size_t i=0; i<nb; i++)
        {
        const double n = (double)numKept;
        const double mean = sum[i] / n;
        const double sd = std::sqrt((sumSq[i] - n * mean * mean) / (n - 1.0));
        double v = 0.0;
        for (long k=0; k<numParts; k++)
            {
            const double d = partMeans[i * (size_t)numParts + (size_t)k] - mean;
            v += d * d;
            }
        const double se = std::sqrt(v / (double)(numParts - 1) / (double)numParts);
        const double em = exactMean[keys[i]].get<double>(), es = exactSd[keys[i]].get<double>();
        const double dMean = (mean - em) / es, dSd = (sd - es) / es;
        std::cout << "   branch above " << std::setw(5) << keys[i] << ": mean exact " << em << " sampled " << mean << " (difference " << dMean << " sd, "
                  << (mean - em) / se << " standard errors); sd exact " << es << " sampled " << sd << " (difference " << dSd << " sd)" << std::endl;
        if (std::fabs(dMean) > 0.04 || std::fabs(dSd) > 0.04)
            good = false;
        }
    std::cout << std::defaultfloat << std::setprecision(6);
    std::cout << "   limit: 0.04 sd" << std::endl;
    return good;
}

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

    // TKF91: the two rates are ordered, lambda < mu. The Poisson Indel
    // Process: they are free, and have their exponential distributions.
    const bool ordered = (UserSettings::userSettings().getUsePIP() == false);
    double exactMeanLambda = 1.0 / (a + b);
    double exactVarLambda  = 1.0 / ((a + b) * (a + b));
    double exactMeanMu     = exactMeanLambda + 1.0 / b;
    double exactVarMu      = exactVarLambda + 1.0 / (b * b);
    if (ordered == false)
        {
        exactMeanLambda = 1.0 / a;
        exactVarLambda  = 1.0 / (a * a);
        exactMeanMu     = 1.0 / b;
        exactVarMu      = 1.0 / (b * b);
        }

    ParameterIndelRates indelParm(&model, &rng, "Test Indel Rates", a, b, ordered);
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
        const TaxonMask& mask = a->getTaxonMask();
        Tree* t = treeParm->getTree(mask);
        Node* root = t->getRoot();
        size_t first = 0;
        while (first < taxa.size() && mask.isSet(first) == false)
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

/* Test "gammashape": see the comment at the top of the file. */
static bool testGammaShape(Model& model, RandomVariable& rng) {

    ParameterGammaShape* gammaParm = model.findParameter<ParameterGammaShape>();
    if (gammaParm == nullptr)
        {
        std::cout << "The reference file does not ask for gamma-distributed rates" << std::endl;
        return false;
        }
    bool passed = true;
    UpdateGammaShape move(&model, &rng, gammaParm);
    UpdateManager manager(&model, &rng);
    TransitionProbabilities* tiProbs = model.getTiProbs();

    // 1. the rates of the categories
    {
    const std::vector<double>& rates = gammaParm->getRates();
    double maxDiff = 0.0, mean = 0.0;
    for (size_t k=0; k<rates.size(); k++)
        {
        mean += rates[k] / rates.size();
        if (k < testRates.size())
            maxDiff = std::max(maxDiff, std::fabs(rates[k] - testRates[k]));
        }
    std::cout << "   Rates of the " << rates.size() << " categories for alpha = " << gammaParm->getShape() << ":";
    for (double r : rates)
        std::cout << " " << r;
    std::cout << std::endl;
    std::cout << "      largest difference from the reference rates: " << maxDiff << " (limit 1e-9)" << std::endl;
    std::cout << "      mean rate minus one: " << (mean - 1.0) << " (limit 1e-12)" << std::endl;
    if (rates.size() != testRates.size() || !(maxDiff < 1.0e-9) || !(std::fabs(mean - 1.0) < 1.0e-12))
        passed = false;

    // the rates over the range of the shape parameter
    double worstMean = 0.0;
    bool ordered = true;
    for (double alpha = ParameterGammaShape::minShape; alpha <= ParameterGammaShape::maxShape; alpha *= 1.07)
        {
        gammaParm->setShape(alpha);
        const std::vector<double>& r = gammaParm->getRates();
        double m = 0.0;
        for (size_t k=0; k<r.size(); k++)
            {
            m += r[k] / r.size();
            if (!(r[k] >= 0.0) || (k > 0 && !(r[k] > r[k-1])))
                ordered = false;
            }
        worstMean = std::max(worstMean, std::fabs(m - 1.0));
        }
    gammaParm->restore();
    std::cout << "      alpha from " << ParameterGammaShape::minShape << " to " << ParameterGammaShape::maxShape
              << ": rates increase with the category: " << (ordered ? "yes" : "no")
              << ", largest |mean rate - 1|: " << worstMean << " (limit 1e-9)" << std::endl;
    if (ordered == false || !(worstMean < 1.0e-9))
        passed = false;
    }

    // the prior: exponential with rate lambda between a and b
    const double lambda = gammaParm->getPriorRate();
    const double a = ParameterGammaShape::minShape, b = ParameterGammaShape::maxShape;
    const double ea = std::exp(-lambda * a), eb = std::exp(-lambda * b);
    const double exactMean = (a * ea - b * eb) / (ea - eb) + 1.0 / lambda;
    const double exactSecond = (a * a * ea - b * b * eb) / (ea - eb) + 2.0 * exactMean / lambda;
    const double exactVar = exactSecond - exactMean * exactMean;
    const double quantilePoint = 0.2;
    const double exactBelow = (ea - std::exp(-lambda * quantilePoint)) / (ea - eb);

    // 2. the move, and the draw from the prior, with the prior alone as the target
    for (int which=0; which<2; which++)
        {
        // The limits below are about five standard deviations of the
        // estimates for the move, which is run with a wide step (3 on the
        // log scale) so that the chain forgets its past quickly.
        const long numIterations = (which == 0) ? 2000000 : 300000;
        const double usualTuning = move.getTuningParameter();
        if (which == 0)
            move.setUpdateTuningParameter(0, 3.0);
        RunningMoments m;
        double below = 0.0, maxSum = 0.0;
        long numAccepted = 0;
        double curLnP = gammaParm->lnPriorProbability();
        for (long n=0; n<numIterations; n++)
            {
            double lnProposalRatio = (which == 0) ? move.update() : move.updateFromPrior();
            double newLnP = gammaParm->lnPriorProbability();
            if (which == 1)
                maxSum = std::max(maxSum, std::fabs((newLnP - curLnP) + lnProposalRatio));
            if (std::log(rng.uniformRv()) < (newLnP - curLnP) + lnProposalRatio)
                {
                gammaParm->keep();
                curLnP = newLnP;
                numAccepted++;
                }
            else
                gammaParm->restore();
            m.add(gammaParm->getShape());
            if (gammaParm->getShape() < quantilePoint)
                below += 1.0 / numIterations;
            }
        std::cout << "   " << ((which == 0) ? "The move" : "The draw from the prior") << " with the prior alone as the target, " << numIterations << " iterations" << std::endl;
        std::cout << "      acceptance rate: " << static_cast<double>(numAccepted) / numIterations << std::endl;
        std::cout << "      mean of alpha: " << m.mean() << ", exact " << exactMean << " (limit 0.01)" << std::endl;
        std::cout << "      variance of alpha: " << m.variance() << ", exact " << exactVar << " (limit 0.02)" << std::endl;
        std::cout << "      fraction below " << quantilePoint << ": " << below << ", exact " << exactBelow << " (limit 0.005)" << std::endl;
        if (!(std::fabs(m.mean() - exactMean) < 0.01) || !(std::fabs(m.variance() - exactVar) < 0.02) || !(std::fabs(below - exactBelow) < 0.005))
            passed = false;
        move.setUpdateTuningParameter(0, usualTuning);
        if (which == 1)
            {
            std::cout << "      largest |log prior ratio + log proposal ratio|: " << maxSum << " (limit 1e-9)" << std::endl;
            if (!(maxSum < 1.0e-9) || numAccepted != numIterations)
                passed = false;
            }
        }

    // The likelihood of the present state, computed from nothing.
    auto freshLnLikelihood = [&]() {
        tiProbs->updateAllBranches();
        tiProbs->keep();
        model.markAllCognatesDirty();
        double lnL = model.lnLikelihood();
        model.keepLikelihoodCache();
        return lnL;
    };

    // 3a. the posterior of alpha by numerical integration over log alpha
    double exactPostMean = 0.0, exactPostBelowOne = 0.0;
    {
    const int numPoints = 400;
    const double lnA = std::log(a), lnB = std::log(b);
    const double h = (lnB - lnA) / numPoints;
    std::vector<double> x(numPoints), lnW(numPoints);
    double maxLnW = -1.0e300;
    for (int i=0; i<numPoints; i++)
        {
        x[i] = std::exp(lnA + (i + 0.5) * h);
        gammaParm->setShape(x[i]);
        gammaParm->keep();
        // the density of log alpha: likelihood times prior times alpha
        lnW[i] = freshLnLikelihood() + gammaParm->lnPriorProbability() + std::log(x[i]);
        maxLnW = std::max(maxLnW, lnW[i]);
        }
    double sum = 0.0;
    for (int i=0; i<numPoints; i++)
        {
        double w = std::exp(lnW[i] - maxLnW);
        sum += w;
        exactPostMean += w * x[i];
        if (x[i] < 1.0)
            exactPostBelowOne += w;
        }
    exactPostMean /= sum;
    exactPostBelowOne /= sum;
    }

    // 3b. the move with the data, everything else held fixed
    {
    gammaParm->setShape(testAlpha);
    gammaParm->keep();
    double curLnL = freshLnLikelihood();
    double curLnP = model.lnPrior();
    const long numIterations = 100000;
    double mean = 0.0, belowOne = 0.0, maxLnLDifference = 0.0;
    long numAccepted = 0;
    for (long n=0; n<numIterations; n++)
        {
        double lnProposalRatio = move.update();
        manager.updateDependants(&move);
        double newLnL = model.lnLikelihood();
        double newLnP = model.lnPrior();
        if (std::log(rng.uniformRv()) < (newLnL - curLnL) + (newLnP - curLnP) + lnProposalRatio)
            {
            curLnL = newLnL;
            curLnP = newLnP;
            manager.accept(&move);
            numAccepted++;
            }
        else
            manager.reject(&move);
        mean += gammaParm->getShape() / numIterations;
        if (gammaParm->getShape() < 1.0)
            belowOne += 1.0 / numIterations;
        if (n % 5000 == 0)
            maxLnLDifference = std::max(maxLnLDifference, std::fabs(freshLnLikelihood() - curLnL));
        }
    std::cout << "   The move with the data, " << numIterations << " iterations" << std::endl;
    std::cout << "      acceptance rate: " << static_cast<double>(numAccepted) / numIterations << std::endl;
    std::cout << "      posterior mean of alpha: " << mean << ", by numerical integration " << exactPostMean << " (limit 5% of the value)" << std::endl;
    std::cout << "      posterior probability that alpha is below 1: " << belowOne << ", by numerical integration " << exactPostBelowOne << " (limit 0.01)" << std::endl;
    std::cout << "      largest difference between the likelihood carried along and computed from nothing: " << maxLnLDifference << " (limit 1e-6)" << std::endl;
    if (!(std::fabs(mean - exactPostMean) < 0.05 * exactPostMean) || !(std::fabs(belowOne - exactPostBelowOne) < 0.01) || !(maxLnLDifference < 1.0e-6))
        passed = false;
    }

    return passed;
}

/* A time-reversible rate matrix that is filled from numbers the test
   gives: q_ij = r_ij pi_j, scaled to an average rate of one. */
class RateMatrixForTest : public RateMatrix {

    public:
                            RateMatrixForTest(size_t ns) : RateMatrix(ns), rates(ns * ns, 1.0), freqs(ns, 1.0 / ns) { }
        RateMatrixHelper*   getHelper(void) { return nullptr; }
        void                updateRateMatrix(void)
            {
            flipActiveValues();
            DoubleMatrix& q = *Q[activeMatrix];
            const size_t n = numStates;
            double average = 0.0;
            for (size_t i=0; i<n; i++)
                {
                double rowSum = 0.0;
                for (size_t j=0; j<n; j++)
                    {
                    if (i == j)
                        continue;
                    q(i,j) = rates[std::min(i,j) * n + std::max(i,j)] * freqs[j];
                    rowSum += q(i,j);
                    }
                q(i,i) = -rowSum;
                average += freqs[i] * rowSum;
                }
            for (size_t i=0; i<n*n; i++)
                q.begin()[i] /= average;
            updateEigenSystem(freqs.data());
            }
        std::vector<double> rates;      // r_ij for i < j at rates[i*n + j]
        std::vector<double> freqs;
};

/* The transition probabilities of a rate matrix by the Pade method, as the
   program computes them when the eigen system is not used. p is left
   empty where that method is not available. */
static void padeProbabilities(RateMatrix& rm, double t, std::vector<double>& p) {

    p.clear();
#   if defined(__APPLE__)
    const size_t n = rm.getNumStates();
    CtmcAccelerated ctmc(n, &rm);
    MathCache* cache = ctmc.allocateMathCache();
    DoubleMatrix out(n, n);
    const bool wasOn = RateMatrix::getUseEigenSystem();
    RateMatrix::setUseEigenSystem(false);
    ctmc.computeTransitionProbs(t, &out, cache);
    RateMatrix::setUseEigenSystem(wasOn);
    delete cache;
    p.assign(out.begin(), out.begin() + n * n);
#   endif
}

/* Test "tiprobs": see the comment at the top of the file. */
static bool testTransitionProbabilities(const std::string& fileName) {

    bool passed = true;
    std::vector<double> work;
    RateMatrix::setUseEigenSystem(true);

    // 1. against the values computed with 80 digits
    {
    std::ifstream ifs(fileName);
    std::string line;
    std::map<int,RateMatrixForTest*> matrices;
    std::map<int,double> maxRel, maxRelNoRate, maxAbs, maxRelPade, maxAbsPade;
    std::map<int,size_t> numRows;
    double lastT = -1.0;
    int lastMatrix = -1;
    std::vector<double> p, pPade;
    while (std::getline(ifs, line))
        {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream is(line);
        std::string word;
        int m = 0;
        is >> word >> m;
        if (word == "matrix")
            {
            size_t n = 0;
            is >> n;
            matrices[m] = new RateMatrixForTest(n);
            }
        else if (word == "freqs")
            {
            RateMatrixForTest* rm = matrices[m];
            for (size_t i=0; i<rm->getNumStates(); i++)
                is >> rm->freqs[i];
            }
        else if (word == "rates")
            {
            RateMatrixForTest* rm = matrices[m];
            const size_t n = rm->getNumStates();
            for (size_t i=0; i<n; i++)
                for (size_t j=i+1; j<n; j++)
                    is >> rm->rates[i * n + j];
            rm->updateRateMatrix();
            if (rm->eigenSystemIsUsable() == false)
                {
                std::cout << "   the eigen system of matrix " << m << " is not usable" << std::endl;
                passed = false;
                }
            }
        else if (word == "P")
            {
            RateMatrixForTest* rm = matrices[m];
            const size_t n = rm->getNumStates();
            double t = 0.0;
            size_t row = 0;
            is >> t >> row;
            if (t != lastT || m != lastMatrix)
                {
                p.assign(n * n, 0.0);
                if (rm->computeTransitionProbabilities(t, p.data(), work) == false)
                    {
                    std::cout << "   matrix " << m << ", t = " << t << ": no result from the eigen system" << std::endl;
                    passed = false;
                    }
                padeProbabilities(*rm, t, pPade);
                lastT = t;
                lastMatrix = m;
                }
            for (size_t j=0; j<n; j++)
                {
                double x = 0.0;
                is >> x;
                maxAbs[m] = std::max(maxAbs[m], std::fabs(p[row * n + j] - x));
                // a pair of states with an exchangeability of zero is counted apart
                if (row == j || rm->rates[std::min(row,j) * n + std::max(row,j)] > 0.0)
                    maxRel[m] = std::max(maxRel[m], std::fabs(p[row * n + j] - x) / x);
                else
                    maxRelNoRate[m] = std::max(maxRelNoRate[m], std::fabs(p[row * n + j] - x) / x);
                if (pPade.empty() == false)
                    {
                    maxAbsPade[m] = std::max(maxAbsPade[m], std::fabs(pPade[row * n + j] - x));
                    maxRelPade[m] = std::max(maxRelPade[m], std::fabs(pPade[row * n + j] - x) / x);
                    }
                }
            numRows[m]++;
            }
        }
    std::cout << "   Against values computed with 80 digits (branch lengths from 1e-9 to 50)" << std::endl;
    if (matrices.size() != 2)
        passed = false;
    for (auto& [m, rm] : matrices)
        {
        const size_t n = rm->getNumStates();
        double smallest = 1.0, largest = 0.0;
        for (double f : rm->freqs)
            {
            smallest = std::min(smallest, f);
            largest = std::max(largest, f);
            }
        std::cout << "      matrix " << m << ": " << n << " states, largest frequency over smallest " << largest / smallest << ", " << numRows[m] << " rows" << std::endl;
        std::cout << "         eigen system: largest error " << maxAbs[m] << " (limit 1e-12), largest relative error " << maxRel[m] << " (limit 1e-8)" << std::endl;
        if (maxRelNoRate.count(m) > 0)
            std::cout << "         eigen system, pairs of states with an exchangeability of zero: largest relative error " << maxRelNoRate[m] << " (not limited; see RateMatrix.hpp)" << std::endl;
        if (maxAbsPade.count(m) > 0)
            std::cout << "         Pade method:  largest error " << maxAbsPade[m] << ", largest relative error " << maxRelPade[m] << " (for comparison)" << std::endl;
        if (numRows[m] != 8 * n || !(maxAbs[m] < 1.0e-12) || !(maxRel[m] < 1.0e-8))
            passed = false;
        delete rm;
        }
    }

    // a rate matrix with 84 states
    const size_t n = 84;
    RandomVariable rng(84);
    RateMatrixForTest big(n);
    auto drawMatrix = [&](RateMatrixForTest& rm, bool equalRates) {
        const size_t ns = rm.getNumStates();
        double sum = 0.0;
        for (size_t i=0; i<ns; i++)
            {
            rm.freqs[i] = -std::log(rng.uniformRv()) + 0.01;
            sum += rm.freqs[i];
            }
        for (size_t i=0; i<ns; i++)
            rm.freqs[i] /= sum;
        for (size_t i=0; i<ns; i++)
            for (size_t j=i+1; j<ns; j++)
                rm.rates[i * ns + j] = (equalRates == true) ? 1.0 : -std::log(rng.uniformRv());
        rm.updateRateMatrix();
    };
    drawMatrix(big, false);
    const double times[6] = { 1.0e-6, 0.001, 0.03, 0.2, 1.0, 8.0 };

    // 2. LAPACK against the Jacobi method
    {
    std::vector<double> s(n * n), values, vectors;
    const double* q = big.getQ().begin();
    for (size_t i=0; i<n; i++)
        for (size_t j=0; j<n; j++)
            s[i * n + j] = 0.5 * (std::sqrt(big.freqs[i]) * q[i * n + j] / std::sqrt(big.freqs[j]) + std::sqrt(big.freqs[j]) * q[j * n + i] / std::sqrt(big.freqs[i]));
    RateMatrix::symmetricEigenJacobi(n, s, values, vectors);
    std::vector<double> a = values, b = big.getEigenSystem().values;
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    double maxValueDiff = 0.0, maxOrtho = 0.0, maxPDiff = 0.0;
    for (size_t k=0; k<n; k++)
        maxValueDiff = std::max(maxValueDiff, std::fabs(a[k] - b[k]));
    for (size_t k=0; k<n; k++)
        for (size_t l=0; l<n; l++)
            {
            double dot = 0.0;
            for (size_t i=0; i<n; i++)
                dot += vectors[k * n + i] * vectors[l * n + i];
            maxOrtho = std::max(maxOrtho, std::fabs(dot - ((k == l) ? 1.0 : 0.0)));
            }
    // P(t) from the Jacobi vectors, written out the plain way
    std::vector<double> p(n * n);
    for (double t : times)
        {
        big.computeTransitionProbabilities(t, p.data(), work);
        for (size_t i=0; i<n; i++)
            for (size_t j=0; j<n; j++)
                {
                double sum = 0.0;
                for (size_t k=0; k<n; k++)
                    sum += vectors[k * n + i] * std::exp(values[k] * t) * vectors[k * n + j];
                sum *= std::sqrt(big.freqs[j] / big.freqs[i]);
                maxPDiff = std::max(maxPDiff, std::fabs(sum - p[i * n + j]));
                }
        }
    std::cout << "   84 states, the decomposition in use against the Jacobi method" << std::endl;
    std::cout << "      largest difference between eigenvalues: " << maxValueDiff << " (limit 1e-11)" << std::endl;
    std::cout << "      Jacobi vectors, largest departure from orthonormal: " << maxOrtho << " (limit 1e-12)" << std::endl;
    std::cout << "      largest difference in P(t): " << maxPDiff << " (limit 1e-12)" << std::endl;
    if (!(maxValueDiff < 1.0e-11) || !(maxOrtho < 1.0e-12) || !(maxPDiff < 1.0e-12))
        passed = false;
    }

    // 3. Pade, P(s) P(t) = P(s + t), detailed balance, row sums, closed form
    {
    std::vector<double> p(n * n), p1(n * n), p2(n * n), pPade;
    double maxPade = 0.0, maxRow = 0.0, maxBalance = 0.0, minEntry = 1.0;
    for (double t : times)
        {
        if (big.computeTransitionProbabilities(t, p.data(), work) == false)
            passed = false;
        padeProbabilities(big, t, pPade);
        for (size_t i=0; i<pPade.size(); i++)
            maxPade = std::max(maxPade, std::fabs(pPade[i] - p[i]));
        for (size_t i=0; i<n; i++)
            {
            double sum = 0.0;
            for (size_t j=0; j<n; j++)
                {
                sum += p[i * n + j];
                minEntry = std::min(minEntry, p[i * n + j]);
                maxBalance = std::max(maxBalance, std::fabs(big.freqs[i] * p[i * n + j] - big.freqs[j] * p[j * n + i]));
                }
            maxRow = std::max(maxRow, std::fabs(sum - 1.0));
            }
        }
    big.computeTransitionProbabilities(0.3, p.data(), work);
    big.computeTransitionProbabilities(0.1, p1.data(), work);
    big.computeTransitionProbabilities(0.2, p2.data(), work);
    double maxProduct = 0.0;
    for (size_t i=0; i<n; i++)
        for (size_t j=0; j<n; j++)
            {
            double sum = 0.0;
            for (size_t k=0; k<n; k++)
                sum += p1[i * n + k] * p2[k * n + j];
            maxProduct = std::max(maxProduct, std::fabs(sum - p[i * n + j]));
            }
    // all exchangeabilities equal: P(t) is known (Felsenstein 1981)
    RateMatrixForTest f81(n);
    drawMatrix(f81, true);
    double sumSq = 0.0;
    for (double f : f81.freqs)
        sumSq += f * f;
    double maxClosed = 0.0;
    for (double t : times)
        {
        f81.computeTransitionProbabilities(t, p.data(), work);
        const double e = std::exp(-t / (1.0 - sumSq));
        for (size_t i=0; i<n; i++)
            for (size_t j=0; j<n; j++)
                {
                const double x = ((i == j) ? e : 0.0) + (1.0 - e) * f81.freqs[j];
                maxClosed = std::max(maxClosed, std::fabs(x - p[i * n + j]));
                }
        }
    std::cout << "   84 states, six branch lengths from 1e-6 to 8" << std::endl;
#   if defined(__APPLE__)
    std::cout << "      largest difference from the Pade method: " << maxPade << " (limit 1e-12)" << std::endl;
#   endif
    std::cout << "      largest |row sum - 1|: " << maxRow << " (limit 1e-13), smallest entry: " << minEntry << " (must not be negative)" << std::endl;
    std::cout << "      largest |pi_i p_ij - pi_j p_ji|: " << maxBalance << " (limit 1e-15)" << std::endl;
    std::cout << "      largest difference between P(0.1) P(0.2) and P(0.3): " << maxProduct << " (limit 1e-13)" << std::endl;
    std::cout << "      equal exchangeabilities, largest difference from the closed form: " << maxClosed << " (limit 1e-13)" << std::endl;
    if (!(maxPade < 1.0e-12) || !(maxRow < 1.0e-13) || !(minEntry >= 0.0) || !(maxBalance < 1.0e-15) || !(maxProduct < 1.0e-13) || !(maxClosed < 1.0e-13))
        passed = false;
    }

    // 4. when the eigen system must not be used, and restore
    {
    std::vector<double> before(n * n), after(n * n);
    big.computeTransitionProbabilities(0.2, before.data(), work);
    big.keep();
    std::vector<double> keptFreqs = big.freqs;
    // one frequency much smaller than the others
    big.freqs[3] *= 1.0e-9;
    big.updateRateMatrix();
    const bool unusableForFrequencies = (big.eigenSystemIsUsable() == false) && (big.computeTransitionProbabilities(0.2, after.data(), work) == false);
    big.restore();
    big.freqs = keptFreqs;
    const bool usableAgain = big.eigenSystemIsUsable();
    big.computeTransitionProbabilities(0.2, after.data(), work);
    const bool same = (before == after);
    // switched off
    RateMatrix::setUseEigenSystem(false);
    const bool offNow = (big.eigenSystemIsUsable() == false);
    big.updateRateMatrix();
    const bool offAfterUpdate = (big.eigenSystemIsUsable() == false);
    RateMatrix::setUseEigenSystem(true);
    big.updateRateMatrix();
    const bool onAgain = big.eigenSystemIsUsable();
    std::cout << "   When the eigen system is not to be used" << std::endl;
    std::cout << "      not usable with one frequency 1e-9 times smaller: " << (unusableForFrequencies ? "yes" : "NO") << std::endl;
    std::cout << "      usable again after restore, with the same P(t): " << ((usableAgain && same) ? "yes" : "NO") << std::endl;
    std::cout << "      not usable when switched off, usable when switched on again: " << ((offNow && offAfterUpdate && onAgain) ? "yes" : "NO") << std::endl;
    if (!unusableForFrequencies || !usableAgain || !same || !offNow || !offAfterUpdate || !onAgain)
        passed = false;
    }

    return passed;
}

/* Test "paths": see the comment at the top of the file. */
static bool testPaths(void) {

    const size_t n = 5;
    RateMatrixForTest rm(n);
    const double f[5] = { 0.45, 0.30, 0.20, 0.04999, 0.00001 };
    const double r[10] = { 1.3, 0.4, 2.1, 0.7, 0.9, 1.6, 0.3, 0.5, 2.4, 1.1 };
    size_t idx = 0;
    for (size_t i=0; i<n; i++)
        {
        rm.freqs[i] = f[i];
        for (size_t j=i+1; j<n; j++)
            rm.rates[i * n + j] = r[idx++];
        }
    RateMatrix::setUseEigenSystem(true);
    rm.updateRateMatrix();
    const double* q = rm.getQ().begin();

    struct Case { int start; int end; double length; double rate; bool giveEndProbability; const char* what; };
    const Case cases[7] = {
        { 0, 0, 0.30, 1.0, true,  "same state at both ends" },
        { 1, 2, 0.05, 1.0, true,  "a change on a short branch" },
        { 0, 4, 0.02, 1.0, true,  "a change to the rare state on a short branch" },
        { 4, 0, 0.02, 1.0, true,  "a change from the rare state on a short branch" },
        { 2, 3, 1.50, 2.5, true,  "a long branch at rate 2.5" },
        { 3, 3, 4.00, 1.0, true,  "a very long branch" },
        { 1, 2, 0.40, 1.0, false, "the end probability not given (the sum is used)" } };
    const long numPaths = 300000;
    const int numIntervals = 400;       // Simpson's rule

    RandomVariable rng(1953);
    std::vector<double> work, terms, workP, p0(n * n), p1(n * n), pEnd(n * n);
    std::vector<MappedEvent> path;
    bool passed = true;
    for (const Case& c : cases)
        {
        const double T = c.length;
        const size_t a = (size_t)c.start, g = (size_t)c.end;
        rm.computeTransitionProbabilities(c.rate * T, pEnd.data(), workP);
        const double pag = pEnd[a * n + g];

        // exact values: integrals over the time s of the product
        // p(a -> x in s) p(y -> g in T - s), by Simpson's rule
        std::vector<double> integral(n * n, 0.0);
        for (int k=0; k<=numIntervals; k++)
            {
            const double s = T * k / numIntervals;
            const double weight = ((k == 0 || k == numIntervals) ? 1.0 : ((k % 2 == 1) ? 4.0 : 2.0)) * T / (3.0 * numIntervals);
            rm.computeTransitionProbabilities(c.rate * s, p0.data(), workP);
            rm.computeTransitionProbabilities(c.rate * (T - s), p1.data(), workP);
            for (size_t x=0; x<n; x++)
                for (size_t y=0; y<n; y++)
                    integral[x * n + y] += weight * p0[a * n + x] * p1[y * n + g];
            }
        std::vector<double> exact(n * n);      // [x*n+x]: time in x; [x*n+y]: number of substitutions x -> y
        for (size_t x=0; x<n; x++)
            for (size_t y=0; y<n; y++)
                exact[x * n + y] = ((x == y) ? 1.0 : c.rate * q[x * n + y]) * integral[x * n + y] / pag;
        const double exactNone = (a == g) ? std::exp(q[a * n + a] * c.rate * T) / pag : 0.0;

        // the histories
        std::vector<double> sum(n * n, 0.0), sumSq(n * n, 0.0), one(n * n);
        long numNone = 0, numBad = 0;
        double numSubstitutions = 0.0;
        for (long i=0; i<numPaths; i++)
            {
            const bool ok = TKF91StochasticMapping::sampleEndpointConditionedPath(q, n, c.rate, T, c.start, c.end, (c.giveEndProbability ? pag : 0.0),
                                                                                  &rng, 0, path, work, terms);
            std::fill(one.begin(), one.end(), 0.0);
            size_t cur = a;
            double t = 0.0;
            bool good = ok;
            for (const MappedEvent& e : path)
                {
                if (e.kind != MappedEvent::Substitution || (size_t)e.fromState != cur || e.toState == e.fromState || e.toState < 0 || (size_t)e.toState >= n || !(e.time >= t) || !(e.time <= T))
                    {
                    good = false;
                    break;
                    }
                one[cur * n + cur] += e.time - t;
                one[cur * n + (size_t)e.toState] += 1.0;
                t = e.time;
                cur = (size_t)e.toState;
                }
            one[cur * n + cur] += T - t;
            if (cur != g)
                good = false;
            if (good == false)
                {
                numBad++;
                continue;
                }
            if (path.empty() == true)
                numNone++;
            numSubstitutions += (double)path.size();
            for (size_t k=0; k<n*n; k++)
                {
                sum[k] += one[k];
                sumSq[k] += one[k] * one[k];
                }
            }

        // compare. The limit for a mean is five standard errors, with the
        // variance taken as at least the exact mean times the largest value
        // (so that a kind of substitution that was never drawn has a limit too).
        double worst = 0.0;
        for (size_t x=0; x<n; x++)
            for (size_t y=0; y<n; y++)
                {
                const size_t k = x * n + y;
                const double mean = sum[k] / numPaths;
                const double variance = std::max(0.0, sumSq[k] / numPaths - mean * mean) + exact[k] * ((x == y) ? T : 1.0);
                const double limit = 5.0 * std::sqrt(variance / numPaths) + 1.0e-12;
                worst = std::max(worst, std::fabs(mean - exact[k]) / limit);
                }
        const double fractionNone = (double)numNone / numPaths;
        const double limitNone = 5.0 * std::sqrt((exactNone * (1.0 - exactNone) + 1.0e-12) / numPaths) + 1.0e-12;
        worst = std::max(worst, std::fabs(fractionNone - exactNone) / limitNone);
        double exactSubstitutions = 0.0;
        for (size_t x=0; x<n; x++)
            for (size_t y=0; y<n; y++)
                if (x != y)
                    exactSubstitutions += exact[x * n + y];
        std::cout << "   from state " << c.start << " to state " << c.end << ", length " << T << ", rate " << c.rate << " (" << c.what << ")" << std::endl;
        std::cout << "      probability of the end state: " << pag << std::endl;
        std::cout << "      substitutions on average: " << numSubstitutions / numPaths << ", exact " << exactSubstitutions
                  << "; none: " << fractionNone << ", exact " << exactNone << std::endl;
        std::cout << "      time in the start state: " << sum[a * n + a] / numPaths << ", exact " << exact[a * n + a] << std::endl;
        std::cout << "      largest difference from an exact value, as a fraction of its limit: " << worst << " (must be less than 1)" << std::endl;
        if (numBad > 0)
            std::cout << "      histories that are not valid: " << numBad << std::endl;
        if (numBad > 0 || !(worst < 1.0))
            passed = false;
        }
    return passed;
}

/* Test "families": see the comment at the top of the file. */

struct FamilyMeasures {

    double  v[7];
    bool    has[7];
};

static const char* familyMeasureNames[7] = { "links inserted", "links deleted", "sum of the insertion times", "deletion time of the first link",
                                             "insertion time of the leftmost link at the end", "insertion time of the rightmost link at the end", "sum of the lifetimes" };

static FamilyMeasures measureFamily(const std::vector<MappedBranchLink>& links, const std::vector<int>& survivors, double T) {

    FamilyMeasures m;
    for (int k=0; k<7; k++)
        {
        m.v[k] = 0.0;
        m.has[k] = true;
        }
    m.v[0] = (double)links.size() - 1.0;
    for (size_t i=1; i<links.size(); i++)
        {
        m.v[2] += links[i].birth;
        if (links[i].death >= 0.0)
            {
            m.v[1] += 1.0;
            m.v[6] += links[i].death - links[i].birth;
            }
        else
            m.v[6] += T - links[i].birth;
        }
    m.v[3] = links[0].death;
    m.has[3] = (links[0].death >= 0.0);
    m.has[4] = m.has[5] = (survivors.empty() == false);
    if (survivors.empty() == false)
        {
        m.v[4] = links[(size_t)survivors.front()].birth;
        m.v[5] = links[(size_t)survivors.back()].birth;
        }
    return m;
}

/* One family by a plain simulation of the process: every link has a link
   inserted to its right at rate lambda and is deleted at rate mu, except
   that the first link is not deleted if it is the immortal one. */
static void simulateFamily(RandomVariable& rng, double lambda, double mu, double T, bool immortal,
                           std::vector<MappedBranchLink>& links, std::vector<int>& survivors, bool& founderSurvives) {

    links.clear();
    MappedBranchLink founder = { -1, 0.0, -1.0 };
    links.push_back(founder);
    std::vector<int> order(1, 0);       // the links that are present, from left to right
    double t = 0.0;
    for (;;)
        {
        const size_t n = order.size();
        const bool founderPresent = (n > 0 && order[0] == 0);
        const size_t numMortal = n - ((immortal == true && founderPresent == true) ? 1 : 0);
        const double rate = lambda * (double)n + mu * (double)numMortal;
        if (!(rate > 0.0))
            break;
        t += -std::log(1.0 - rng.uniformRv()) / rate;
        if (t >= T)
            break;
        double u = rng.uniformRv() * rate;
        if (u < lambda * (double)n)
            {
            const size_t k = std::min((size_t)(u / lambda), n - 1);
            MappedBranchLink child = { order[k], t, -1.0 };
            links.push_back(child);
            order.insert(order.begin() + (std::ptrdiff_t)k + 1, (int)links.size() - 1);
            }
        else
            {
            u -= lambda * (double)n;
            size_t k = std::min((size_t)(u / mu), numMortal - 1);
            if (immortal == true && founderPresent == true)
                k++;
            links[(size_t)order[k]].death = t;
            order.erase(order.begin() + (std::ptrdiff_t)k);
            }
        }
    founderSurvives = (order.empty() == false && order[0] == 0);
    survivors.assign(order.begin() + (founderSurvives ? 1 : 0), order.end());
}

/* The links at the lower end, in order, worked out from the insertions and
   deletions alone, must be those in survivors. */
static bool familyOrderIsRight(const std::vector<MappedBranchLink>& links, const std::vector<int>& survivors, double T) {

    std::vector<std::pair<double,int>> births;
    for (size_t i=1; i<links.size(); i++)
        births.push_back(std::make_pair(links[i].birth, (int)i));
    std::sort(births.begin(), births.end());
    std::vector<int> order(1, 0);
    for (size_t i=0; i<births.size(); i++)
        {
        const MappedBranchLink& b = links[(size_t)births[i].second];
        const MappedBranchLink& parent = links[(size_t)b.parent];
        const double t = births[i].first;
        if (!(t >= 0.0) || !(t <= T) || (b.death >= 0.0 && (b.death < t || b.death > T)))
            return false;
        if (parent.birth > t || (parent.death >= 0.0 && parent.death < t))
            return false;               // the parent is not present when the link is inserted
        size_t at = 0;
        while (at < order.size() && order[at] != b.parent)
            at++;
        if (at == order.size())
            return false;
        order.insert(order.begin() + (std::ptrdiff_t)at + 1, births[i].second);
        }
    std::vector<int> left;
    for (size_t i=0; i<order.size(); i++)
        {
        if (order[i] != 0 && links[(size_t)order[i]].death < 0.0)
            left.push_back(order[i]);
        }
    return left == survivors;
}

static bool testFamilies(void) {

    struct Case { double lambda; double mu; double length; };
    const Case cases[3] = { { 1.0, 1.5, 0.8 }, { 0.17, 0.21, 3.0 }, { 0.9, 1.0, 5.0 } };
    const long numPlain = 1500000;      // plain simulations for each case and kind of first link
    const long numDrawn = 60000;        // draws of the mapper for each class
    const double minInClass = 2000.0;   // classes with fewer plain simulations are not compared
    const size_t maxOthers = 4;

    RandomVariable rng(1991);
    std::vector<MappedBranchLink> links;
    std::vector<int> survivors;
    bool ok = true;
    double worst = 0.0;
    long numCompared = 0, numClasses = 0;

    for (const Case& cs : cases)
        {
        for (int immortal=0; immortal<2; immortal++)
            {
            // the plain simulations, by class: (is the first link at the lower end, number of other links there)
            std::map<std::pair<int,size_t>, std::vector<RunningMoments>> plain;
            for (long i=0; i<numPlain; i++)
                {
                bool founderSurvives = false;
                simulateFamily(rng, cs.lambda, cs.mu, cs.length, immortal == 1, links, survivors, founderSurvives);
                if (survivors.size() > maxOthers)
                    continue;
                std::vector<RunningMoments>& s = plain[std::make_pair(founderSurvives ? 1 : 0, survivors.size())];
                s.resize(7);
                const FamilyMeasures m = measureFamily(links, survivors, cs.length);
                for (int k=0; k<7; k++)
                    if (m.has[k] == true)
                        s[(size_t)k].add(m.v[k]);
                }

            for (auto& entry : plain)
                {
                const bool founderSurvives = (entry.first.first == 1);
                const size_t numOthers = entry.first.second;
                if (entry.second[0].n < minInClass)
                    continue;
                numClasses++;

                std::vector<RunningMoments> drawn(7);
                for (long i=0; i<numDrawn; i++)
                    {
                    TKF91StochasticMapping::sampleFamily(cs.lambda, cs.mu, cs.length, founderSurvives, numOthers, &rng, links, survivors);
                    if (survivors.size() != numOthers || (links[0].death < 0.0) != founderSurvives || familyOrderIsRight(links, survivors, cs.length) == false)
                        {
                        std::cout << "      a family with the wrong links at the lower end: lambda " << cs.lambda << ", mu " << cs.mu << ", length " << cs.length
                                  << ", first link " << (founderSurvives ? "present" : "deleted") << ", " << numOthers << " other links" << std::endl;
                        return false;
                        }
                    const FamilyMeasures m = measureFamily(links, survivors, cs.length);
                    for (int k=0; k<7; k++)
                        if (m.has[k] == true)
                            drawn[(size_t)k].add(m.v[k]);
                    }

                for (int k=0; k<7; k++)
                    {
                    RunningMoments& a = entry.second[(size_t)k];
                    RunningMoments& b = drawn[(size_t)k];
                    if (a.n < minInClass || b.n < minInClass)
                        continue;
                    const double se = std::sqrt(a.variance() / a.n + b.variance() / b.n);
                    const double limit = 5.0 * se + 1.0e-12;
                    const double fraction = std::fabs(a.mean() - b.mean()) / limit;
                    worst = std::max(worst, fraction);
                    numCompared++;
                    if (fraction > 1.0)
                        {
                        ok = false;
                        std::cout << "      lambda " << cs.lambda << ", mu " << cs.mu << ", length " << cs.length << ", " << (immortal == 1 ? "immortal" : "mortal")
                                  << " first link, " << (founderSurvives ? "present" : "deleted") << " at the lower end, " << numOthers << " other links: "
                                  << familyMeasureNames[k] << " " << b.mean() << ", plain simulation " << a.mean() << " (limit of the difference " << limit << ")" << std::endl;
                        }
                    }
                }
            }
        std::cout << "      lambda " << cs.lambda << ", mu " << cs.mu << ", branch length " << cs.length << ": done" << std::endl;
        }

    std::cout << "      " << numClasses << " classes, " << numCompared << " comparisons" << std::endl;
    std::cout << "      largest difference from the plain simulation, as a fraction of its limit: " << worst << " (must be less than 1)" << std::endl;
    return ok && numCompared > 0;
}

/* Test "histories": see the comment at the top of the file. */
static bool testHistories(Model& model) {

    const long numHistories = 3000;     // for each word
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    const std::vector<HistoryMapper*>& mappers = model.getMappers();
    if (mappers.empty() == true || mappers.size() != alns.size())
        {
        std::cout << "      " << mappers.size() << " mappers for " << alns.size() << " words" << std::endl;
        return false;
        }

    std::map<std::string,long> faults;
    double numInsertions = 0.0, numDeletions = 0.0, numSubstitutions = 0.0, numHidden = 0.0, numLinks = 0.0;
    long numDrawn = 0;

    for (size_t w=0; w<mappers.size(); w++)
        {
        HistoryMapper* mapper = mappers[w];
        ParameterAlignment* alnParm = nullptr;
        for (ParameterAlignment* a : alns)
            if ((int)a->getCognateIndex() == mapper->getCognateIndex())
                alnParm = a;
        if (alnParm == nullptr)
            {
            std::cout << "      no alignment for mapper " << w << std::endl;
            return false;
            }
        Alignment* aln = alnParm->getAlignment();

        for (long h=0; h<numHistories; h++)
            {
            const MappedHistory hist = mapper->sampleHistory();
            const nlohmann::json rec = mapper->historyToJson(hist, mapper->getCognateIndex(), h);
            numDrawn++;

            const std::vector<int> parent = rec["tree"]["parent"].get<std::vector<int>>();
            const std::vector<int> leafRow = rec["tree"]["leafRow"].get<std::vector<int>>();
            const std::vector<double> brlen = rec["tree"]["branchLength"].get<std::vector<double>>();
            const size_t numNodes = parent.size();
            const size_t numColumns = rec["alignment"]["numColumns"].get<size_t>();
            const int numLinksOfRecord = rec["numLinks"].get<int>();
            numLinks += numLinksOfRecord;
            numHidden += rec["numHiddenLinks"].get<double>();
            if (numColumns != aln->getNumSegments())
                faults["number of columns"]++;

            // the sequence at every node: the lineages are in the order of the sequence
            std::vector<std::vector<int>> seqLinks(numNodes), seqStates(numNodes), seqColumns(numNodes);
            int lastColumn = -1;
            for (const nlohmann::json& lin : rec["lineages"])
                {
                const std::vector<int> presence = lin["presence"].get<std::vector<int>>();
                const std::vector<int> nodeState = lin["nodeState"].get<std::vector<int>>();
                const std::vector<int> nodeLink = lin["nodeLink"].get<std::vector<int>>();
                const int column = lin["column"].get<int>();
                if (column >= 0)
                    {
                    if (column != lastColumn + 1)
                        faults["columns not in order"]++;
                    lastColumn = column;
                    }
                for (size_t i=0; i<numNodes; i++)
                    {
                    if (presence[i] == 0)
                        {
                        if (nodeLink[i] != -1 || nodeState[i] != -1)
                            faults["link or state where the lineage is absent"]++;
                        continue;
                        }
                    if (nodeLink[i] < 0 || nodeLink[i] >= numLinksOfRecord)
                        faults["link number out of range"]++;
                    seqLinks[i].push_back(nodeLink[i]);
                    seqStates[i].push_back(nodeState[i]);
                    seqColumns[i].push_back(column);
                    }
                }
            if (lastColumn + 1 != (int)numColumns)
                faults["a column without a lineage"]++;

            // a tip has the residues of its taxon
            for (size_t i=0; i<numNodes; i++)
                {
                if (leafRow[i] < 0)
                    continue;
                size_t at = 0;
                for (size_t col=0; col<numColumns; col++)
                    {
                    const int residue = (*aln)((size_t)leafRow[i], col);
                    if (residue < 0 || residue >= (int)model.getNumStates())
                        continue;       // a gap
                    if (at >= seqColumns[i].size() || seqColumns[i][at] != (int)col || seqStates[i][at] != residue)
                        {
                        faults["tip is not the row of the alignment"]++;
                        break;
                        }
                    at++;
                    }
                if (at != seqColumns[i].size())
                    faults["tip is not the row of the alignment"]++;
                }

            // the events of every branch lead from the upper end to the lower end
            std::vector<std::vector<nlohmann::json>> onBranch(numNodes);
            for (const nlohmann::json& e : rec["events"])
                onBranch[e["branch"].get<size_t>()].push_back(e);
            std::vector<char> inserted((size_t)numLinksOfRecord, 0), deleted;
            for (size_t v=0; v<numNodes; v++)
                {
                deleted.assign((size_t)numLinksOfRecord, 0);
                if (parent[v] < 0)
                    {
                    if (onBranch[v].empty() == false)
                        faults["event above the root"]++;
                    continue;
                    }
                std::vector<int> links = seqLinks[(size_t)parent[v]], states = seqStates[(size_t)parent[v]];
                double t = 0.0;
                for (const nlohmann::json& e : onBranch[v])
                    {
                    const std::string kind = e["kind"].get<std::string>();
                    const double time = e["time"].get<double>();
                    const int link = e["link"].get<int>();
                    if (!(time >= t) || !(time <= brlen[v] + 1.0e-12))
                        faults["time not in order or not on the branch"]++;
                    t = time;
                    if (link < 0 || link >= numLinksOfRecord)
                        {
                        faults["link number out of range"]++;
                        continue;
                        }
                    size_t at = 0;
                    if (kind == "insertion")
                        {
                        numInsertions += 1.0;
                        const int after = e["after"].get<int>();
                        if (inserted[(size_t)link] != 0)
                            faults["link inserted twice"]++;
                        inserted[(size_t)link] = 1;
                        if (after >= 0)
                            {
                            while (at < links.size() && links[at] != after)
                                at++;
                            if (at == links.size())
                                {
                                faults["inserted after a link that is not present"]++;
                                continue;
                                }
                            at++;
                            }
                        links.insert(links.begin() + (std::ptrdiff_t)at, link);
                        states.insert(states.begin() + (std::ptrdiff_t)at, e["to"].get<int>());
                        continue;
                        }
                    while (at < links.size() && links[at] != link)
                        at++;
                    if (at == links.size() || states[at] != e["from"].get<int>())
                        {
                        faults["event does not start from the state of its link"]++;
                        continue;
                        }
                    if (kind == "deletion")
                        {
                        numDeletions += 1.0;
                        if (deleted[(size_t)link] != 0)
                            faults["link deleted twice on a branch"]++;
                        deleted[(size_t)link] = 1;
                        links.erase(links.begin() + (std::ptrdiff_t)at);
                        states.erase(states.begin() + (std::ptrdiff_t)at);
                        }
                    else if (kind == "substitution")
                        {
                        numSubstitutions += 1.0;
                        if (e["to"].get<int>() == states[at])
                            faults["substitution to the same state"]++;
                        states[at] = e["to"].get<int>();
                        }
                    else
                        faults["unknown kind of event"]++;
                    }
                if (links != seqLinks[v] || states != seqStates[v])
                    faults["events do not give the lower end of the branch"]++;
                }
            }
        }

    std::cout << "      " << numDrawn << " histories of " << mappers.size() << " words" << std::endl;
    std::cout << "      for each history, on average: " << numLinks / numDrawn << " links, " << numInsertions / numDrawn << " insertions, "
              << numDeletions / numDrawn << " deletions, " << numSubstitutions / numDrawn << " substitutions, "
              << numHidden / numDrawn << " links inserted and deleted on the same branch" << std::endl;
    for (auto& f : faults)
        std::cout << "      FAULT: " << f.first << " (" << f.second << " times)" << std::endl;
    return faults.empty() && numDrawn > 0;
}

/* The names of the nodes of a record of a history: a tip by its name, any
   other node by the names of the tips below it, sorted and separated by
   commas (as pip_mapping.py names them). */
static std::vector<std::string> nodeLabels(const nlohmann::json& rec) {

    const std::vector<int> left = rec["tree"]["left"].get<std::vector<int>>();
    const std::vector<int> right = rec["tree"]["right"].get<std::vector<int>>();
    const std::vector<int> leafRow = rec["tree"]["leafRow"].get<std::vector<int>>();
    const std::vector<std::string> names = rec["tree"]["taxonName"].get<std::vector<std::string>>();
    std::vector<std::vector<std::string>> below(left.size());
    std::vector<std::string> labels(left.size());
    for (size_t i=0; i<left.size(); i++)
        {
        if (leafRow[i] >= 0)
            {
            // (the root is a tip with a descendant: it is named by itself)
            below[i].push_back(names[i]);
            labels[i] = names[i];
            continue;
            }
        for (int c : {left[i], right[i]})
            if (c >= 0)
                below[i].insert(below[i].end(), below[(size_t)c].begin(), below[(size_t)c].end());
        std::sort(below[i].begin(), below[i].end());
        for (size_t k=0; k<below[i].size(); k++)
            labels[i] += (k > 0 ? "," : "") + below[i][k];
        }
    return labels;
}

/* Test "mappatterns": histories of the Poisson Indel Process against the
   exact distribution. For every word, many histories are drawn. For every
   column, how often each pattern is drawn (the nodes at which the
   character is present, each with its state) is compared with the
   probability pip_mapping.py gives it, and the numbers of characters that
   reach no tip, by the branch of their insertion and by kind, with the
   expected numbers.

   The times of the events are checked too. With b the length of the
   branch and mu the deletion rate, each of these has a known
   distribution on its branch, whatever the column:

     how long before the node a character that is at the node was
     inserted, and how long after the upper end a character that does
     not reach the node was deleted: density in proportion to exp(-mu w)
     for 0 < w < b;
     how long a character inserted and deleted on the branch lasted:
     density in proportion to (b - d) mu exp(-mu d);
     when it was inserted: uniform on (0, b - d).

   Each time is turned into its distribution function, which is then
   uniform on (0, 1): its mean is 1/2 and the mean of its square 1/3. */
struct UniformCheck {

    double n = 0.0, sum = 0.0, sumSq = 0.0;
    void   add(double u) { n += 1.0; sum += u; sumSq += u * u; }
    double zMean(void) const { return (sum / n - 0.5) / std::sqrt(1.0 / (12.0 * n)); }
    double zSquare(void) const { return (sumSq / n - 1.0 / 3.0) / std::sqrt(4.0 / (45.0 * n)); }
};

static bool testMapPatterns(Model& model, const std::string& refFileName) {

    std::vector<ParameterAlignment*> alns = alignmentParameters(model);
    const std::vector<HistoryMapper*>& mappers = model.getMappers();
    if (mappers.empty() == true || mappers.size() != alns.size())
        {
        std::cout << "      " << mappers.size() << " mappers for " << alns.size() << " words" << std::endl;
        return false;
        }

    // the reference values
    std::map<std::pair<size_t,size_t>,std::map<std::string,double>> refPatterns;
    std::map<size_t,std::map<std::string,std::pair<double,double>>> refSilent;
    {
        std::ifstream ifs(refFileName);
        std::string line;
        while (std::getline(ifs, line))
            {
            std::istringstream is(line);
            std::string word, text;
            size_t w = 0, j = 0;
            double p = 0.0, q = 0.0;
            is >> word;
            if (word == "pattern" && (is >> w >> j >> text >> p))
                refPatterns[std::make_pair(w, j)][text] = p;
            else if (word == "silent" && (is >> w >> text >> p >> q))
                refSilent[w][text] = std::make_pair(p, q);
            }
    }
    if (refPatterns.empty() == true || refSilent.size() != mappers.size())
        {
        std::cout << "      Could not read the patterns of " << mappers.size() << " words from \"" << refFileName << "\"" << std::endl;
        return false;
        }

    const long numHistories = (mappers.size() > 50) ? 20000 : 100000;      // for each word
    long numFaults = 0, numCells = 0, numSilentCells = 0, numColumns = 0;
    double chiSquare = 0.0, largestZ = 0.0, largestSilentZ = 0.0;
    std::string worst;
    UniformCheck timeChecks[4];
    const char* timeNames[4] = { "insertion before a node", "deletion after a node", "how long a hidden character lasts", "insertion of a hidden character" };
    const double mu = model.findParameter<ParameterIndelRates>()->getDeletionRate();
    std::vector<double> brlen, birthOf;

    for (size_t w=0; w<mappers.size(); w++)
        {
        HistoryMapper* mapper = mappers[w];
        if (mapper->getCognateIndex() != (int)w)
            {
            std::cout << "      the mappers are not in the order of the words" << std::endl;
            return false;
            }
        std::vector<std::string> labels;
        std::vector<std::map<std::vector<int>,long>> counts;
        std::vector<long> numHidden, numSilent;
        for (long h=0; h<numHistories; h++)
            {
            const MappedHistory hist = mapper->sampleHistory();
            if (h == 0)
                {
                const nlohmann::json rec = mapper->historyToJson(hist, (int)w, 0);
                labels = nodeLabels(rec);
                brlen = rec["tree"]["branchLength"].get<std::vector<double>>();
                numHidden.assign(labels.size(), 0);
                numSilent.assign(labels.size(), 0);
                }
            for (const MappedLineage& lin : hist.lineages)
                {
                if (lin.column < 0)
                    {
                    // the node above which it was inserted is the last of its nodes in post-order
                    size_t top = 0;
                    for (size_t i=0; i<lin.presence.size(); i++)
                        if (lin.presence[i])
                            top = i;
                    numSilent[top]++;
                    continue;
                    }
                if ((size_t)lin.column >= counts.size())
                    counts.resize((size_t)lin.column + 1);
                counts[(size_t)lin.column][lin.nodeState]++;
                }
            birthOf.assign(hist.numLinks, 0.0);
            for (size_t b=0; b<hist.events.size(); b++)
                {
                const double len = brlen[b];
                const double all = -std::expm1(-mu * len);                  // 1 - exp(-mu b)
                for (const MappedEvent& e : hist.events[b])
                    {
                    if (e.kind == MappedEvent::Substitution)
                        continue;
                    if (e.lineage >= 0)
                        {
                        const double w = (e.kind == MappedEvent::Insertion) ? len - e.time : e.time;
                        timeChecks[(e.kind == MappedEvent::Insertion) ? 0 : 1].add(-std::expm1(-mu * w) / all);
                        continue;
                        }
                    if (e.kind == MappedEvent::Insertion)
                        {
                        numHidden[b]++;
                        birthOf[(size_t)e.link] = e.time;
                        continue;
                        }
                    // the integral of (b - x) mu exp(-mu x) from 0 to d
                    const double d = e.time - birthOf[(size_t)e.link];
                    auto lasted = [&](double x) { return len * -std::expm1(-mu * x) - (1.0 / mu - std::exp(-mu * x) * (x + 1.0 / mu)); };
                    timeChecks[2].add(lasted(d) / lasted(len));
                    timeChecks[3].add(birthOf[(size_t)e.link] / (len - d));
                    }
                }
            }

        // the patterns of every column
        for (size_t j=0; j<counts.size(); j++)
            {
            numColumns++;
            const std::map<std::string,double>& exact = refPatterns[std::make_pair(w, j)];
            std::map<std::string,long> drawn;
            for (auto& c : counts[j])
                {
                std::vector<std::string> parts;
                for (size_t i=0; i<c.first.size(); i++)
                    if (c.first[i] >= 0)
                        parts.push_back(labels[i] + ":" + std::to_string(c.first[i]));
                std::sort(parts.begin(), parts.end(), [](const std::string& x, const std::string& y){ return x.substr(0, x.find(':')) < y.substr(0, y.find(':')); });
                std::string text;
                for (size_t k=0; k<parts.size(); k++)
                    text += (k > 0 ? "|" : "") + parts[k];
                drawn[text] = c.second;
                if (exact.find(text) == exact.end())
                    {
                    if (numFaults++ < 5)
                        std::cout << "      word " << w << " column " << j << ": the pattern " << text << " is drawn and is not in the reference" << std::endl;
                    }
                }
            for (auto& e : exact)
                {
                const double expected = (double)numHistories * e.second;
                if (expected < 5.0)
                    continue;
                const double z = ((double)drawn[e.first] - expected) / std::sqrt(expected * (1.0 - e.second) + 1.0e-300);
                if (e.second < 1.0)
                    {
                    chiSquare += z * z * (1.0 - e.second);      // (observed - expected)^2 / expected
                    numCells++;
                    if (std::fabs(z) > largestZ)
                        {
                        largestZ = std::fabs(z);
                        worst = "word " + std::to_string(w) + " column " + std::to_string(j) + " " + e.first;
                        }
                    }
                else if (drawn[e.first] != numHistories)
                    numFaults++;
                }
            }

        // the characters that reach no tip
        for (size_t i=0; i+1<labels.size(); i++)
            {
            auto it = refSilent[w].find(labels[i]);
            if (it == refSilent[w].end())
                {
                if (numFaults++ < 5)
                    std::cout << "      word " << w << ": no reference values for the node " << labels[i] << std::endl;
                continue;
                }
            const double expected[2] = { it->second.first * (double)numHistories, it->second.second * (double)numHistories };
            const long seen[2] = { numHidden[i], numSilent[i] };
            for (int k=0; k<2; k++)
                {
                if (expected[k] <= 0.0)
                    {
                    if (seen[k] != 0)
                        numFaults++;
                    continue;
                    }
                numSilentCells++;
                largestSilentZ = std::max(largestSilentZ, std::fabs((double)seen[k] - expected[k]) / std::sqrt(expected[k]));
                }
            }
        }

    // (the cells of a column sum to the number of histories: one degree of freedom less for a column)
    const double df = (double)(numCells - numColumns);
    const double chiZ = (chiSquare - df) / std::sqrt(2.0 * df);
    std::cout << "      " << mappers.size() << " words, " << numHistories << " histories of each" << std::endl;
    std::cout << "      patterns: " << numCells << " in " << numColumns << " columns, chi-square " << chiSquare << " on about " << df
              << " degrees of freedom (z = " << chiZ << ", limit 5), largest z " << largestZ << " (limit 5.5; " << worst << ")" << std::endl;
    std::cout << "      characters that reach no tip: " << numSilentCells << " numbers by word, branch and kind, largest z " << largestSilentZ << " (limit 5)" << std::endl;
    double largestTimeZ = 0.0;
    std::cout << "      times of the events, as their distribution functions (mean 1/2, mean square 1/3):" << std::endl;
    for (int k=0; k<4; k++)
        {
        if (timeChecks[k].n < 100.0)
            {
            std::cout << "         too few events: " << timeNames[k] << std::endl;
            numFaults++;
            continue;
            }
        std::cout << "         " << std::setw(34) << std::left << timeNames[k] << std::right << " " << std::setw(9) << (long)timeChecks[k].n << " events, mean "
                  << timeChecks[k].sum / timeChecks[k].n << " (z = " << timeChecks[k].zMean() << "), mean square " << timeChecks[k].sumSq / timeChecks[k].n
                  << " (z = " << timeChecks[k].zSquare() << ")" << std::endl;
        largestTimeZ = std::max(largestTimeZ, std::max(std::fabs(timeChecks[k].zMean()), std::fabs(timeChecks[k].zSquare())));
        }
    std::cout << "         (limit of z: 5)" << std::endl;
    if (numFaults > 0)
        std::cout << "      " << numFaults << " faults" << std::endl;
    return numFaults == 0 && numCells > 0 && std::fabs(chiZ) < 5.0 && largestZ < 5.5 && largestSilentZ < 5.0 && largestTimeZ < 5.0;
}

/* Test "mapcounts": histories of the Poisson Indel Process against true
   histories. Every word of pip_histories.json was drawn from the process
   and is given with its true alignment and with seven counts of its true
   history ("TrueHistories"). Histories drawn by the mapper given the
   alignment have the distribution of the true history given the
   alignment, so, over many words, the true counts and the means of the
   mapper's counts agree: the sum over the words of their differences is
   zero within its standard error, which the mapper's own draws give. */
static bool testMapCounts(Model& model) {

    const long numHistories = 400;      // for each word
    const size_t numCounts = 7;
    JsonData& jd = JsonData::jsonInstance();
    const std::vector<std::string> countNames = jd.getJsonPointer("TrueHistoryCounts")->get<std::vector<std::string>>();
    const std::vector<std::vector<double>> truth = jd.getJsonPointer("TrueHistories")->get<std::vector<std::vector<double>>>();
    const std::vector<HistoryMapper*>& mappers = model.getMappers();
    const std::vector<std::string> expectedNames = { "insertions", "deletions", "substitutions", "hidden", "silent", "insertionTimes", "deletionTimes" };
    if (countNames != expectedNames || truth.size() != mappers.size() || mappers.size() < 50)
        {
        std::cout << "      this test needs the true histories of at least 50 words" << std::endl;
        return false;
        }

    std::vector<double> sumTrue(numCounts, 0.0), sumMapped(numCounts, 0.0), variance(numCounts, 0.0);
    for (size_t w=0; w<mappers.size(); w++)
        {
        if (mappers[w]->getCognateIndex() != (int)w)
            {
            std::cout << "      the mappers are not in the order of the words" << std::endl;
            return false;
            }
        std::vector<double> s(numCounts, 0.0), ss(numCounts, 0.0);
        for (long h=0; h<numHistories; h++)
            {
            const MappedHistory hist = mappers[w]->sampleHistory();
            double x[numCounts] = { 0.0, 0.0, 0.0, (double)hist.numHiddenLinks, (double)(hist.numHiddenLinks + hist.numSilentLineages), 0.0, 0.0 };
            for (const std::vector<MappedEvent>& events : hist.events)
                for (const MappedEvent& e : events)
                    {
                    if (e.kind == MappedEvent::Insertion)
                        {
                        x[0] += 1.0;
                        x[5] += e.time;
                        }
                    else if (e.kind == MappedEvent::Deletion)
                        {
                        x[1] += 1.0;
                        x[6] += e.time;
                        }
                    else
                        x[2] += 1.0;
                    }
            for (size_t k=0; k<numCounts; k++)
                {
                s[k] += x[k];
                ss[k] += x[k] * x[k];
                }
            }
        const double n = (double)numHistories;
        for (size_t k=0; k<numCounts; k++)
            {
            const double mean = s[k] / n;
            const double var = (ss[k] - n * mean * mean) / (n - 1.0);
            sumTrue[k] += truth[w][k];
            sumMapped[k] += mean;
            // the true count is one draw, the mean is that of n draws, from the same distribution
            variance[k] += var * (1.0 + 1.0 / n);
            }
        }

    bool ok = true;
    const double numWords = (double)mappers.size();
    std::cout << "      " << mappers.size() << " words, " << numHistories << " histories of each; for a word, on average" << std::endl;
    std::cout << "      " << std::setw(16) << "" << std::setw(12) << "true" << std::setw(12) << "mapper" << std::setw(10) << "z" << std::endl;
    for (size_t k=0; k<numCounts; k++)
        {
        const double z = (sumMapped[k] - sumTrue[k]) / std::sqrt(variance[k]);
        std::cout << "      " << std::setw(16) << countNames[k] << std::setw(12) << sumTrue[k] / numWords << std::setw(12) << sumMapped[k] / numWords << std::setw(10) << z << std::endl;
        if (!(std::fabs(z) < 4.0))
            ok = false;
        }
    std::cout << "      (limit of z: 4)" << std::endl;
    return ok;
}

/* Test "generalmodel": see the comment at the top of the file. */
static bool testGeneralModel(Model& model, RandomVariable& rng) {

    RateMatrix* rateMatrix = model.getRateMatrix();
    ParameterFrequencies* freqsParm = model.findParameter<ParameterFrequencies>();
    ParameterExchangeabilities* ratesParm = model.findParameter<ParameterExchangeabilities>();
    if (rateMatrix == nullptr || freqsParm == nullptr || ratesParm == nullptr)
        {
        std::cout << "The model has no rate matrix" << std::endl;
        return false;
        }
    TransitionProbabilities* tiProbs = model.getTiProbs();
    std::vector<ParameterAlignment*> alns = alignmentParameters(model);

    // the likelihood of every word, with the transition probabilities
    // computed one way or the other
    auto wordLikelihoods = [&](bool useEigenSystem, std::vector<double>& lnL) {
        RateMatrix::setUseEigenSystem(useEigenSystem);
        rateMatrix->updateRateMatrix();
        rateMatrix->keep();
        tiProbs->updateAllBranches();
        tiProbs->keep();
        model.markAllCognatesDirty();
        model.lnLikelihood();
        model.keepLikelihoodCache();
        lnL.clear();
        for (ParameterAlignment* a : alns)
            lnL.push_back(model.getCalculators()[a->getCognateIndex()]->getResult());
    };

    bool passed = true;
    double maxDiff = 0.0, maxChange = 0.0;
    long numEigen = 0, numPade = 0;
    std::vector<double> withEigen, withPade, previous;
    const int numDraws = 10;
    for (int rep=0; rep<numDraws; rep++)
        {
        // new frequencies and exchangeabilities
        std::vector<double>& f = freqsParm->getFrequencies();
        double sum = 0.0;
        for (double& x : f)
            {
            x = -std::log(rng.uniformRv()) + 0.02;
            sum += x;
            }
        for (double& x : f)
            x /= sum;
        for (double& x : ratesParm->getRates())
            x = -std::log(rng.uniformRv()) + 0.02;

        long e0 = RateMatrix::getNumFromEigenSystem(), p0 = RateMatrix::getNumNotFromEigenSystem();
        wordLikelihoods(true, withEigen);
        long e1 = RateMatrix::getNumFromEigenSystem(), p1 = RateMatrix::getNumNotFromEigenSystem();
        wordLikelihoods(false, withPade);
        long e2 = RateMatrix::getNumFromEigenSystem(), p2 = RateMatrix::getNumNotFromEigenSystem();
        numEigen += e1 - e0;
        numPade += p2 - p1;
        // each way must have been used when asked for, and only then
        if (e1 == e0 || p1 != p0 || e2 != e1 || p2 == p1)
            passed = false;
        for (size_t i=0; i<alns.size(); i++)
            {
            maxDiff = std::max(maxDiff, std::fabs(withEigen[i] - withPade[i]));
            if (rep > 0)
                maxChange = std::max(maxChange, std::fabs(withEigen[i] - previous[i]));
            }
        previous = withEigen;
        }
    RateMatrix::setUseEigenSystem(true);
    std::cout << "   words: " << alns.size() << ", draws of the frequencies and exchangeabilities: " << numDraws << std::endl;
    std::cout << "   matrices computed from the eigen system: " << numEigen << ", by the Pade method: " << numPade << std::endl;
    std::cout << "   largest difference in the log likelihood of a word between the two: " << maxDiff << " (limit 1e-9)" << std::endl;
    std::cout << "   largest change of the log likelihood of a word from one draw to the next: " << maxChange << " (must be more than 0.1)" << std::endl;
    if (alns.empty() == true || !(maxDiff < 1.0e-9) || !(maxChange > 0.1))
        passed = false;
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

    if (argc == 2 && std::string(argv[1]) == "paths")
        return report("substitution histories given the states at both ends", testPaths()) ? 0 : 1;

    if (argc == 2 && std::string(argv[1]) == "families")
        return report("insertions and deletions on a branch given its two ends", testFamilies()) ? 0 : 1;

    if (argc == 3 && std::string(argv[1]) == "tiprobs")
        return report("transition probabilities from the eigen system", testTransitionProbabilities(argv[2])) ? 0 : 1;

    const bool needsNoReference = (argc == 3 && (std::string(argv[1]) == "topology" || std::string(argv[1]) == "generalmodel" || std::string(argv[1]) == "histories"));
    size_t maxTaxaTKF91 = 32;
    if (argc == 5 && std::string(argv[1]) == "timing")
        {
        maxTaxaTKF91 = (size_t)std::stoul(argv[4]);
        argc = 4;
        }
    if (argc != 4 && needsNoReference == false)
        {
        std::cout << "usage: tt2tests <likelihood|alignment|branchprior|indelrates> toy3.json toy3_reference.txt" << std::endl;
        std::cout << "       tt2tests subtrees toy4.json toy4_reference.txt" << std::endl;
        std::cout << "       tt2tests gammashape toy3.json toy3_gamma_reference.txt" << std::endl;
        std::cout << "       tt2tests topology toy5.json" << std::endl;
        std::cout << "       tt2tests branchfactors branch_factors_reference.txt" << std::endl;
        std::cout << "       tt2tests tiprobs tiprobs_reference.txt" << std::endl;
        std::cout << "       tt2tests generalmodel toy4.json" << std::endl;
        std::cout << "       tt2tests paths" << std::endl;
        std::cout << "       tt2tests families" << std::endl;
        std::cout << "       tt2tests histories toy4.json [toy4_gamma_reference.txt]" << std::endl;
        return 1;
        }
    std::string test = argv[1];

    // read the data and the reference values
    JsonData& jd = JsonData::jsonInstance();
    jd.readJsonFile(argv[2]);
    std::map<std::string,double> ref;
    if (test != "subtrees" && test != "histories" && test != "pip" && test != "timing" && test != "columns" && test != "rates" && test != "ratesbranches" && test != "mappatterns" && test != "mapcounts" && test != "branches" && needsNoReference == false)
        ref = readReference(argv[3]);
    if (test != "subtrees" && test != "histories" && test != "pip" && test != "timing" && test != "columns" && test != "rates" && test != "ratesbranches" && test != "mappatterns" && test != "mapcounts" && test != "branches" && needsNoReference == false && ref.empty() == true)
        {
        std::cout << "Could not read reference values from \"" << argv[3] << "\"" << std::endl;
        return 1;
        }

    // a reference file can ask for gamma-distributed substitution rates
    if (argc == 4)
        readGammaHeader(argv[3]);
    const bool withGamma = (testNumCategories > 1);
    if (withGamma == true)
        {
        UserSettings::userSettings().setNumRateCategories(testNumCategories);
        std::cout << "   Gamma-distributed substitution rates: alpha = " << testAlpha << ", " << testNumCategories << " categories" << std::endl;
        }
    std::string suffix = (withGamma == true) ? " (gamma rates)" : "";
    // A reference file of pip_reference.py: the model is made with the Poisson
    // Indel Process, and the tests are those of TKF91 with its values.
    if (argc == 4 && test != "pip" && std::string(argv[3]).find("_pip") != std::string::npos)
        {
        UserSettings::userSettings().setUsePIP(true);
        suffix += " (Poisson Indel Process)";
        }

    // make the model and set the tree and the rates to the test values
    ThreadPool pool;
    RandomVariable rng((jd.getJsonPointer("TestSeed") != nullptr) ? jd.getValue<long>("TestSeed") : 20031);
    Model model(&rng, (test == "generalmodel") ? gtr : jc69, &pool);
    if (setTestValues(model) == false)
        return 1;
    std::cout << std::defaultfloat << std::setprecision(6);

    bool passed = false;
    if (test == "timing")
        passed = report("time of one likelihood" + suffix, testTiming(model, argv[3], maxTaxaTKF91));
    else if (test == "pip")
        passed = report("likelihood under the Poisson Indel Process" + suffix, testPIP(model, argv[3]));
    else if (test == "likelihood")
        passed = report("likelihood of every alignment" + suffix, testLikelihood(model, ref));
    else if (test == "alignment")
        passed = report("alignment move" + suffix, testAlignmentMove(model, rng, ref));
    else if (test == "rates" || test == "ratesbranches")
        passed = report("indel rates sampled from simulated alignments" + suffix, testSimulatedRates(model, rng, test == "ratesbranches"));
    else if (test == "branches")
        passed = report("branch-length move with data" + suffix, testBranches(model, rng));
    else if (test == "columns")
        passed = report("alignment move on simulated alignments" + suffix, testColumns(model, rng));
    else if (test == "gammashape")
        passed = report("gamma shape parameter and its move", testGammaShape(model, rng));
    else if (test == "branchprior")
        passed = report("branch-length draw from the prior", testBranchPrior(model, rng));
    else if (test == "indelrates")
        passed = report("indel-rate moves", testIndelRates(model, rng));
    else if (test == "subtrees")
        passed = report("trees of words that lack taxa" + suffix, testSubtrees(model, rng, argv[3]));
    else if (test == "topology")
        passed = report("topology move", testTopology(model, rng));
    else if (test == "generalmodel")
        passed = report("likelihood with the eigen system and with the Pade method", testGeneralModel(model, rng));
    else if (test == "mappatterns")
        passed = report("histories against their exact distribution" + suffix, testMapPatterns(model, argv[3]));
    else if (test == "mapcounts")
        passed = report("histories against true histories" + suffix, testMapCounts(model));
    else if (test == "histories")
        passed = report("histories of every word, event by event" + suffix, testHistories(model));
    else
        std::cout << "Unknown test \"" << test << "\"" << std::endl;

    return passed ? 0 : 1;
}
