#include <algorithm>
#include <cmath>
#include <string>
#include "Alignment.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "ParameterAlignment.hpp"
#include "ParameterIndelRates.hpp"
#include "ParameterTree.hpp"
#include "PIPStochasticMapping.hpp"
#include "RandomVariable.hpp"
#include "TKF91Chain.hpp"
#include "TransitionProbabilities.hpp"
#include "Tree.hpp"


PIPStochasticMapping::PIPStochasticMapping(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f,
                                           RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng) :
    PIPLikelihood(tpc, a, t, r, f),
    HistoryMapper(rateMatrix, mt, rng, tpc) {
}

PIPStochasticMapping::~PIPStochasticMapping(void) {
}

int PIPStochasticMapping::getCognateIndex(void) {

    return (int)myAlignment->getCognateIndex();
}

/* A Poisson number (the means here are small: the product of uniforms
   is taken in parts, so that exp(-mean) is never too small). */
size_t PIPStochasticMapping::drawPoisson(double mean) {

    size_t n = 0;
    while (mean > 0.0)
        {
        const double part = (mean > 20.0) ? 20.0 : mean;
        mean -= part;
        const double limit = std::exp(-part);
        double p = uniform01();
        while (p > limit)
            {
            n++;
            p *= uniform01();
            }
        }
    return n;
}

/* A time before the lower end of the branch above the node, with density
   in proportion to exp(-mu w) for w between zero and the length of the
   branch. It is how long before the node a character that is at the node
   was inserted, and how long after the upper end a character that does
   not reach the node was deleted. */
double PIPStochasticMapping::drawTimeBeforeEnd(size_t node) {

    const double mu = myIndelRates->getDeletionRate();
    const double b = poBranchLength[node];
    const double dead = 1.0 - survival[node];
    double w = -std::log1p(-uniform01() * dead) / mu;
    if (dead <= 0.0)
        w = uniform01() * b;            // a branch too short for a deletion to be told from none
    return (w < b) ? w : b;
}

size_t PIPStochasticMapping::drawCategory(void) {

    if (numCategories <= 1)
        return 0;
    return std::min((size_t)(uniform01() * (double)numCategories), numCategories - 1);
}

/* A character at the node leaves no residue at a tip. */
double PIPStochasticMapping::noneBelow(size_t node) const {

    if (poSeqRow[node] >= 0)
        return 0.0;
    return noResidueBelow[poLeft[node]] * noResidueBelow[poRight[node]];
}

void PIPStochasticMapping::newLineage(MappedLineage& lin, int column, size_t category) const {

    lin.column = column;
    lin.rateCategory = (int)category;
    lin.presence.assign(numNodes, 0);
    lin.nodeState.assign(numNodes, -1);
    lin.nodeLink.assign(numNodes, -1);
}

/* The insertion of the lineage on the branch above the node, at which it
   is present with a state that is already drawn: the time, the state at
   the insertion and the substitutions from there to the node. */
void PIPStochasticMapping::drawInsertion(size_t node, int lineage, MappedHistory& hist) {

    const MappedLineage& lin = hist.lineages[(size_t)lineage];
    const double b = poBranchLength[node];
    const double birth = b - drawTimeBeforeEnd(node);

    MappedEvent e;
    e.kind      = MappedEvent::Insertion;
    e.time      = birth;
    e.lineage   = lineage;
    e.fromState = -1;
    e.link      = lineage;
    lineageRate = tiProbs->getCategoryRate((size_t)lin.rateCategory);
    e.toState   = drawFreshLinkSubstitutions(b - birth, lin.nodeState[node], lineage, substitutionWork);
    hist.events[node].push_back(e);
    emitSubstitutions(hist.events[node], substitutionWork, birth, lineage);
}

/* The lineage on every branch below the node top, at which it is present.
   For a lineage of the alignment the residues of its column are read
   (readColumn) and the partials of its rate category are in allPartials;
   another lineage has no residue anywhere. */
void PIPStochasticMapping::drawBelow(size_t top, int lineage, bool inAlignment, MappedHistory& hist) {

    const size_t n = numStates;
    MappedLineage& lin = hist.lineages[(size_t)lineage];
    const size_t cat = (size_t)lin.rateCategory;
    const double* const partialsOfCategory = allPartials.data() + cat * numNodes * n;
    lineageRate = tiProbs->getCategoryRate(cat);

    // a node comes after everything below it, so going down the list visits a node after its ancestor
    for (size_t i=top; i-- > 0; )
        {
        const int u = poParent[i];
        if (u < 0 || lin.presence[(size_t)u] == 0)
            continue;
        const int a = lin.nodeState[(size_t)u];
        const double b = poBranchLength[i];
        std::vector<MappedEvent>& events = hist.events[i];

        if (inAlignment == true && residuesBelow[i] > 0)
            {
            // there is a residue at or below the lower end: the character is there
            const double* const tp = tiProbs->getTransitionProbability(b, cat).begin();
            int g = tipState[i];
            if (poLeft[i] >= 0)
                {
                const double* const li = partialsOfCategory + i * n;
                double sum = 0.0;
                for (size_t s=0; s<n; s++)
                    sum += tp[(size_t)a * n + s] * li[s];
                if (TKF91::isPositiveFinite(sum) == false)
                    Msg::error("A character cannot be at a node at which it must be in PIP stochastic mapping");
                double x = uniform01() * sum;
                g = -1;
                for (size_t s=0; s<n; s++)
                    {
                    const double w = tp[(size_t)a * n + s] * li[s];
                    if (w <= 0.0)
                        continue;
                    g = (int)s;
                    x -= w;
                    if (x < 0.0)
                        break;
                    }
                }
            lin.presence[i]  = 1;
            lin.nodeState[i] = g;
            lin.nodeLink[i]  = lineage;
            drawEndpointConditionedSubstitutions(b, a, g, tp[(size_t)a * n + (size_t)g], lineage, substitutionWork);
            emitSubstitutions(events, substitutionWork, 0.0, lineage);
            continue;
            }

        // no residue at or below the lower end: deleted on the branch, or there and without a residue below
        const double there = survival[i] * noneBelow(i);
        if (uniform01() * noResidueBelow[i] < there)
            {
            const int g = drawFreeEndSubstitutions(b, a, lineage, substitutionWork);
            lin.presence[i]  = 1;
            lin.nodeState[i] = g;
            lin.nodeLink[i]  = lineage;
            emitSubstitutions(events, substitutionWork, 0.0, lineage);
            }
        else
            {
            const double death = drawTimeBeforeEnd(i);
            const int died = drawFreeEndSubstitutions(death, a, lineage, substitutionWork);
            emitSubstitutions(events, substitutionWork, 0.0, lineage);
            MappedEvent d;
            d.kind      = MappedEvent::Deletion;
            d.time      = death;
            d.lineage   = lineage;
            d.fromState = died;
            d.toState   = -1;
            d.link      = lineage;
            events.push_back(d);
            }
        }
}

/* The history of the character of a column. */
void PIPStochasticMapping::drawColumn(size_t column, int lineage, MappedHistory& hist) {

    const size_t n = numStates;
    const size_t root = numNodes - 1;

    // the terms of the likelihood of the column, and the partials of every rate category
    const int numResidues = readColumn(column);
    termValue.clear();
    termLnScale.clear();
    termNode.clear();
    termCategory.clear();
    allPartials.resize(numCategories * numNodes * n);
    for (size_t k=0; k<numCategories; k++)
        {
        upwardPass(k, numResidues);
        std::copy(partials.begin(), partials.begin() + (std::ptrdiff_t)(numNodes * n), allPartials.begin() + (std::ptrdiff_t)(k * numNodes * n));
        }
    if (termValue.empty())
        Msg::error("Column " + std::to_string(column) + " has probability zero in PIP stochastic mapping");

    // the rate category and the node above which the character was inserted
    double top = termLnScale[0];
    for (size_t j=1; j<termLnScale.size(); j++)
        top = std::max(top, termLnScale[j]);
    double total = 0.0;
    for (size_t j=0; j<termValue.size(); j++)
        {
        termValue[j] *= std::exp(termLnScale[j] - top);
        total += termValue[j];
        }
    if (TKF91::isPositiveFinite(total) == false)
        Msg::error("Column " + std::to_string(column) + " has probability zero in PIP stochastic mapping");
    double x = uniform01() * total;
    size_t pick = termValue.size() - 1;
    for (size_t j=0; j<termValue.size(); j++)
        {
        x -= termValue[j];
        if (x < 0.0)
            {
            pick = j;
            break;
            }
        }
    const size_t v = (size_t)termNode[pick];
    const size_t cat = (size_t)termCategory[pick];

    MappedLineage& lin = hist.lineages[(size_t)lineage];
    newLineage(lin, (int)column, cat);

    // its state at that node
    const double* const lv = allPartials.data() + (cat * numNodes + v) * n;
    double sum = 0.0;
    for (size_t s=0; s<n; s++)
        sum += equilibriumFrequencies[s] * lv[s];
    x = uniform01() * sum;
    int g = -1;
    for (size_t s=0; s<n; s++)
        {
        const double w = equilibriumFrequencies[s] * lv[s];
        if (w <= 0.0)
            continue;
        g = (int)s;
        x -= w;
        if (x < 0.0)
            break;
        }
    if (g < 0)
        Msg::error("No state for a character at the node of its insertion in PIP stochastic mapping");
    lin.presence[v]  = 1;
    lin.nodeState[v] = g;
    lin.nodeLink[v]  = lineage;

    if (v != root)
        drawInsertion(v, lineage, hist);
    drawBelow(v, lineage, true, hist);
}

/* A character inserted on the branch above the node that is at the node
   and leaves no residue at a tip. */
void PIPStochasticMapping::drawSilentLineage(size_t node, int lineage, MappedHistory& hist) {

    MappedLineage& lin = hist.lineages[(size_t)lineage];
    newLineage(lin, -1, drawCategory());

    // the process is at stationarity, so the state at the node is from the stationary frequencies
    lin.presence[node]  = 1;
    lin.nodeState[node] = drawFromEquilibrium();
    lin.nodeLink[node]  = lineage;
    drawInsertion(node, lineage, hist);
    drawBelow(node, lineage, false, hist);
}

/* A character inserted and deleted on the branch above the node. How
   long it lasts, d, has density in proportion to (b - d) mu exp(-mu d):
   the deletion after a time d, and b - d places for the insertion. */
void PIPStochasticMapping::drawHiddenLink(size_t node, int link, MappedHistory& hist) {

    const double b = poBranchLength[node];
    double d = drawTimeBeforeEnd(node);
    for (size_t attempt=0; attempt<maxRejectionAttempts && uniform01() * b >= b - d; attempt++)
        d = drawTimeBeforeEnd(node);            // (accepted at least half of the time)
    const double birth = uniform01() * (b - d);

    std::vector<MappedEvent>& events = hist.events[node];
    lineageRate = tiProbs->getCategoryRate(drawCategory());
    MappedEvent e;
    e.kind      = MappedEvent::Insertion;
    e.time      = birth;
    e.lineage   = -1;
    e.fromState = -1;
    e.toState   = drawFromEquilibrium();
    e.link      = link;
    events.push_back(e);
    const int died = drawFreeEndSubstitutions(d, e.toState, -1, substitutionWork);
    emitSubstitutions(events, substitutionWork, birth, link);
    MappedEvent x;
    x.kind      = MappedEvent::Deletion;
    x.time      = birth + d;
    x.lineage   = -1;
    x.fromState = died;
    x.toState   = -1;
    x.link      = link;
    events.push_back(x);
}

/* Put the events of the branch above the node in the order of time, give
   every insertion the link to its left at that time, and check that the
   events turn the sequence at the upper end into the sequence at the
   lower end, link for link and state for state. */
void PIPStochasticMapping::orderBranch(size_t node, MappedHistory& hist) {

    std::vector<MappedEvent>& events = hist.events[node];
    std::stable_sort(events.begin(), events.end(), [](const MappedEvent& x, const MappedEvent& y){ return x.time < y.time; });

    const size_t u = (size_t)poParent[node];
    replayLinks.clear();
    replayStates.clear();
    for (const MappedLineage& lin : hist.lineages)
        {
        if (lin.presence[u])
            {
            replayLinks.push_back(lin.nodeLink[u]);
            replayStates.push_back(lin.nodeState[u]);
            }
        }

    for (MappedEvent& e : events)
        {
        if (e.kind == MappedEvent::Insertion)
            {
            // the links are in the order of their keys
            size_t where = 0;
            while (where < replayLinks.size() && linkKey[(size_t)replayLinks[where]] < linkKey[(size_t)e.link])
                where++;
            e.leftLink = (where == 0) ? -1 : replayLinks[where - 1];
            replayLinks.insert(replayLinks.begin() + (std::ptrdiff_t)where, e.link);
            replayStates.insert(replayStates.begin() + (std::ptrdiff_t)where, e.toState);
            continue;
            }
        size_t at = 0;
        while (at < replayLinks.size() && replayLinks[at] != e.link)
            at++;
        if (at == replayLinks.size() || replayStates[at] != e.fromState)
            Msg::error("An event does not start from the state of its link in PIP stochastic mapping");
        if (e.kind == MappedEvent::Deletion)
            {
            replayLinks.erase(replayLinks.begin() + (std::ptrdiff_t)at);
            replayStates.erase(replayStates.begin() + (std::ptrdiff_t)at);
            }
        else
            replayStates[at] = e.toState;
        }

    size_t at = 0;
    bool same = true;
    for (const MappedLineage& lin : hist.lineages)
        {
        if (lin.presence[node] == 0)
            continue;
        if (at >= replayLinks.size() || replayLinks[at] != lin.nodeLink[node] || replayStates[at] != lin.nodeState[node])
            {
            same = false;
            break;
            }
        at++;
        }
    if (same == false || at != replayLinks.size())
        Msg::error("The events of a branch do not give the sequence at its lower end in PIP stochastic mapping");
}

MappedHistory PIPStochasticMapping::sampleHistory(void) {

    tree = myTree->getTree(taxonMask);
    if (tree == nullptr)
        Msg::error("Could not find the tree in PIP stochastic mapping");
    alignment = myAlignment->getAlignment();
    if (alignment == nullptr)
        Msg::error("Could not find the alignment in PIP stochastic mapping");
    numSegments = alignment->getNumSegments();

    readTree();
    setBranchFactors();
    cacheRateMatrix(numStates, equilibriumFrequencies);

    const size_t root = numNodes - 1;
    poParent.assign(numNodes, -1);
    for (size_t i=0; i<numNodes; i++)
        {
        if (poLeft[i] >= 0)
            poParent[(size_t)poLeft[i]] = (int)i;
        if (poRight[i] >= 0)
            poParent[(size_t)poRight[i]] = (int)i;
        }

    // the numbers of characters that reach no tip, for the branch above every node
    const double lambda = myIndelRates->getInsertionRate();
    std::vector<size_t> numSilentAt(numNodes, 0), numHiddenAt(numNodes, 0);
    size_t numSilent = 0, numHidden = 0;
    for (size_t i=0; i<root; i++)
        {
        const double atNode = nu * iotaBeta[i];                     // lambda b beta: inserted on the branch and at the node
        numSilentAt[i] = drawPoisson(atNode * noneBelow(i));
        numHiddenAt[i] = drawPoisson(lambda * poBranchLength[i] - atNode);
        numSilent += numSilentAt[i];
        numHidden += numHiddenAt[i];
        }

    // The order of the characters: the columns in their order, the others
    // among them in a uniform random order. Every character has a key, a
    // uniform random number; those of the columns are put in order.
    const size_t numLineages = numSegments + numSilent;
    keyWork.resize(numSegments);
    for (size_t c=0; c<numSegments; c++)
        keyWork[c] = uniform01();
    std::sort(keyWork.begin(), keyWork.end());
    std::vector<std::pair<double,int>> order;           // key, column or -1
    order.reserve(numLineages);
    for (size_t c=0; c<numSegments; c++)
        order.push_back(std::make_pair(keyWork[c], (int)c));
    for (size_t s=0; s<numSilent; s++)
        order.push_back(std::make_pair(uniform01(), -1));
    std::stable_sort(order.begin(), order.end(), [](const std::pair<double,int>& x, const std::pair<double,int>& y){ return x.first < y.first; });

    MappedHistory hist;
    hist.lineages.resize(numLineages);
    hist.events.assign(numNodes, std::vector<MappedEvent>());
    hist.numSilentLineages = numSilent;
    hist.numHiddenLinks    = numHidden;
    hist.numLinks          = numLineages + numHidden;       // a lineage has one link, with its number
    linkKey.resize(hist.numLinks);
    orderWork.clear();                                      // the lineages that are not columns
    for (size_t k=0; k<numLineages; k++)
        {
        linkKey[k] = order[k].first;
        if (order[k].second < 0)
            orderWork.push_back((int)k);
        }
    for (size_t h=0; h<numHidden; h++)
        linkKey[numLineages + h] = uniform01();

    for (size_t k=0; k<numLineages; k++)
        {
        if (order[k].second >= 0)
            drawColumn((size_t)order[k].second, (int)k, hist);
        }
    size_t nextSilent = 0, nextHidden = numLineages;
    for (size_t i=0; i<root; i++)
        {
        for (size_t s=0; s<numSilentAt[i]; s++)
            drawSilentLineage(i, orderWork[nextSilent++], hist);
        for (size_t h=0; h<numHiddenAt[i]; h++)
            drawHiddenLink(i, (int)nextHidden++, hist);
        }

    for (size_t i=0; i<root; i++)
        orderBranch(i, hist);

    return hist;
}

/* The tree, the alignment and the parameters of the history, for the
   record that HistoryMapper writes. */
void PIPStochasticMapping::describeTree(MappedTree& t) const {

    t.numNodes      = numNodes;
    t.numTaxa       = alignment->getNumTaxa();
    t.numStates     = numStates;
    t.numSegments   = numSegments;
    t.numCategories = numCategories;
    t.parent        = poParent;
    t.left          = poLeft;
    t.right         = poRight;
    t.isLeaf.assign(numNodes, 0);
    t.branchLength  = poBranchLength;
    t.seqRow        = poSeqRow;
    t.names.assign(numNodes, std::string());
    for (size_t i=0; i<numNodes; i++)
        {
        t.isLeaf[i] = (poLeft[i] < 0 && poRight[i] < 0) ? 1 : 0;
        if (poSeqRow[i] >= 0)
            t.names[i] = poNode[i]->getName();
        }
    t.insertionRate = myIndelRates->getInsertionRate();
    t.deletionRate  = myIndelRates->getDeletionRate();
    t.equilibriumFrequencies = equilibriumFrequencies;
}
