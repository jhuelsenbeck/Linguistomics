#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <system_error>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include "Alignment.hpp"
#include "Container.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "ParameterAlignment.hpp"
#include "ParameterFrequencies.hpp"
#include "ParameterGammaShape.hpp"
#include "ParameterIndelRates.hpp"
#include "ParameterTree.hpp"
#include "RandomVariable.hpp"
#include "RateMatrix.hpp"
#include "TKF91BranchFactors.hpp"
#include "TKF91StochasticMapping.hpp"
#include "TransitionProbabilitiesGpu.hpp"
#include "Tree.hpp"


using TKF91::isNotFinite;
using TKF91::isPositiveFinite;


TKF91StochasticMapping::TKF91StochasticMapping(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f, RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng) :
    TKF91Chain(tpc, a, t, r, f, "TKF91 stochastic mapping"),
    myRateMatrix(rateMatrix), modelType(mt), randomVariable(rng) {

    rateMatrixIsReversible = false;
    lineageRate = 1.0;
}

TKF91StochasticMapping::~TKF91StochasticMapping(void) {
}


// --------------------------------------------------------------- rng helpers

double TKF91StochasticMapping::uniform01(void) {

    if (randomVariable == nullptr)
        Msg::error("TKF91 stochastic mapping has no RandomVariable");
    return randomVariable->uniformRv();
}

double TKF91StochasticMapping::exponential(double rate) {

    if (isPositiveFinite(rate) == false)
        return neverHappens;
    return -std::log(1.0 - uniform01()) / rate;
}

int TKF91StochasticMapping::drawFromEquilibrium(void) {

    double u = uniform01(), acc = 0.0;
    for (size_t s=0; s<numStates; s++)
        {
        acc += equilibriumFrequencies[s];
        if (u <= acc)
            return (int)s;
        }
    return (int)numStates - 1;
}

int TKF91StochasticMapping::getCognateIndex(void) {

    return (int)myAlignment->getCognateIndex();
}

// ------------------------------------------------------------ rate matrix

void TKF91StochasticMapping::buildF81RateMatrix(void) {

    double sumSquared = 0.0;
    for (size_t i=0; i<numStates; i++)
        sumSquared += equilibriumFrequencies[i] * equilibriumFrequencies[i];

    const double denominator = 1.0 - sumSquared;
    if (isPositiveFinite(denominator) == false)
        Msg::error("Degenerate stationary frequencies in TKF91 stochastic mapping: cannot normalize the rate matrix");
    const double c = 1.0 / denominator;

    rateMatrix.assign(numStates * numStates, 0.0);
    for (size_t i=0; i<numStates; i++)
        {
        double rowSum = 0.0;
        for (size_t j=0; j<numStates; j++)
            {
            if (i == j)
                continue;
            rateMatrix[i * numStates + j] = c * equilibriumFrequencies[j];
            rowSum += rateMatrix[i * numStates + j];
            }
        rateMatrix[i * numStates + i] = -rowSum;
        }

    rateMatrixIsReversible = true;      // pi(i) c pi(j) == pi(j) c pi(i), identically
}

void TKF91StochasticMapping::cacheRateMatrix(void) {

    if (myRateMatrix == nullptr)
        {
        if (modelType == jc69 || modelType == f81)
            {
            buildF81RateMatrix();
            return;
            }
        Msg::error("TKF91 stochastic mapping was constructed without a rate matrix, so substitution histories cannot be recorded");
        }
    DoubleMatrix& Q = myRateMatrix->getQ();
    if (Q.getNumRows() != numStates || Q.getNumCols() != numStates)
        Msg::error("Rate matrix dimension does not match the number of states in TKF91 stochastic mapping");
    rateMatrix.assign(numStates * numStates, 0.0);
    for (size_t i=0; i<numStates; i++)
        for (size_t j=0; j<numStates; j++)
            rateMatrix[i * numStates + j] = Q(i, j);

    rateMatrixIsReversible = true;
    for (size_t i=0; i<numStates && rateMatrixIsReversible == true; i++)
        {
        for (size_t k=i+1; k<numStates; k++)
            {
            const double forward = equilibriumFrequencies[i] * rateMatrix[i * numStates + k];
            const double reverse = equilibriumFrequencies[k] * rateMatrix[k * numStates + i];
            const double scale = std::fabs(forward) + std::fabs(reverse);
            if (std::fabs(forward - reverse) > reversibilityTolerance * ((scale > 0.0) ? scale : 1.0))
                {
                rateMatrixIsReversible = false;
                break;
                }
            }
        }
}


// ------------------------------------------------------------ event tables

void TKF91StochasticMapping::buildAllEventTables(void) {

    // column c uses site c for its tip characters (the tips in its aliveMask
    // are the emitting tips of column c). The silent events, which do not
    // depend on a column, are built in TKF91Chain::buildChain.
    columnEventTables.assign(numSegments, std::vector<TKF91Event>());
    for (size_t c=0; c<numSegments; c++)
        buildEventTable(columnEmit[c], c, columnEventTables[c]);
}


// ------------------------------------------------- layer 1: skeleton sampler

void TKF91StochasticMapping::enumerateReachableStates(void) {

    // BFS from the all-alive state under silent events and every column emission
    states.clear();
    stateIndex.clear();
    const uint64_t full = fullState();

    std::vector<uint64_t> frontier;
    auto push = [&](uint64_t s)
        {
        if (stateIndex.find(s) == stateIndex.end())
            {
            stateIndex[s] = (int)states.size();
            states.push_back(s);
            frontier.push_back(s);
            }
        };
    push(full);

    while (!frontier.empty())
        {
        std::vector<uint64_t> next;
        for (uint64_t s : frontier)
            {
            for (const TKF91Event& e : silentEvents)
                {
                if (canHappen(s, e))
                    {
                    uint64_t s2 = applyEvent(s, e);
                    if (stateIndex.find(s2) == stateIndex.end())
                        {
                        stateIndex[s2] = (int)states.size();
                        states.push_back(s2);
                        next.push_back(s2);
                        }
                    }
                }
            for (size_t c=0; c<numSegments; c++)
                {
                for (const TKF91Event& e : columnEventTables[c])
                    {
                    if (canHappen(s, e))
                        {
                        uint64_t s2 = applyEvent(s, e);
                        if (stateIndex.find(s2) == stateIndex.end())
                            {
                            stateIndex[s2] = (int)states.size();
                            states.push_back(s2);
                            next.push_back(s2);
                            }
                        }
                    }
                }
            }
        frontier.swap(next);
        }
}

void TKF91StochasticMapping::computeBackward(void) {

    // B[c][S] for c = 1..numSegments+1 (phase 1..C+1), plus B[0] unused.
    // B[C+1] = (I-Z)^{-1} 1 ; B[c] = (I-Z)^{-1} (E_c B[c+1]).
    const size_t C = numSegments;
    const size_t ns = states.size();
    backward.assign(C + 2, std::vector<double>(ns, 0.0));

    auto closure = [&](std::vector<double>& base, std::vector<double>& out) {
        // solve x = base + Z x  by Neumann iteration (cost-to-go form)
        out = base;
        for (size_t it=0; it<maxClosureIterations; it++)
            {
            double maxDelta = 0.0, scale = 1.0;
            std::vector<double> nx = base;
            for (size_t si=0; si<ns; si++)
                {
                const uint64_t s = states[si];
                double add = 0.0;
                for (const TKF91Event& e : silentEvents)
                    if (canHappen(s, e))
                        add += e.weight * out[stateIndex[applyEvent(s, e)]];
                nx[si] += add;
                }
            for (size_t si=0; si<ns; si++)
                {
                maxDelta = std::max(maxDelta, std::fabs(nx[si] - out[si]));
                scale = std::max(scale, std::fabs(nx[si]));
                }
            out.swap(nx);
            if (maxDelta <= closureTolerance * scale)
                return;
            }
        Msg::error("Backward silent-event series failed to converge in TKF91 stochastic mapping");
    };

    // phase C+1: base = 1
    {
        std::vector<double> base(ns, 1.0);
        closure(base, backward[C + 1]);
    }
    for (size_t c=C; c>=1; c--)
        {
        std::vector<double> base(ns, 0.0);
        for (size_t si=0; si<ns; si++)
            {
            const uint64_t s = states[si];
            double v = 0.0;
            for (const TKF91Event& e : columnEventTables[c - 1])
                if (canHappen(s, e))
                    v += e.weight * backward[c + 1][stateIndex[applyEvent(s, e)]];
            base[si] = v;
            }
        closure(base, backward[c]);
        if (c == 1)
            break;
        }
}

void TKF91StochasticMapping::sampleEventSequence(std::vector<const TKF91Event*>& drawn) {

    drawn.clear();
    const size_t C = numSegments;
    uint64_t S = fullState();
    size_t c = 1;

    std::vector<const TKF91Event*> cand;
    std::vector<int> candPhase;         // phase after the event (for column advance)
    std::vector<double> w;

    for (size_t guard=0; ; guard++)
        {
        if (guard > 10ull * (C + 1) + 1000000ull)
            Msg::error("Runaway history in TKF91 stochastic mapping");

        cand.clear();
        candPhase.clear();
        w.clear();

        // silent events (phase unchanged)
        for (const TKF91Event& e : silentEvents)
            if (canHappen(S, e))
                {
                const uint64_t s2 = applyEvent(S, e);
                cand.push_back(&e);
                candPhase.push_back((int)c);
                w.push_back(e.weight * backward[c][stateIndex[s2]]);
                }
        // emit column c (phase -> c+1)
        if (c <= C)
            for (const TKF91Event& e : columnEventTables[c - 1])
                if (canHappen(S, e))
                    {
                    const uint64_t s2 = applyEvent(S, e);
                    cand.push_back(&e);
                    candPhase.push_back((int)c + 1);
                    w.push_back(e.weight * backward[c + 1][stateIndex[s2]]);
                    }
        // terminate (only in phase C+1)
        bool canTerminate = (c == C + 1);
        double terminateW = canTerminate ? 1.0 : 0.0;

        double norm = terminateW;
        for (double x : w) norm += x;
        if (isPositiveFinite(norm) == false)
            Msg::error("Zero-mass state in TKF91 stochastic mapping forward sampler");

        double u = uniform01() * norm, acc = 0.0;
        int chosen = -1;
        for (size_t k=0; k<w.size(); k++)
            {
            acc += w[k];
            if (u <= acc)
                {
                chosen = (int)k;
                break;
                }
            }
        if (chosen < 0)
            {
            // terminate
            if (!canTerminate)
                Msg::error("Sampling fell through without terminating in TKF91 stochastic mapping");
            return;
            }

        drawn.push_back(cand[chosen]);
        S = applyEvent(S, *cand[chosen]);
        c = (size_t)candPhase[chosen];
        }
}


// ------------------------------------ layers 2 + 3: realize one link lineage

void TKF91StochasticMapping::realizeLineage(const TKF91Event& ev, int lineageIndex, MappedHistory& hist) {

    const size_t n = numStates;
    const uint64_t A = ev.aliveMask;
    const int r = ev.birthNode;

    MappedLineage lin;
    lin.column = ev.column;
    lin.presence.assign(numNodes, 0);
    lin.nodeState.assign(numNodes, -1);
    for (size_t i=0; i<numNodes; i++)
        if ((A >> i) & 1)
            lin.presence[i] = 1;

    // ---- layer 2a: peel this lineage (fill fWork for its alive nodes) ----
    // the same f that gave the weight of the event, so that the node states
    // can be drawn from the top down. A silent lineage has no tips, so the
    // column is not read for it.
    const size_t col = (ev.column >= 0) ? (size_t)ev.column : 0;
    size_t cat = 0;
    if (numCategories > 1)
        {
        // The rate category of the lineage. The weight of the event is the
        // average of its weights under the categories, so the category is
        // drawn with probability proportional to those weights.
        categoryWork.assign(numCategories, 0.0);
        double norm = 0.0;
        for (size_t k=0; k<numCategories; k++)
            {
            peel(r, A, col, k);
            const double* const fr = fAt(k, (size_t)r);
            double w = 0.0;
            for (size_t a=0; a<n; a++)
                w += equilibriumFrequencies[a] * fr[a];
            categoryWork[k] = w;
            norm += w;
            }
        double u = uniform01() * norm, acc = 0.0;
        cat = numCategories - 1;
        for (size_t k=0; k<numCategories; k++)
            {
            acc += categoryWork[k];
            if (u <= acc)
                {
                cat = k;
                break;
                }
            }
        }
    else
        {
        peel(r, A, col, 0);
        }
    lin.rateCategory = (int)cat;
    lineageRate = tiProbs->getCategoryRate(cat);

    // ---- layer 2b: FFBS node states, top (r) down ----
    // birth-node state ~ pi(a) f_r(a)
    {
        const double* const fr = fAt(cat, (size_t)r);
        double norm = 0.0;
        for (size_t a=0; a<n; a++) norm += equilibriumFrequencies[a]*fr[a];
        double u = uniform01()*norm, acc = 0.0;
        int drawn = (int)n-1;
        for (size_t a=0; a<n; a++){ acc += equilibriumFrequencies[a]*fr[a]; if (u<=acc){drawn=(int)a;break;} }
        lin.nodeState[r] = drawn;
    }
    // children in reverse post-order (parent before child)
    for (size_t ii=0; ii<numNodes; ii++)
        {
        const size_t i = numNodes - 1 - ii;
        if (((A >> i) & 1) == 0 || (int)i == r)
            continue;
        const int par = poParent[i];
        if (par < 0 || ((A >> par) & 1) == 0 || lin.nodeState[par] < 0)
            continue;
        if (poIsLeaf[i])
            {
            lin.nodeState[i] = (ev.column >= 0) ? (int)(*alignment)(poSeqRow[i], ev.column) : drawFromEquilibrium();
            continue;
            }

        // child state g ~ (H_i p(a->g) + N_i pi(g)) f_i(g)
        const int a = lin.nodeState[par];
        const double* const fi = fAt(cat, i);
        const double* const tp = tiMatrixAt(cat, i);
        const double hi = homologousProbability[i], ni = nonHomologousProbability[i];
        const double* const row = tp + (size_t)a*n;
        double norm = 0.0;
        for (size_t g=0; g<n; g++) norm += (hi*row[g] + ni*equilibriumFrequencies[g]) * fi[g];
        double u = uniform01()*norm, acc = 0.0;
        int drawn = (int)n-1;
        for (size_t g=0; g<n; g++){ acc += (hi*row[g]+ni*equilibriumFrequencies[g])*fi[g]; if (u<=acc){drawn=(int)g;break;} }
        lin.nodeState[i] = drawn;
        }

    if (poParent[r] >= 0)
        {
        const int born = drawFreshLinkSubstitutions(poBranchLength[r], lin.nodeState[r], lineageIndex, substitutionWork);
        MappedEvent b;
        b.kind      = MappedEvent::Insertion;
        b.time      = 0.0;
        b.lineage   = lineageIndex;
        b.fromState = -1;
        b.toState   = born;
        hist.events[r].push_back(b);
        emitSubstitutions(hist.events[r], substitutionWork, 0.0);
        }

    for (size_t v=0; v<numNodes; v++)
        {
        const int u = poParent[v];
        if (u < 0)
            continue;
        const bool aliveU = ((A >> u) & 1) != 0;
        const bool aliveV = ((A >> v) & 1) != 0;
        const double L = poBranchLength[v];

        if (aliveU && aliveV)
            {
            // split H vs N given the two endpoint states, exactly the two terms
            // of the alive-child factor
            const int a = lin.nodeState[u], g = lin.nodeState[v];
            const double* const tp = tiMatrixAt(cat, v);
            const double hTerm = homologousProbability[v] * tp[(size_t)a*n + (size_t)g];
            const double nTerm = nonHomologousProbability[v] * equilibriumFrequencies[g];
            const bool survived = (uniform01() * (hTerm + nTerm) <= hTerm);
            if (survived)
                {
                // link persisted: substitutions a->g along the branch
                drawEndpointConditionedSubstitutions(L, a, g, tp[(size_t)a*n + (size_t)g], lineageIndex, substitutionWork);
                emitSubstitutions(hist.events[v], substitutionWork, 0.0);
                }
            else
                {
                const double tDeath = drawDeathTime(L);
                const int died = drawFreeEndSubstitutions(tDeath, a, lineageIndex, substitutionWork);
                emitSubstitutions(hist.events[v], substitutionWork, 0.0);
                MappedEvent d;
                d.kind      = MappedEvent::Deletion;
                d.time      = tDeath;
                d.lineage   = lineageIndex;
                d.fromState = died;
                d.toState   = -1;
                hist.events[v].push_back(d);

                const double tBirth = tDeath + uniform01()*(L - tDeath);
                const int born = drawFreshLinkSubstitutions(L - tBirth, g, lineageIndex, substitutionWork);
                MappedEvent b;
                b.kind      = MappedEvent::Insertion;
                b.time      = tBirth;
                b.lineage   = lineageIndex;
                b.fromState = -1;
                b.toState   = born;
                hist.events[v].push_back(b);
                emitSubstitutions(hist.events[v], substitutionWork, tBirth);
                }
            }
        else if (aliveU && !aliveV)
            {
            const double tDeath = drawDeathTime(L);
            const int died = drawFreeEndSubstitutions(tDeath, lin.nodeState[u], lineageIndex, substitutionWork);
            emitSubstitutions(hist.events[v], substitutionWork, 0.0);
            MappedEvent d;
            d.kind      = MappedEvent::Deletion;
            d.time      = tDeath;
            d.lineage   = lineageIndex;
            d.fromState = died;
            d.toState   = -1;
            hist.events[v].push_back(d);
            }
        }

    hist.lineages[lineageIndex] = std::move(lin);
}


// ------------------------------------------------------------- default layer 3

void TKF91StochasticMapping::requireRateMatrix(void) const {

    if (rateMatrix.empty())
        Msg::error("No rate matrix is cached in TKF91 stochastic mapping, so substitutions cannot be drawn");
}

double TKF91StochasticMapping::drawDeathTime(double branchLength) {

    // time of a deletion known to fall within the branch: exponential with rate mu,
    // truncated to [0, branchLength]. Degenerates to uniform as mu*L goes to zero.
    if (deletionRate * branchLength < 1e-12)
        return uniform01() * branchLength;
    return -std::log(1.0 - uniform01() * (1.0 - std::exp(-deletionRate * branchLength))) / deletionRate;
}

void TKF91StochasticMapping::emitSubstitutions(std::vector<MappedEvent>& branchEvents, const std::vector<MappedEvent>& subs, double offset) const {

    // the samplers work in segment-local time; branch time is what gets recorded
    branchEvents.reserve(branchEvents.size() + subs.size());
    for (size_t i=0; i<subs.size(); i++)
        {
        MappedEvent e = subs[i];
        e.time += offset;
        branchEvents.push_back(e);
        }
}

int TKF91StochasticMapping::simulateForward(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out) {

    out.clear();
    const size_t n = numStates;
    int cur = startState;
    double t = 0.0;
    for (;;)
        {
        const double qii = -rateMatrix[(size_t)cur*n + (size_t)cur];
        if (isPositiveFinite(qii) == false)
            break;                                    // absorbing state: nothing further happens
        t += exponential(qii * lineageRate);          // the lineage has its own substitution rate
        if (t >= segmentLength)
            break;
        double u = uniform01()*qii, acc = 0.0;
        int nxt = cur;
        for (size_t j=0; j<n; j++)
            {
            if ((int)j == cur)
                continue;
            acc += rateMatrix[(size_t)cur*n + j];
            if (u <= acc)
                {
                nxt = (int)j;
                break;
                }
            }
        MappedEvent e;
        e.kind      = MappedEvent::Substitution;
        e.time      = t;
        e.lineage   = lineage;
        e.fromState = cur;
        e.toState   = nxt;
        out.push_back(e);
        cur = nxt;
        }
    return cur;
}

/* Both ends pinned: the link is present at both nodes and its states there are
   already drawn. endProbability is the transition probability from the one
   state to the other over the branch, for the rate of the lineage. */
void TKF91StochasticMapping::drawEndpointConditionedSubstitutions(double segmentLength, int startState, int endState, double endProbability, int lineage, std::vector<MappedEvent>& out) {

    requireRateMatrix();
    if (sampleEndpointConditionedPath(rateMatrix.data(), numStates, lineageRate, segmentLength, startState, endState,
                                      endProbability, randomVariable, lineage, out, pathWork, pathTerms) == false)
        Msg::error("No substitution history leads from state " + std::to_string(startState) + " to state " + std::to_string(endState) + " in TKF91 stochastic mapping");
}

/* Draw the substitutions on a stretch of branch of length segmentLength,
   given the state at its start and the state at its end, for the rate
   matrix q (n * n, by rows) run at the given rate. Returns false if the end
   state cannot be reached from the start state.

   The method is uniformization (Jensen 1953; for histories given both
   ends, Hobolth and Stone 2009, section 2.3). With mu the largest rate of
   leaving a state, the process is a chain with transition matrix
   R = I + Q/mu that makes its moves at the times of a Poisson process of
   rate mu. Some of those moves leave the state as it is. Then

       p(a -> g in time T) = sum_k Poisson(k; mu T) (R^k)_ag

   and a history is drawn in three steps:

     1. the number of moves k, with probability in proportion to its term
        in the sum;
     2. the times of the moves, k uniform draws on the stretch, in order;
     3. the states, one after the other: from state x at move i, the next
        state is c with probability in proportion to R_xc (R^(k-i))_cg.

   Moves that leave the state as it is are not written to out. Nothing is
   rejected, so the cost does not depend on how improbable the end state
   is. (Simulating forward until the history happens to end in the right
   state, which this replaces, needs about 1/p tries.)

   endProbability is p(a -> g in time T), which the caller has. It lets
   step 1 stop at the first k at which the running sum reaches the drawn
   point, which is k = 0 for most stretches. If it is a little larger than
   the sum (it may have been computed for a branch length that differs in
   the tenth decimal place), the sum itself is used.

   work and terms are scratch space. */
bool TKF91StochasticMapping::sampleEndpointConditionedPath(const double* q, size_t n, double rate, double segmentLength, int startState, int endState,
                                                           double endProbability, RandomVariable* rng, int lineage, std::vector<MappedEvent>& out,
                                                           std::vector<double>& work, std::vector<double>& terms) {

    out.clear();
    const size_t a = (size_t)startState, g = (size_t)endState;

    // mu, and the expected number of moves
    double mu = 0.0;
    for (size_t i=0; i<n; i++)
        {
        if (-q[i * n + i] > mu)
            mu = -q[i * n + i];
        }
    const double expectedMoves = mu * rate * segmentLength;
    if (!(expectedMoves > 0.0) || std::isinf(expectedMoves))
        return (a == g);        // nothing can happen on this stretch

    // 1. the number of moves. work holds the vectors w_k = R^k e_g, so that
    //    (R^k)_ag = w_k[a].
    const size_t maxMoves = (size_t)(expectedMoves + 12.0 * std::sqrt(expectedMoves) + 40.0);
    const double u = rng->uniformRv();
    const double target = u * endProbability;
    const double logExpected = std::log(expectedMoves);
    double logPoisson = -expectedMoves;
    double sum = 0.0;
    bool found = false;
    size_t numMoves = 0;
    terms.clear();
    if (work.size() < n)
        work.resize(n);
    for (size_t c=0; c<n; c++)
        work[c] = 0.0;
    work[g] = 1.0;
    for (size_t k=0; k<=maxMoves; k++)
        {
        if (k > 0)
            {
            // w_k = R w_(k-1) = w_(k-1) + Q w_(k-1) / mu
            if (work.size() < (k + 1) * n)
                work.resize((k + 1) * n);
            const double* prev = work.data() + (k - 1) * n;
            double* next = work.data() + k * n;
            for (size_t x=0; x<n; x++)
                {
                const double* row = q + x * n;
                double dot = 0.0;
                for (size_t c=0; c<n; c++)
                    dot += row[c] * prev[c];
                const double value = prev[x] + dot / mu;
                next[x] = (value > 0.0) ? value : 0.0;
                }
            logPoisson += logExpected - std::log((double)k);
            }
        const double term = std::exp(logPoisson) * work[k * n + a];
        terms.push_back(term);
        sum += term;
        if (sum > 0.0 && endProbability > 0.0 && sum >= target)
            {
            numMoves = k;
            found = true;
            break;
            }
        }
    if (found == false)
        {
        // endProbability was more than the sum: draw from the terms themselves
        if (!(sum > 0.0))
            return false;
        const double target2 = u * sum;
        double acc = 0.0;
        for (size_t k=0; k<terms.size(); k++)
            {
            acc += terms[k];
            if (terms[k] > 0.0)
                numMoves = k;       // the last term that is possible, if rounding leaves acc short
            if (terms[k] > 0.0 && acc >= target2)
                break;
            }
        }
    if (numMoves == 0)
        return true;

    // 2. the times of the moves
    terms.resize(numMoves);
    for (size_t i=0; i<numMoves; i++)
        terms[i] = rng->uniformRv() * segmentLength;
    std::sort(terms.begin(), terms.end());

    // 3. the states
    size_t cur = a;
    for (size_t i=1; i<=numMoves; i++)
        {
        const double* w = work.data() + (numMoves - i) * n;
        const double* row = q + cur * n;
        double norm = 0.0;
        for (size_t c=0; c<n; c++)
            {
            const double r = ((c == cur) ? 1.0 : 0.0) + row[c] / mu;
            if (r > 0.0)
                norm += r * w[c];
            }
        if (!(norm > 0.0))
            return false;
        const double v = rng->uniformRv() * norm;
        double acc = 0.0;
        size_t nxt = n;
        size_t lastPossible = n;
        for (size_t c=0; c<n; c++)
            {
            const double r = ((c == cur) ? 1.0 : 0.0) + row[c] / mu;
            const double weight = (r > 0.0) ? r * w[c] : 0.0;
            if (weight > 0.0)
                lastPossible = c;
            acc += weight;
            if (weight > 0.0 && acc >= v)
                {
                nxt = c;
                break;
                }
            }
        if (nxt == n)
            nxt = lastPossible;
        if (nxt != cur)
            {
            MappedEvent e;
            e.kind      = MappedEvent::Substitution;
            e.time      = terms[i - 1];
            e.lineage   = lineage;
            e.fromState = (int)cur;
            e.toState   = (int)nxt;
            out.push_back(e);
            cur = nxt;
            }
        }
    return (cur == g);
}

int TKF91StochasticMapping::drawFreeEndSubstitutions(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out) {

    requireRateMatrix();
    return simulateForward(segmentLength, startState, lineage, out);
}

int TKF91StochasticMapping::drawFreshLinkSubstitutions(double segmentLength, int endState, int lineage, std::vector<MappedEvent>& out) {

    requireRateMatrix();

    if (rateMatrixIsReversible == true)
        {
        const int born = simulateForward(segmentLength, endState, lineage, reversalWork);
        out.clear();
        out.reserve(reversalWork.size());
        for (size_t i=reversalWork.size(); i>0; i--)
            {
            const MappedEvent& f = reversalWork[i-1];
            MappedEvent e;
            e.kind      = MappedEvent::Substitution;
            e.time      = segmentLength - f.time;     // later in the forward pass is earlier here
            e.lineage   = lineage;
            e.fromState = f.toState;                  // and the jump runs the other way
            e.toState   = f.fromState;
            out.push_back(e);
            }
        return born;
        }

    for (size_t attempt=0; attempt<maxRejectionAttempts; attempt++)
        {
        const int b = drawFromEquilibrium();
        if (simulateForward(segmentLength, b, lineage, out) == endState)
            return b;
        }
    Msg::error("Fresh-link substitution sampling failed to converge in TKF91 stochastic mapping");
    return endState;
}


// ------------------------------------------------------------------ entry point

MappedHistory TKF91StochasticMapping::sampleHistory(void) {

    // the present tree and alignment of the word; then the tree coordinates,
    // factors, columns and silent events
    readTreeAndAlignment();
    buildChain();
    cacheRateMatrix();
    buildAllEventTables();

    enumerateReachableStates();
    computeBackward();

    if (const char* probe = std::getenv("TKF91_PROBE_NORMALIZER"))
        {
        (void)probe;
        double Z = immortalProbability * backward[1][stateIndex[fullState()]];
        std::fprintf(stderr, "NORMALIZER %.15e\n", Z);
        }

    std::vector<const TKF91Event*> drawn;
    sampleEventSequence(drawn);

    MappedHistory hist;
    hist.events.assign(numNodes, std::vector<MappedEvent>());
    hist.lineages.assign(drawn.size(), MappedLineage());
    hist.numSilentLineages = 0;

    for (size_t k=0; k<drawn.size(); k++)
        {
        realizeLineage(*drawn[k], (int)k, hist);
        if (drawn[k]->column < 0)
            hist.numSilentLineages++;
        }

    for (size_t v=0; v<numNodes; v++)
        std::sort(hist.events[v].begin(), hist.events[v].end(),
                  [](const MappedEvent& x, const MappedEvent& y){ return x.time < y.time; });

    return hist;
}

std::vector<MappedHistory> TKF91StochasticMapping::sampleHistories(size_t n) {

    std::vector<MappedHistory> out;
    out.reserve(n);
    for (size_t i=0; i<n; i++)
        out.push_back(sampleHistory());
    return out;
}

double TKF91StochasticMapping::validateExpectations(size_t n, std::string* report) {

    (void)n;
    if (report != nullptr)
        *report = "validateExpectations() is not yet implemented; layer 3 (continuous times) is unvalidated. Layers 1-2 are exact.";
    // negative means "not computed": a relative discrepancy is non-negative, and a
    // NaN sentinel would be undefined behaviour under -ffinite-math-only
    return notComputed;
}


namespace {

    // full round-trip precision; std::to_string would silently truncate branch
    // lengths to six decimals and make the recorded tree not quite the one used
    std::string exact(double x) {

        std::ostringstream os;
        os << std::setprecision(17) << x;
        return os.str();
    }

    const char* kindName(MappedEvent::Kind k) {

        switch (k)
            {
            case MappedEvent::Substitution: return "substitution";
            case MappedEvent::Insertion:    return "insertion";
            case MappedEvent::Deletion:     return "deletion";
            }
        return "unknown";
    }
}

void TKF91StochasticMapping::buildNewick(int i, std::string& s) const {

    if (poIsLeaf[i])
        {
        s += poNode[i]->getName();
        }
    else
        {
        s += "(";
        buildNewick(poLeft[i], s);
        s += ",";
        buildNewick(poRight[i], s);
        s += ")";
        }
    if (poParent[i] >= 0)
        s += ":" + exact(poBranchLength[i]);
}

/* The tree as an unrooted Newick string. The tree is rooted at a tip (see
   Tree.hpp). That tip is written first, with the length of the branch that
   joins it to the rest of the tree, followed by the descendants of the
   node at the other end of that branch: (root:v,X,Y); */
std::string TKF91StochasticMapping::newickString(void) const {

    std::string s;
    if (numNodes == 0)
        return s;
    const int root = (int)numNodes - 1;      // post-order puts the root last
    const int d = poLeft[root];
    if (d < 0)
        return "(" + std::string(poNode[root]->getName()) + ");";
    s = "(" + std::string(poNode[root]->getName()) + ":" + exact(poBranchLength[d]);
    if (poIsLeaf[d])
        s += "," + std::string(poNode[d]->getName()) + ":" + exact(0.0);
    else
        {
        s += ",";
        buildNewick(poLeft[d], s);
        s += ",";
        buildNewick(poRight[d], s);
        }
    s += ");";
    return s;
}

nlohmann::json TKF91StochasticMapping::historyToJson(const MappedHistory& hist, int cognateIndex, long generation) const {

    using nlohmann::json;
    json j;

    j["format"]     = "tkf91-stochastic-map";
    // 2: records carry substitution events
    // 3: as 2, with the rate category of each lineage (written when the
    //    substitution rates are gamma distributed)
    j["version"]    = (numCategories > 1) ? 3 : 2;
    j["cognate"]    = cognateIndex;
    j["generation"] = generation;

    {
        json t;
        t["numNodes"] = (uint64_t)numNodes;
        t["numTaxa"]  = (uint64_t)numTaxa;

        json parent = json::array(), left = json::array(), right = json::array();
        json isLeaf = json::array(), brlen = json::array();
        json leafRow = json::array(), names = json::array();
        for (size_t i=0; i<numNodes; i++)
            {
            parent.push_back(poParent[i]);
            left.push_back(poLeft[i]);
            right.push_back(poRight[i]);
            isLeaf.push_back(poIsLeaf[i] ? 1 : 0);
            brlen.push_back(poBranchLength[i]);
            leafRow.push_back(poSeqRow[i]);                 // alignment row of a tip (the root tip included), -1 for interior
            names.push_back(poSeqRow[i] >= 0 ? std::string(poNode[i]->getName()) : std::string());
            }
        t["parent"]       = parent;
        t["left"]         = left;
        t["right"]        = right;
        t["isLeaf"]       = isLeaf;
        t["branchLength"] = brlen;
        t["leafRow"]      = leafRow;
        t["taxonName"]    = names;
        t["newick"]       = newickString();                 // convenience for other tools
        j["tree"] = t;
    }

    // ---- the parameter values the draw was conditioned on ----
    {
        json p;
        p["insertionRate"] = insertionRate;
        p["deletionRate"]  = deletionRate;
        p["equilibriumFrequencies"] = equilibriumFrequencies;
        if (numCategories > 1)
            {
            p["gammaShape"] = tiProbs->getGammaShape()->getShape();
            p["categoryRates"] = tiProbs->getGammaShape()->getRates();
            }
        if (rateMatrix.empty() == false)
            {
            json Q = json::array();
            for (size_t i=0; i<numStates; i++)
                {
                json row = json::array();
                for (size_t k=0; k<numStates; k++)
                    row.push_back(rateMatrix[i * numStates + k]);
                Q.push_back(row);
                }
            p["rateMatrix"] = Q;                            // as used: average rate 1
            }
        j["parameters"] = p;
    }

    j["alignment"] = { {"numColumns", (uint64_t)numSegments}, {"numStates", (uint64_t)numStates} };

    {
        json lins = json::array();
        for (size_t k=0; k<hist.lineages.size(); k++)
            {
            const MappedLineage& L = hist.lineages[k];
            json e;
            e["index"]  = (uint64_t)k;
            e["column"] = L.column;
            e["silent"] = (L.column < 0);
            if (numCategories > 1)
                e["rateCategory"] = L.rateCategory;

            json pres = json::array();
            for (size_t i=0; i<L.presence.size(); i++)
                pres.push_back(L.presence[i] ? 1 : 0);      // vector<char> -> 0/1, not a string
            e["presence"]  = pres;
            e["nodeState"] = L.nodeState;                   // -1 where the lineage is absent
            lins.push_back(e);
            }
        j["lineages"] = lins;
        j["numSilentLineages"] = (uint64_t)hist.numSilentLineages;
    }

    {
        json evs = json::array();
        for (size_t b=0; b<hist.events.size(); b++)
            {
            for (size_t m=0; m<hist.events[b].size(); m++)
                {
                const MappedEvent& e = hist.events[b][m];
                json o;
                o["branch"]  = (uint64_t)b;
                o["kind"]    = kindName(e.kind);
                o["time"]    = e.time;
                o["lineage"] = e.lineage;
                if (e.fromState >= 0)
                    o["from"] = e.fromState;
                if (e.toState >= 0)
                    o["to"] = e.toState;
                evs.push_back(o);
                }
            }
        j["events"] = evs;
    }

    return j;
}

void TKF91StochasticMapping::appendHistoryToJsonFile(const MappedHistory& hist, const std::string& path, int cognateIndex, long generation) {

    const std::string text = historyToJson(hist, cognateIndex, generation).dump();

    std::error_code ec;
    const bool exists = std::filesystem::exists(path, ec) && std::filesystem::file_size(path, ec) > 0;

    if (exists == false)
        {
        std::ofstream out(path, std::ios::binary | std::ios::trunc);
        if (out.is_open() == false)
            Msg::error("Could not create stochastic-mapping file " + path);
        out << "[\n" << text << "\n]\n";
        if (out.good() == false)
            Msg::error("Failed writing stochastic-mapping file " + path);
        return;
        }

    // locate the closing bracket, which our own writes put within the last few bytes
    std::ifstream in(path, std::ios::binary);
    if (in.is_open() == false)
        Msg::error("Could not open stochastic-mapping file " + path);
    in.seekg(0, std::ios::end);
    const std::streamoff size = in.tellg();
    const std::streamoff window = (size < 64) ? size : 64;

    std::string tail((size_t)window, '\0');
    in.seekg(size - window);
    in.read(&tail[0], window);
    in.close();

    const size_t rel = tail.find_last_of(']');
    if (rel == std::string::npos)
        Msg::error("File " + path + " does not end in a JSON array; refusing to append");
    const std::streamoff cut = (size - window) + (std::streamoff)rel;

    std::filesystem::resize_file(path, (std::uintmax_t)cut, ec);
    if (ec)
        Msg::error("Could not truncate stochastic-mapping file " + path + ": " + ec.message());

    std::ofstream out(path, std::ios::binary | std::ios::app);
    if (out.is_open() == false)
        Msg::error("Could not reopen stochastic-mapping file " + path);
    out << ",\n" << text << "\n]\n";
    if (out.good() == false)
        Msg::error("Failed appending to stochastic-mapping file " + path);
}
