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
    HistoryMapper(rateMatrix, mt, rng, tpc) {
}

TKF91StochasticMapping::~TKF91StochasticMapping(void) {
}

int TKF91StochasticMapping::getCognateIndex(void) {

    return (int)myAlignment->getCognateIndex();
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


// ---------------------------------------- layer 2: the states of one lineage

void TKF91StochasticMapping::drawLineageStates(const TKF91Event& ev, MappedLineage& lin) {

    const size_t n = numStates;
    const uint64_t A = ev.aliveMask;
    const int r = ev.birthNode;

    lin.column = ev.column;
    lin.presence.assign(numNodes, 0);
    lin.nodeState.assign(numNodes, -1);
    lin.nodeLink.assign(numNodes, -1);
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
}


// ------------------------------------------------ layer 3: links on a branch

/* The insertions and deletions on a branch are drawn from the linear
   birth-death process of the model, given what the events of the chain say
   about the two ends of the branch. The functions here use beta of Thorne
   et al. (1991),

       beta(x) = (1 - e^{(lambda-mu) x}) / (mu - lambda e^{(lambda-mu) x}),

   with d beta / dx = (1 - lambda beta)(1 - mu beta). */
namespace {

    const double farAway = 1.0e300;     // a time no branch can reach

    double betaAt(double lambda, double mu, double x) {

        if (!(x > 0.0))
            return 0.0;
        return TKF91::branchFactors(lambda, mu, x).beta;
    }

    /* The time x at which beta(x) = b: e^{(lambda-mu) x} = (1 - mu b) / (1 - lambda b). */
    double timeOfBeta(double lambda, double mu, double b) {

        if (!(b > 0.0))
            return 0.0;
        const double z = (mu - lambda) * b / (1.0 - lambda * b);
        if (!(z < 1.0))
            return farAway;
        return -std::log1p(-z) / (mu - lambda);
    }

    double waitingTime(RandomVariable* rng, double rate) {

        return -std::log(1.0 - rng->uniformRv()) / rate;
    }

    /* The time at which a link is deleted, given that nothing of its family
       is left a time tau after its insertion.

       A link that is deleted at time d has no family left at tau if each of
       its children, born at rate lambda while it lives, leaves nothing. A
       child born at time s leaves nothing with probability mu beta(tau - s),
       and

           exp( - lambda int_0^d ( 1 - mu beta(tau - s) ) ds )
               = ( mu - lambda e^{(lambda-mu)(tau-d)} ) / ( mu - lambda e^{(lambda-mu) tau} ),

       so the density of d is in proportion to
       mu e^{-mu d} - lambda e^{(lambda-mu) tau} e^{-lambda d}, and its
       integral to (1 - e^{-mu d}) - e^{(lambda-mu) tau} (1 - e^{-lambda d}).
       The integral is inverted by bisection. */
    double deathOfExtinctFounder(double lambda, double mu, double tau, RandomVariable* rng) {

        const double c = std::exp((lambda - mu) * tau);
        const double total  = -std::expm1(-mu * tau) + c * std::expm1(-lambda * tau);
        const double target = rng->uniformRv() * total;

        double lo = 0.0, hi = tau;
        for (int i=0; i<64; i++)
            {
            const double mid = 0.5 * (lo + hi);
            const double f = -std::expm1(-mu * mid) + c * std::expm1(-lambda * mid);
            if (f < target)
                lo = mid;
            else
                hi = mid;
            }
        return 0.5 * (lo + hi);
    }

    /* The time that remains when a link is deleted, given that it is deleted
       and that links of its family are left a time tau after it starts.

       Let y be the time that remains when the link is deleted. The children
       that leave links are born while the link lives, at remaining times
       between y and tau, and the probability that they leave m > 0 links in
       all is

           (1 - lambda beta(tau)) / (1 - lambda beta(y))
               (lambda beta(tau))^{m-1} lambda ( beta(tau) - beta(y) ).

       With the density mu e^{-mu (tau - y)} of the deletion, the density of
       y is in proportion, for every m, to

           e^{mu y} ( beta(tau) - beta(y) ) / ( 1 - lambda beta(y) )
               = ( e^{mu y} (mu beta(tau) - 1) + e^{lambda y} (1 - lambda beta(tau)) ) / (mu - lambda).

       Its integral is inverted by bisection. On a short branch the two terms
       nearly cancel, and the density is tau - y to first order, which is
       used there. */
    double remainingAtDeathOfFounder(double lambda, double mu, double tau, RandomVariable* rng) {

        const double u = rng->uniformRv();

        const double b  = betaAt(lambda, mu, tau);
        const double c1 = (mu * b - 1.0) / mu;
        const double c2 = (1.0 - lambda * b) / lambda;
        const double total = c1 * std::expm1(mu * tau) + c2 * std::expm1(lambda * tau);

        if (mu * tau < 1.0e-4 || !(total > 0.0) || TKF91::isNotFinite(total))
            return tau * (1.0 - std::sqrt(1.0 - u));

        const double target = u * total;
        double lo = 0.0, hi = tau;
        for (int i=0; i<64; i++)
            {
            const double mid = 0.5 * (lo + hi);
            const double f = c1 * std::expm1(mu * mid) + c2 * std::expm1(lambda * mid);
            if (f < target)
                lo = mid;
            else
                hi = mid;
            }
        return 0.5 * (lo + hi);
    }

    /* The links of the family of one link on a branch, given whether the link
       is at the lower end and how many other links of its family are.

       Time is counted here as the time that remains to the lower end. Let
       the link start with tau remaining and be deleted with y remaining
       (y = 0 if it is not deleted). While it lives, a child is inserted to
       its right at rate lambda. A child inserted with x remaining leaves j
       links at the lower end (itself included, if it is there) with
       probability

           mu beta(x)                                                      for j = 0,
           (1 - mu beta(x)) (1 - lambda beta(x)) (lambda beta(x))^{j-1}    for j > 0.

       The children that leave nothing are therefore a Poisson process of
       rate lambda mu beta(x), and do not depend on the others. They are
       drawn by keeping a child of the process of rate lambda with
       probability mu beta(x).

       The children that leave links: the probability that the children born
       between remaining times y and t leave k links in all is, with
       b = beta(t) and c = beta(y),

           V(0) = (1 - lambda b) / (1 - lambda c),
           V(k) = V(0) (lambda b)^{k-1} lambda (b - c)                     for k > 0.

       From this, the first child that leaves links is born at a remaining
       time x for which beta(x) has the distribution function
       b'^{k-1} (b' - c), scaled to 1 at b, between c and b; it leaves all k
       links with probability b' / (k b' - (k-1) c) and each number from 1 to
       k-1 with equal probability. The rest of the links come from the
       children born after it, between y and x, in the same way. (For a link
       that is not deleted, c = 0: beta(x) is the largest of k uniform
       numbers on (0, b), and the number of links of the child is uniform on
       1, ..., k.)

       A child that leaves j > 0 links is itself at the lower end with
       probability H / (H + N) of the time x, and then has j - 1 other links;
       otherwise it is deleted and has j. Its family is drawn in the same
       way.

       A child is inserted directly to the right of its parent, so the links
       of a child born later come before those of a child born earlier.

       links holds the links of the branch, and the new ones are added at its
       end. survivors holds the links at the lower end, from left to right,
       and those of this family are added at its end. */
    void extendFamily(double lambda, double mu, double branchLength, int founder, bool founderSurvives, size_t m,
                      RandomVariable* rng, std::vector<MappedBranchLink>& links, std::vector<int>& survivors) {

        const double start = links[(size_t)founder].birth;
        const double tau = branchLength - start;

        // the time that remains when the founder is deleted
        double y = 0.0;
        if (founderSurvives == false)
            {
            y = (m == 0) ? tau - deathOfExtinctFounder(lambda, mu, tau, rng) : remainingAtDeathOfFounder(lambda, mu, tau, rng);
            y = std::min(std::max(y, 0.0), tau);
            links[(size_t)founder].death = branchLength - y;
            }

        // the children that leave links: the remaining time at their birth and the number of links
        std::vector<std::pair<double,size_t>> blocks;
        const double bLow = betaAt(lambda, mu, y);
        double upper = tau;
        size_t k = m;
        while (k > 0)
            {
            const double bHigh = betaAt(lambda, mu, upper);
            const double u = rng->uniformRv();

            double b = bHigh;
            if (!(bLow > 0.0))
                b = bHigh * std::pow(u, 1.0 / (double)k);
            else if (k == 1)
                b = bLow + u * (bHigh - bLow);
            else
                {
                // r^{k-1} (r - c) = u (1 - c) for r = b / bHigh between c = bLow / bHigh and 1
                const double c = bLow / bHigh;
                const double target = u * (1.0 - c);
                double lo = c, hi = 1.0;
                for (int i=0; i<64; i++)
                    {
                    const double mid = 0.5 * (lo + hi);
                    if (std::pow(mid, (double)(k - 1)) * (mid - c) < target)
                        lo = mid;
                    else
                        hi = mid;
                    }
                b = bHigh * 0.5 * (lo + hi);
                }

            const double x = std::min(std::max(timeOfBeta(lambda, mu, b), y), upper);

            size_t j = k;
            if (k > 1 && !(rng->uniformRv() * ((double)k * b - (double)(k - 1) * bLow) < b))
                j = 1 + std::min((size_t)(rng->uniformRv() * (double)(k - 1)), k - 2);

            blocks.push_back(std::make_pair(x, j));
            k -= j;
            upper = x;
            }

        // the children that leave nothing
        const double end = branchLength - y;
        double time = start;
        for (;;)
            {
            time += waitingTime(rng, lambda);
            if (time >= end)
                break;
            if (rng->uniformRv() < TKF91::branchFactors(lambda, mu, branchLength - time).extinction)
                {
                MappedBranchLink child;
                child.parent = founder;
                child.birth  = time;
                child.death  = -1.0;
                links.push_back(child);

                std::vector<int> none;
                extendFamily(lambda, mu, branchLength, (int)links.size() - 1, false, 0, rng, links, none);
                }
            }

        // the children that leave links, the last one born first
        for (size_t i=blocks.size(); i-- > 0; )
            {
            const double x = blocks[i].first;
            const size_t j = blocks[i].second;

            MappedBranchLink child;
            child.parent = founder;
            child.birth  = branchLength - x;
            child.death  = -1.0;
            links.push_back(child);
            const int position = (int)links.size() - 1;

            const TKF91::BranchFactors f = TKF91::branchFactors(lambda, mu, x);
            if (rng->uniformRv() * (f.homologous + f.nonHomologous) < f.homologous)
                {
                survivors.push_back(position);
                extendFamily(lambda, mu, branchLength, position, true, j - 1, rng, links, survivors);
                }
            else
                extendFamily(lambda, mu, branchLength, position, false, j, rng, links, survivors);
            }
    }
}

/* Draw the links of one family on a branch: a link at the upper end of the
   branch (the founder) and the links inserted on the branch, directly or
   through other inserted links, to its right. founderSurvives says whether
   the founder is at the lower end (the link that cannot be deleted always
   is), and numOthers is the number of other links of the family there.
   Requires 0 < lambda < mu.

   On return links has the links of the family, the founder first, and
   survivors the links at the lower end other than the founder, from left to
   right, as positions in links. The times are exact draws from the
   birth-death process given the two numbers (see extendFamily above). */
void TKF91StochasticMapping::sampleFamily(double lambda, double mu, double branchLength, bool founderSurvives, size_t numOthers,
                                          RandomVariable* rng, std::vector<MappedBranchLink>& links, std::vector<int>& survivors) {

    links.clear();
    survivors.clear();

    MappedBranchLink founder;
    founder.parent = -1;
    founder.birth  = 0.0;
    founder.death  = -1.0;
    links.push_back(founder);

    extendFamily(lambda, mu, branchLength, 0, founderSurvives, numOthers, rng, links, survivors);
}

/* The links and the events of the branch above node v. The branch above the
   parent of v must have been done, so that the links at the upper end are
   known. */
void TKF91StochasticMapping::realizeBranch(size_t v, const std::vector<const TKF91Event*>& drawn, MappedHistory& hist) {

    if (poParent[v] < 0)
        return;
    const size_t u = (size_t)poParent[v];
    const size_t n = numStates;
    const double L = poBranchLength[v];
    std::vector<MappedEvent>& events = hist.events[v];

    // The families. The lineages are in the order of the sequence at every
    // node, so the lineages born on this branch after a lineage that is at
    // the upper end, and before the next such lineage, are its family. The
    // first family is that of the link that cannot be deleted.
    families.clear();
    families.push_back(Family{-1, true, std::vector<int>()});
    for (size_t k=0; k<drawn.size(); k++)
        {
        const uint64_t A = drawn[k]->aliveMask;
        if ((A >> u) & 1)
            families.push_back(Family{(int)k, ((A >> v) & 1) != 0, std::vector<int>()});
        else if ((A >> v) & 1)
            {
            if (families.back().atLowerEnd == false)
                Msg::error("The events of a history are not in the order of the sequences in TKF91 stochastic mapping");
            families.back().born.push_back((int)k);
            }
        }

    for (size_t f=0; f<families.size(); f++)
        {
        const Family& fam = families[f];

        // is the founder at the lower end, and how many other links of its family are?
        bool survives = true;
        size_t m = fam.born.size();
        int a = -1, g = -1;
        double pag = 0.0;
        if (fam.lineage >= 0)
            {
            const MappedLineage& lin = hist.lineages[(size_t)fam.lineage];
            a = lin.nodeState[u];
            if (fam.atLowerEnd == false)
                survives = false;
            else
                {
                // the two terms of the factor of the branch: the link itself (H),
                // or a link of its family in its place (N)
                g = lin.nodeState[v];
                const double* const tp = tiMatrixAt((size_t)lin.rateCategory, v);
                pag = tp[(size_t)a*n + (size_t)g];
                const double hTerm = homologousProbability[v] * pag;
                const double nTerm = nonHomologousProbability[v] * equilibriumFrequencies[(size_t)g];
                survives = (uniform01() * (hTerm + nTerm) < hTerm);
                if (survives == false)
                    m++;
                }
            }

        sampleFamily(insertionRate, deletionRate, L, survives, m, randomVariable, branchLinks, survivors);
        if (survivors.size() != m)
            Msg::error("A family of links does not have the size it was given in TKF91 stochastic mapping");

        // the number of each link, and the lineage of each link that is at the lower end
        linkOf.assign(branchLinks.size(), -1);
        lineageOf.assign(branchLinks.size(), -1);
        linkOf[0] = (fam.lineage >= 0) ? hist.lineages[(size_t)fam.lineage].nodeLink[u] : -1;
        for (size_t i=1; i<branchLinks.size(); i++)
            linkOf[i] = (int)hist.numLinks++;

        size_t next = 0;
        if (fam.lineage >= 0 && fam.atLowerEnd == true)
            {
            if (survives == true)
                hist.lineages[(size_t)fam.lineage].nodeLink[v] = linkOf[0];
            else
                {
                lineageOf[(size_t)survivors[0]] = fam.lineage;
                next = 1;
                }
            }
        for (size_t i=0; i<fam.born.size(); i++)
            lineageOf[(size_t)survivors[next + i]] = fam.born[i];
        for (size_t i=0; i<survivors.size(); i++)
            hist.lineages[(size_t)lineageOf[(size_t)survivors[i]]].nodeLink[v] = linkOf[(size_t)survivors[i]];

        // the founder
        if (fam.lineage >= 0)
            {
            lineageRate = tiProbs->getCategoryRate((size_t)hist.lineages[(size_t)fam.lineage].rateCategory);
            if (survives == true)
                {
                drawEndpointConditionedSubstitutions(L, a, g, pag, fam.lineage, substitutionWork);
                emitSubstitutions(events, substitutionWork, 0.0, linkOf[0]);
                }
            else
                {
                const double tDeath = branchLinks[0].death;
                const int died = drawFreeEndSubstitutions(tDeath, a, fam.lineage, substitutionWork);
                emitSubstitutions(events, substitutionWork, 0.0, linkOf[0]);
                MappedEvent d;
                d.kind      = MappedEvent::Deletion;
                d.time      = tDeath;
                d.lineage   = fam.lineage;
                d.fromState = died;
                d.toState   = -1;
                d.link      = linkOf[0];
                events.push_back(d);
                }
            }

        // the links inserted on the branch
        for (size_t i=1; i<branchLinks.size(); i++)
            {
            const MappedBranchLink& bl = branchLinks[i];

            MappedEvent b;
            b.kind      = MappedEvent::Insertion;
            b.time      = bl.birth;
            b.lineage   = lineageOf[i];
            b.fromState = -1;
            b.link      = linkOf[i];
            b.leftLink  = linkOf[(size_t)bl.parent];

            if (bl.death < 0.0)
                {
                // at the lower end: its state there is known, so the path ends in it
                if (lineageOf[i] < 0)
                    Msg::error("A link at the lower end of a branch has no lineage in TKF91 stochastic mapping");
                const MappedLineage& lin = hist.lineages[(size_t)lineageOf[i]];
                lineageRate = tiProbs->getCategoryRate((size_t)lin.rateCategory);
                b.toState = drawFreshLinkSubstitutions(L - bl.birth, lin.nodeState[v], lineageOf[i], substitutionWork);
                events.push_back(b);
                emitSubstitutions(events, substitutionWork, bl.birth, linkOf[i]);
                }
            else
                {
                // inserted and deleted on the branch: nothing is known about it
                size_t cat = 0;
                if (numCategories > 1)
                    cat = std::min((size_t)(uniform01() * (double)numCategories), numCategories - 1);
                lineageRate = tiProbs->getCategoryRate(cat);
                b.toState = drawFromEquilibrium();
                events.push_back(b);
                const int died = drawFreeEndSubstitutions(bl.death - bl.birth, b.toState, -1, substitutionWork);
                emitSubstitutions(events, substitutionWork, bl.birth, linkOf[i]);
                MappedEvent d;
                d.kind      = MappedEvent::Deletion;
                d.time      = bl.death;
                d.lineage   = -1;
                d.fromState = died;
                d.toState   = -1;
                d.link      = linkOf[i];
                events.push_back(d);
                hist.numHiddenLinks++;
                }
            }
        }

    std::stable_sort(events.begin(), events.end(), [](const MappedEvent& x, const MappedEvent& y){ return x.time < y.time; });

    checkBranch(v, hist);
}

/* Go through the events of the branch above node v, starting from the
   sequence at its upper end. The result must be the sequence at the lower
   end, link for link and state for state. */
void TKF91StochasticMapping::checkBranch(size_t v, const MappedHistory& hist) {

    const size_t u = (size_t)poParent[v];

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

    for (const MappedEvent& e : hist.events[v])
        {
        const int wanted = (e.kind == MappedEvent::Insertion) ? e.leftLink : e.link;
        size_t at = replayLinks.size();
        for (size_t i=0; i<replayLinks.size(); i++)
            {
            if (replayLinks[i] == wanted)
                {
                at = i;
                break;
                }
            }
        if (e.kind == MappedEvent::Insertion)
            {
            if (at == replayLinks.size() && e.leftLink >= 0)
                Msg::error("A link is inserted after a link that is not present in TKF91 stochastic mapping");
            const std::ptrdiff_t where = (e.leftLink < 0) ? 0 : (std::ptrdiff_t)at + 1;
            replayLinks.insert(replayLinks.begin() + where, e.link);
            replayStates.insert(replayStates.begin() + where, e.toState);
            continue;
            }
        if (at == replayLinks.size() || replayStates[at] != e.fromState)
            Msg::error("An event does not start from the state of its link in TKF91 stochastic mapping");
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
        if (lin.presence[v] == 0)
            continue;
        if (at >= replayLinks.size() || replayLinks[at] != lin.nodeLink[v] || replayStates[at] != lin.nodeState[v])
            {
            same = false;
            break;
            }
        at++;
        }
    if (same == false || at != replayLinks.size())
        Msg::error("The events of a branch do not give the sequence at its lower end in TKF91 stochastic mapping");
}


// ------------------------------------------------------------------ entry point

MappedHistory TKF91StochasticMapping::sampleHistory(void) {

    // the present tree and alignment of the word; then the tree coordinates,
    // factors, columns and silent events
    readTreeAndAlignment();
    buildChain();
    cacheRateMatrix(numStates, equilibriumFrequencies);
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

    for (size_t k=0; k<drawn.size(); k++)
        {
        drawLineageStates(*drawn[k], hist.lineages[k]);
        if (drawn[k]->column < 0)
            hist.numSilentLineages++;
        }

    if (numNodes > 0)
        {
        // the links at the root, then the branches, an upper branch before
        // the branches below it (post-order puts the root last)
        const size_t root = numNodes - 1;
        for (MappedLineage& lin : hist.lineages)
            {
            if (lin.presence[root])
                lin.nodeLink[root] = (int)hist.numLinks++;
            }
        for (size_t v=root; v-- > 0; )
            realizeBranch(v, drawn, hist);
        }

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
        *report = "validateExpectations() is not implemented. The tests \"families\", \"histories\" and \"paths\" (Tests/tests.cpp) check the mapper.";
    // negative means "not computed": a relative discrepancy is non-negative, and a
    // NaN sentinel would be undefined behaviour under -ffinite-math-only
    return notComputed;
}

/* The tree, the alignment and the parameters of the history, for the
   record that HistoryMapper writes. */
void TKF91StochasticMapping::describeTree(MappedTree& t) const {

    t.numNodes      = numNodes;
    t.numTaxa       = numTaxa;
    t.numStates     = numStates;
    t.numSegments   = numSegments;
    t.numCategories = numCategories;
    t.parent        = poParent;
    t.left          = poLeft;
    t.right         = poRight;
    t.isLeaf        = poIsLeaf;
    t.branchLength  = poBranchLength;
    t.seqRow        = poSeqRow;
    t.names.assign(numNodes, std::string());
    for (size_t i=0; i<numNodes; i++)
        {
        if (poSeqRow[i] >= 0 || poIsLeaf[i])
            t.names[i] = poNode[i]->getName();
        }
    t.insertionRate = insertionRate;
    t.deletionRate  = deletionRate;
    t.equilibriumFrequencies = equilibriumFrequencies;
}
