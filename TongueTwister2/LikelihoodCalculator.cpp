#include <cmath>
#include <cstdint>
#include "LikelihoodCalculator.hpp"
#include "Msg.hpp"


LikelihoodCalculator::LikelihoodCalculator(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f) :
    TKF91Chain(tpc, a, t, r, f, "the TKF91 calculator") {
}

LikelihoodCalculator::~LikelihoodCalculator(void) {
}

void LikelihoodCalculator::applyEvents(const std::vector<TKF91Event>& events, const StateMap& in, StateMap& out) {

    out.clear();

    for (const auto& entry : in)
        {
        const uint64_t state = entry.first;
        const double a = entry.second;

        for (const TKF91Event& e : events)
            {
            // The birth node is the only node in the event whose liveness has to
            // be tested. This is the legality condition r(e) in S.
            if (canHappen(state, e) == false)
                continue;

            out[applyEvent(state, e)] += a * e.weight;
            }
        }
}

void LikelihoodCalculator::silentClosure(StateMap& a) {

    closureCurrent = a;

    double totalMass = 0.0;
    for (const auto& entry : a)
        totalMass += std::fabs(entry.second);

    for (size_t iter=0; iter<maxClosureIterations; iter++)
        {
        applyEvents(silentEvents, closureCurrent, closureNext);
        if (closureNext.empty())
            return;

        double addedMass = 0.0;
        for (const auto& entry : closureNext)
            {
            a[entry.first] += entry.second;
            addedMass += std::fabs(entry.second);
            }

        if (addedMass <= closureTolerance * (totalMass > 0.0 ? totalMass : 1.0))
            return;
        totalMass += addedMass;

        closureCurrent.swap(closureNext);
        }

    Msg::error("Silent-event series failed to converge in the TKF91 calculator");
}

double LikelihoodCalculator::computeLnLikelihood(void) {

    // the present tree and alignment of the word
    readTreeAndAlignment();
    if (numSegments == 0)
        return 0.0;

    // tree coordinates, factors, columns and the silent events
    buildChain();

    // The chain starts with every node live, carrying the immortal link prefactor
    // prod_n (1 - B_n) of Theorem 1.
    alphaCurrent.clear();
    alphaCurrent[fullState()] = 1.0;

    double lnScale = std::log(immortalProbability);

    silentClosure(alphaCurrent);

    for (size_t segment=0; segment<numSegments; segment++)
        {
        buildEventTable(columnEmit[segment], segment, columnEvents);

        applyEvents(columnEvents, alphaCurrent, alphaNext);
        if (alphaNext.empty())
            return impossibleLnLikelihood;

        alphaCurrent.swap(alphaNext);
        silentClosure(alphaCurrent);

        double biggest = 0.0;
        for (const auto& entry : alphaCurrent)
            {
            const double m = std::fabs(entry.second);
            if (m > biggest)
                biggest = m;
            }
        if (TKF91::isPositiveFinite(biggest) == false)
            return impossibleLnLikelihood;

        const double inv = 1.0 / biggest;
        for (auto& entry : alphaCurrent)
            entry.second *= inv;
        lnScale += std::log(biggest);
        }

    // every state is joined to the end state by an edge of probability one
    double total = 0.0;
    for (const auto& entry : alphaCurrent)
        total += entry.second;

    if (TKF91::isPositiveFinite(total) == false)
        return impossibleLnLikelihood;

    return lnScale + std::log(total);
}
