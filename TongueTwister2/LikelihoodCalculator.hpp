#ifndef LikelihoodCalculator_hpp
#define LikelihoodCalculator_hpp

#include <cstddef>
#include <cstdint>
#include <vector>
#include "MathCache.hpp"
#include "Threads.hpp"
#include "TKF91Chain.hpp"


/* The likelihood of the alignment of one word under the TKF91 model: the
   sum over the paths of the Markov chain of Lunter et al. (2003),
   Appendix C. The chain itself (tree coordinates, factors, events) is in
   TKF91Chain, which this class shares with the stochastic mapper. */
class LikelihoodCalculator : public LikelihoodTask, public TKF91Chain {

    public:
                                        // finite stand-in for -infinity, which is undefined behavior
                                        // under -ffast-math; small enough to sum over every cognate
        static constexpr double         impossibleLnLikelihood = -1.0e100;

                                        LikelihoodCalculator(void) = delete;
                                        LikelihoodCalculator(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f);
                                        LikelihoodCalculator(const LikelihoodCalculator&) = delete;
        LikelihoodCalculator&           operator = (const LikelihoodCalculator&) = delete;
                                       ~LikelihoodCalculator(void);

    protected:
        double                          computeLnLikelihood(void) override;

    private:
        void                            applyEvents(const std::vector<TKF91Event>& events, const StateMap& in, StateMap& out);
        void                            silentClosure(StateMap& a);

                                        // silent-event geometric series control
        static constexpr size_t         maxClosureIterations = 1000;

                                        // scratch, reused across calls
        std::vector<TKF91Event>         columnEvents;
        StateMap                        alphaCurrent;
        StateMap                        alphaNext;
        StateMap                        closureCurrent;
        StateMap                        closureNext;
};

#endif
