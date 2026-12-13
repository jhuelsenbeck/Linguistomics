#ifndef TKF91StochasticMapping_hpp
#define TKF91StochasticMapping_hpp

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#include "json.hpp"
#include "Threads.hpp"
#include "TKF91Chain.hpp"
#include "UserSettings.hpp"
class RandomVariable;
class RateMatrix;


struct MappedEvent {

    enum Kind { Substitution, Insertion, Deletion };

    Kind        kind;
    double      time;                   // 0 = parent end, branchLength = child end
    int         lineage;                // index into MappedHistory::lineages
    int         fromState;              // substitution only, else -1
    int         toState;                // substitution / insertion, else -1
};

struct MappedLineage {

    int                 column;         // alignment column, or -1 if silent
    int                 rateCategory;   // rate category of the lineage (0 when there is no rate variation)
    std::vector<char>   presence;       // presence[nodePostOrderIndex] = 0/1
    std::vector<int>    nodeState;      // state at each alive node, -1 elsewhere
};

struct MappedHistory {

    std::vector<MappedLineage>            lineages;
    std::vector<std::vector<MappedEvent>> events;   // events[branchPostOrderIndex]
    size_t                                numSilentLineages = 0;
};


/* Draws one history of a word (insertions, deletions and substitutions on
   the branches of the tree) given its alignment. The Markov chain it draws
   from (tree coordinates, factors, events) is in TKF91Chain, which this
   class shares with the likelihood calculator. */
class TKF91StochasticMapping : public TKF91Chain {

    public:
                                        TKF91StochasticMapping(void) = delete;
                                        TKF91StochasticMapping(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f, RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng);
                                        TKF91StochasticMapping(const TKF91StochasticMapping&) = delete;
        TKF91StochasticMapping&         operator = (const TKF91StochasticMapping&) = delete;
        virtual                        ~TKF91StochasticMapping(void);

                                        // MAIN ENTRY: draw one full history from the posterior
        MappedHistory                   sampleHistory(void);
        std::vector<MappedHistory>      sampleHistories(size_t n);

        double                          validateExpectations(size_t n, std::string* report);

        void                            appendHistoryToJsonFile(const MappedHistory& hist, const std::string& path, int cognateIndex, long generation);
        nlohmann::json                  historyToJson(const MappedHistory& hist, int cognateIndex, long generation) const;
        std::string                     newickString(void) const;
        int                             getCognateIndex(void);

                                        // the substitutions on a stretch of branch, given the states at both ends
        static bool                     sampleEndpointConditionedPath(const double* q, size_t n, double rate, double segmentLength, int startState, int endState,
                                                                      double endProbability, RandomVariable* rng, int lineage, std::vector<MappedEvent>& out,
                                                                      std::vector<double>& work, std::vector<double>& terms);

    protected:
        virtual void                    drawEndpointConditionedSubstitutions(double segmentLength, int startState, int endState, double endProbability, int lineage, std::vector<MappedEvent>& out);

        int                             drawFreeEndSubstitutions(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out);
        int                             drawFreshLinkSubstitutions(double segmentLength, int endState, int lineage, std::vector<MappedEvent>& out);

    private:
        void                            cacheRateMatrix(void);
        void                            buildF81RateMatrix(void);

                                        // one event table per column (the silent events are in TKF91Chain)
        void                            buildAllEventTables(void);

                                        // layer 1: reachable states, backward cost-to-go, forward draw
        void                            enumerateReachableStates(void);
        void                            computeBackward(void);
        void                            sampleEventSequence(std::vector<const TKF91Event*>& drawn);

                                        // layer 2 + 3: turn one lineage's alive-set into node states,
                                        // H/N/E resolution and timed events
        void                            realizeLineage(const TKF91Event& ev, int lineageIndex, MappedHistory& hist);

        int                             simulateForward(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out);
        void                            emitSubstitutions(std::vector<MappedEvent>& branchEvents, const std::vector<MappedEvent>& subs, double offset) const;
        double                          drawDeathTime(double branchLength);
        void                            requireRateMatrix(void) const;

                                        // rng helpers (default to the injected RandomVariable)
        void                            buildNewick(int i, std::string& s) const;
        double                          uniform01(void);
        double                          exponential(double rate);
        int                             drawFromEquilibrium(void);

        static constexpr double         neverHappens = 1.0e300;   // a waiting time no branch can reach
        static constexpr double         notComputed  = -1.0;      // validateExpectations: not run

        static constexpr size_t         maxClosureIterations = 100000;
        static constexpr size_t         maxRejectionAttempts = 1000000;    // only for a rate matrix that is not time reversible
        static constexpr double         reversibilityTolerance = 1.0e-10;

                                        // injected dependencies
        RateMatrix*                     myRateMatrix;
        SubstitutionModel               modelType;
        RandomVariable*                 randomVariable;

        std::vector<double>             rateMatrix;        // Q, row-major from x to
        double                          lineageRate;       // substitution rate of the lineage being drawn
        std::vector<double>             categoryWork;      // weight of a lineage under each rate category
        bool                            rateMatrixIsReversible;

                                        // one event table per column
        std::vector<std::vector<TKF91Event>> columnEventTables;

                                        // layer 1 working set
        std::vector<uint64_t>           states;
        std::unordered_map<uint64_t,int> stateIndex;
        std::vector<std::vector<double>> backward;         // backward[c][stateIdx], c = 0..numSegments+1

                                        // scratch
        std::vector<MappedEvent>        substitutionWork;
        std::vector<MappedEvent>        reversalWork;
        std::vector<double>             pathWork;          // sampleEndpointConditionedPath: the vectors R^k e_g
        std::vector<double>             pathTerms;         // and the terms of the sum over the number of jumps
};

#endif
