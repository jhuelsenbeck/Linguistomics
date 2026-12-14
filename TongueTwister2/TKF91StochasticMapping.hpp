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


/* A link is one residue from its insertion to its deletion. Below a node it
   goes on in both branches, and it can be deleted in each. The links of a
   history are numbered from 0.

   A lineage is one event of the chain: a column of the alignment, or a set
   of residues that reaches no tip, with the nodes at which it has a
   residue. At a node a lineage is one link. It is the same link at both
   ends of a branch if the link lasts through the branch. If the link is
   deleted on the branch and a link of its family is at the lower end in
   its place, the lineage is two links on that branch. A link that is
   inserted and deleted on the same branch is at no node and belongs to no
   lineage. */
struct MappedEvent {

    enum Kind { Substitution, Insertion, Deletion };

    Kind        kind;
    double      time;                   // 0 = parent end, branchLength = child end
    int         lineage;                // index into MappedHistory::lineages, -1 for a link that is at no node
    int         fromState;              // substitution / deletion, else -1
    int         toState;                // substitution / insertion, else -1
    int         link = -1;              // the link that is inserted, is deleted or changes its state
    int         leftLink = -1;          // insertion only: the link directly to its left at that time, -1 if it is the first
};

struct MappedLineage {

    int                 column;         // alignment column, or -1 if silent
    int                 rateCategory;   // rate category of the lineage (0 when there is no rate variation)
    std::vector<char>   presence;       // presence[nodePostOrderIndex] = 0/1
    std::vector<int>    nodeState;      // state at each alive node, -1 elsewhere
    std::vector<int>    nodeLink;       // the link at each alive node, -1 elsewhere
};

struct MappedHistory {

    std::vector<MappedLineage>            lineages; // in the order of the sequence at every node
    std::vector<std::vector<MappedEvent>> events;   // events[branchPostOrderIndex], in the order of time
    size_t                                numSilentLineages = 0;
    size_t                                numLinks = 0;         // links are numbered 0 .. numLinks-1
    size_t                                numHiddenLinks = 0;   // links inserted and deleted on the same branch
};

/* A link on one branch, as sampleFamily draws it. */
struct MappedBranchLink {

    int         parent;                 // the link to whose right it is inserted (a position in the same vector), -1 for the founder
    double      birth;                  // time of the insertion, 0 for the founder
    double      death;                  // time of the deletion, -1 if the link is at the lower end
};


/* Draws one history of a word (insertions, deletions and substitutions on
   the branches of the tree) given its alignment. The Markov chain it draws
   from (tree coordinates, factors, events) is in TKF91Chain, which this
   class shares with the likelihood calculator.

   A history is drawn from its distribution given the alignment, the tree
   and the parameters, in three steps.

     1. The events of the chain (sampleEventSequence), and for each the
        rate category and the states at its nodes (drawLineageStates).
     2. Insertions and deletions (realizeBranch). On a branch, every link
        at the upper end founds a family: the link and the links inserted,
        directly or through other inserted links, to its right. The events
        of the chain say whether the founder is at the lower end and how
        many links of its family are there. Given that, the times of the
        insertions and deletions are drawn from the linear birth-death
        process of the model (sampleFamily), the links that leave nothing
        at the lower end included.
     3. Substitutions. A link that is at both ends of a branch gets a path
        between its two states (sampleEndpointConditionedPath). A link that
        is deleted on the branch gets a path forward from its state; a link
        that is inserted on the branch and is at the lower end gets a path
        that ends in its state there; a link that is inserted and deleted
        on the branch starts from the stationary frequencies. */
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

                                        // the links of one family on a branch: a link at the upper end and the links
                                        // inserted to its right, given which of them are at the lower end
        static void                     sampleFamily(double lambda, double mu, double branchLength, bool founderSurvives, size_t numOthers,
                                                     RandomVariable* rng, std::vector<MappedBranchLink>& links, std::vector<int>& survivors);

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

                                        // layer 2: the rate category of a lineage and its states at its nodes
        void                            drawLineageStates(const TKF91Event& ev, MappedLineage& lin);
                                        // layer 3: the links and the timed events of the branch above a node
        void                            realizeBranch(size_t v, const std::vector<const TKF91Event*>& drawn, MappedHistory& hist);
        void                            checkBranch(size_t v, const MappedHistory& hist);

        int                             simulateForward(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out);
        void                            emitSubstitutions(std::vector<MappedEvent>& branchEvents, const std::vector<MappedEvent>& subs, double offset, int link) const;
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
        struct Family {

            int                 lineage;        // the lineage of the founder, -1 for the link that cannot be deleted
            bool                atLowerEnd;     // is that lineage present at the lower end of the branch?
            std::vector<int>    born;           // the lineages born on the branch after the founder
        };
        std::vector<Family>             families;
        std::vector<MappedBranchLink>   branchLinks;
        std::vector<int>                survivors;
        std::vector<int>                linkOf;            // the link of each entry of branchLinks
        std::vector<int>                lineageOf;         // and its lineage, -1 if it is not at the lower end
        std::vector<int>                replayLinks;       // checkBranch: the sequence as the events change it
        std::vector<int>                replayStates;
        std::vector<MappedEvent>        substitutionWork;
        std::vector<MappedEvent>        reversalWork;
        std::vector<double>             pathWork;          // sampleEndpointConditionedPath: the vectors R^k e_g
        std::vector<double>             pathTerms;         // and the terms of the sum over the number of jumps
};

#endif
