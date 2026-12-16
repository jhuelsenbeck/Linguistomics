#ifndef TKF91StochasticMapping_hpp
#define TKF91StochasticMapping_hpp

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#include "HistoryMapper.hpp"
#include "Threads.hpp"
#include "TKF91Chain.hpp"
class RandomVariable;
class RateMatrix;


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
class TKF91StochasticMapping : public TKF91Chain, public HistoryMapper {

    public:
                                        TKF91StochasticMapping(void) = delete;
                                        TKF91StochasticMapping(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f, RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng);
                                        TKF91StochasticMapping(const TKF91StochasticMapping&) = delete;
        TKF91StochasticMapping&         operator = (const TKF91StochasticMapping&) = delete;
        virtual                        ~TKF91StochasticMapping(void);

                                        // MAIN ENTRY: draw one full history from the posterior
        MappedHistory                   sampleHistory(void) override;
        std::vector<MappedHistory>      sampleHistories(size_t n);

        double                          validateExpectations(size_t n, std::string* report);

        int                             getCognateIndex(void) override;

                                        // the links of one family on a branch: a link at the upper end and the links
                                        // inserted to its right, given which of them are at the lower end
        static void                     sampleFamily(double lambda, double mu, double branchLength, bool founderSurvives, size_t numOthers,
                                                     RandomVariable* rng, std::vector<MappedBranchLink>& links, std::vector<int>& survivors);

    protected:
        void                            describeTree(MappedTree& t) const override;

    private:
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

        static constexpr double         notComputed  = -1.0;      // validateExpectations: not run

        static constexpr size_t         maxClosureIterations = 100000;
        std::vector<double>             categoryWork;      // weight of a lineage under each rate category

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
};

#endif
