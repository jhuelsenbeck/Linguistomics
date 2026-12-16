#ifndef HistoryMapper_hpp
#define HistoryMapper_hpp

#include <cstddef>
#include <string>
#include <vector>
#include "json.hpp"
#include "UserSettings.hpp"
class RandomVariable;
class RateMatrix;
class TransitionProbabilities;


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

/* The tree of a history with what else its record holds, as the mapper
   that drew the history describes it. Nodes are in post-order, the root,
   a tip, last. */
struct MappedTree {

    size_t                      numNodes = 0;
    size_t                      numTaxa = 0;
    size_t                      numStates = 0;
    size_t                      numSegments = 0;
    size_t                      numCategories = 1;
    std::vector<int>            parent;         // -1 for the root
    std::vector<int>            left;           // -1 when absent
    std::vector<int>            right;
    std::vector<char>           isLeaf;         // 1 for a node with no descendants
    std::vector<double>         branchLength;   // of the branch above the node
    std::vector<int>            seqRow;         // alignment row of a tip (the root tip included), -1 otherwise
    std::vector<std::string>    names;          // the name of a tip, empty otherwise
    double                      insertionRate = 0.0;
    double                      deletionRate = 0.0;
    std::vector<double>         equilibriumFrequencies;
};


/* What the mappers of the two indel models share: the substitutions on a
   stretch of branch, drawn in three ways (both ends known, the start
   known, the end known), and the record of a history as JSON.

   TKF91StochasticMapping and PIPStochasticMapping draw the insertions and
   deletions, each for its model, and call these for the substitutions. */
class HistoryMapper {

    public:
                                        HistoryMapper(void) = delete;
                                        HistoryMapper(RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng, TransitionProbabilities* tpc);
        virtual                        ~HistoryMapper(void);

                                        // draw one history from its distribution given the alignment, the tree and the parameters
        virtual MappedHistory           sampleHistory(void) = 0;
        virtual int                     getCognateIndex(void) = 0;

        void                            appendHistoryToJsonFile(const MappedHistory& hist, const std::string& path, int cognateIndex, long generation);
        nlohmann::json                  historyToJson(const MappedHistory& hist, int cognateIndex, long generation) const;
        std::string                     newickString(void) const;

                                        // the substitutions on a stretch of branch, given the states at both ends
        static bool                     sampleEndpointConditionedPath(const double* q, size_t n, double rate, double segmentLength, int startState, int endState,
                                                                      double endProbability, RandomVariable* rng, int lineage, std::vector<MappedEvent>& out,
                                                                      std::vector<double>& work, std::vector<double>& terms);

    protected:
                                        // the tree, the alignment and the parameters of the last history drawn
        virtual void                    describeTree(MappedTree& t) const = 0;
                                        // the name of the indel model written in a record; none for TKF91, whose records are as they were
        virtual const char*             indelModelName(void) const { return nullptr; }

        virtual void                    drawEndpointConditionedSubstitutions(double segmentLength, int startState, int endState, double endProbability, int lineage, std::vector<MappedEvent>& out);
        int                             drawFreeEndSubstitutions(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out);
        int                             drawFreshLinkSubstitutions(double segmentLength, int endState, int lineage, std::vector<MappedEvent>& out);

                                        // the rate matrix, for this number of states and these stationary frequencies
        void                            cacheRateMatrix(size_t numStates, const std::vector<double>& frequencies);
        void                            buildF81RateMatrix(void);
        int                             simulateForward(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out);
        void                            emitSubstitutions(std::vector<MappedEvent>& branchEvents, const std::vector<MappedEvent>& subs, double offset, int link) const;
        void                            requireRateMatrix(void) const;

                                        // rng helpers (the injected RandomVariable)
        double                          uniform01(void);
        double                          exponential(double rate);
        int                             drawFromEquilibrium(void);

        static constexpr double         neverHappens = 1.0e300;   // a waiting time no branch can reach
        static constexpr size_t         maxRejectionAttempts = 1000000;    // only for a rate matrix that is not time reversible
        static constexpr double         reversibilityTolerance = 1.0e-10;

                                        // injected dependencies
        RateMatrix*                     myRateMatrix;
        SubstitutionModel               modelType;
        RandomVariable*                 randomVariable;
        TransitionProbabilities*        mapTiProbs;

        size_t                          mapNumStates;      // as given to cacheRateMatrix
        std::vector<double>             mapFrequencies;
        std::vector<double>             rateMatrix;        // Q, row-major from x to
        double                          lineageRate;       // substitution rate of the lineage being drawn
        bool                            rateMatrixIsReversible;

                                        // scratch
        std::vector<MappedEvent>        substitutionWork;
        std::vector<MappedEvent>        reversalWork;
        std::vector<double>             pathWork;          // sampleEndpointConditionedPath: the vectors R^k e_g
        std::vector<double>             pathTerms;         // and the terms of the sum over the number of jumps
};

#endif
