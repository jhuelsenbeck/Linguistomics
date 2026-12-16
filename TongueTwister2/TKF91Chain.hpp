#ifndef TKF91Chain_hpp
#define TKF91Chain_hpp

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
#include "TaxonMask.hpp"
class Alignment;
class Node;
class ParameterAlignment;
class ParameterFrequencies;
class ParameterIndelRates;
class ParameterTree;
class TransitionProbabilities;
class Tree;


namespace TKF91 {

    /* isnan and !(x > 0.0) can both be folded away under -ffast-math, so
       these look at the bits. */
    static inline bool isNotFinite(double x) {

        uint64_t bits;
        std::memcpy(&bits, &x, sizeof(bits));
        return ((bits >> 52) & 0x7FFULL) == 0x7FFULL;      // all-ones exponent: Inf or NaN
    }

    /* The value must be a real, strictly positive number. */
    static inline bool isPositiveFinite(double x) {

        return (isNotFinite(x) == false) && (x > 0.0);
    }
}


/* The Markov chain of Lunter et al. (2003), Appendix C, for one word: the
   tree of the word in post-order coordinates, the TKF91 factors of every
   branch, the columns of the alignment, and the events of the chain with
   their weights.

   A state of the chain is the set of nodes at which a link may still be
   born, held as a bitmask over the post-order positions of the nodes. An
   event is the birth of one link at a node r together with the set of
   nodes below r at which the link is present. An event either emits one
   column of the alignment or is silent (the link reaches no tip).

   The likelihood calculator (LikelihoodCalculator) sums over the paths of
   this chain, and the stochastic mapper (TKF91StochasticMapping) draws
   one path. Both are built on this class, so that they use the same tree
   coordinates, the same factors and the same event weights.

   The tree is rooted at a tip (see Tree.hpp).

   With gamma-distributed substitution rates (ParameterGammaShape) a
   column of the alignment has the rate of one category, each category
   with the same probability. The rate applies to the substitutions of the
   column on every branch. It does not change the insertion and deletion
   factors, so it does not change which events there are, only the weight
   of an event that emits a column: the weight is the average, over the
   categories, of the weight computed with the transition matrices of the
   category. */
class TKF91Chain {

    protected:
        struct TKF91Event {

            uint64_t    aliveMask;      // nodes at which the link is present
            uint64_t    clearMask;      // subtree(r) | disjointLower(r)
            double      weight;
            int         birthNode;      // the birth node r, as a post-order position
            int         column;         // alignment column, or -1 for a silent event
        };

        typedef std::unordered_map<uint64_t,double> StateMap;

                                        TKF91Chain(void) = delete;
                                        TKF91Chain(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f, const std::string& user);
                                        TKF91Chain(const TKF91Chain&) = delete;
        TKF91Chain&                     operator = (const TKF91Chain&) = delete;
                                       ~TKF91Chain(void);

                                        // The two steps that bring the chain up to date with the
                                        // parameters. The first reads the present tree and alignment
                                        // of the word. The second builds the tree coordinates, the
                                        // factors, the columns and the silent events.
        void                            readTreeAndAlignment(void);
        void                            buildChain(void);

                                        // the events that emit a column (emitMask) or are silent (emitMask 0)
        void                            buildEventTable(uint64_t emitMask, size_t column, std::vector<TKF91Event>& out);
                                        // fills fWork for the nodes of subtree(r) in aliveMask, for one
                                        // rate category: the probability of what lies below a node,
                                        // given the state at the node
        void                            peel(int r, uint64_t aliveMask, size_t column, size_t category);
                                        // the part of fWork for one node and one rate category
        double*                         fAt(size_t category, size_t node)
            {
            return fWork.data() + (category * numNodes + node) * numStates;
            }
                                        // the transition matrix of one rate category for the branch above a node
        const double*                   tiMatrixAt(size_t category, size_t node) const
            {
            return poTiMatrix[node * numCategories + category];
            }
                                        // The legality condition of the chain: an event can happen
                                        // in a state only if a link may still be born at its birth
                                        // node. That node is the only one that has to be tested.
        static bool                     canHappen(uint64_t state, const TKF91Event& e)
            {
            return ((state >> e.birthNode) & 1) != 0;
            }
        static uint64_t                 applyEvent(uint64_t state, const TKF91Event& e)
            {
            return (state & ~e.clearMask) | e.aliveMask;
            }
                                        // the state at the start of the chain: a link may be born at every node
        uint64_t                        fullState(void) const
            {
            return (numNodes == 64) ? ~(uint64_t)0 : (((uint64_t)1 << numNodes) - 1);
            }

                                        // sentinel column index for a silent (no emission) event
        static constexpr size_t         silentColumn = static_cast<size_t>(-1);
                                        // a state is a bitmask over post-order positions
        static constexpr size_t         maxNodes = 64;
                                        // relative size at which a series over silent events stops
        static constexpr double         closureTolerance = 1.0e-15;

                                        // parameter access
        TransitionProbabilities*        tiProbs;
        ParameterAlignment*             myAlignment;
        ParameterTree*                  myTree;
        ParameterIndelRates*            myIndelRates;
        ParameterFrequencies*           myFrequencies;
        TaxonMask                       taxonMask;

                                        // the present tree and alignment of the word, and sizes
        Tree*                           tree;
        Alignment*                      alignment;
        size_t                          numTaxa;
        size_t                          numNodes;
        size_t                          numStates;
        size_t                          numSegments;
        size_t                          numCategories;   // rate categories of the substitution process

                                        // TKF91 factors of the branch above each node, post-order indexed
        double                          insertionRate;            // lambda
        double                          deletionRate;             // mu
        double                          immortalProbability;      // prod_{n in T} (1 - B_n), root included
        std::vector<double>             beta;
        std::vector<double>             birthProbability;         // B_n
        std::vector<double>             extinctionProbability;    // E_n
        std::vector<double>             homologousProbability;    // H_n
        std::vector<double>             nonHomologousProbability; // N_n
        std::vector<double>             equilibriumFrequencies;

                                        // the tree in post-order coordinates
        std::vector<Node*>              poNode;
        std::vector<int>                poLeft;          // -1 when absent
        std::vector<int>                poRight;
        std::vector<int>                poParent;        // -1 for the root
        std::vector<int>                poSeqRow;        // alignment row for a tip (the root tip included), -1 otherwise
        std::vector<char>               poIsLeaf;        // 1 for a node with no descendants
        std::vector<size_t>             poSubtreeSize;
        std::vector<uint64_t>           poSubtree;       // bitmask of subtree(n)
        std::vector<uint64_t>           poDisjointLower; // disjoint from n and ordered below it
        std::vector<double>             poBranchLength;  // length of the branch above n
        std::vector<double*>            poTiMatrix;      // transition matrices for the branch above n, one for each rate category

                                        // columns of the alignment and the silent events
        std::vector<uint64_t>           columnEmit;      // emitting tips, as a post-order bitmask
        std::vector<TKF91Event>         silentEvents;

                                        // scratch, reused across calls
        std::vector<double>             fWork;           // numCategories * numNodes * numStates

    private:
        void                            initializeTopology(void);
        void                            setBirthDeathProbabilities(void);
        void                            setStationaryFrequencies(void);
        void                            cacheTransitionMatrices(void);
        void                            buildColumns(void);
        void                            enumerateAlivePatterns(int r, uint64_t emitMask, std::vector<uint64_t>& out);
        double                          patternWeight(int r, uint64_t aliveMask, size_t column);

        std::string                     user;            // who uses the chain, for error messages
        std::unordered_map<const Node*,int> nodePosition;   // Node -> post-order position
        std::vector<uint64_t>           patternWork;
};

#endif
