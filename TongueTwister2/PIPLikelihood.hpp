#ifndef PIPLikelihood_hpp
#define PIPLikelihood_hpp

#include <cstddef>
#include <unordered_map>
#include <vector>
#include "Threads.hpp"
#include "TaxonMask.hpp"
class Alignment;
class Node;
class ParameterAlignment;
class ParameterFrequencies;
class ParameterIndelRates;
class ParameterTree;
class TransitionProbabilities;
class Tree;


/* The likelihood of the alignment of one word under the Poisson Indel
   Process (PIP) of Bouchard-Cote and Jordan (2013, PNAS 110:1160-1166).

   Insertions arrive on the tree as a Poisson process with rate lambda for
   each unit of branch length, whatever the length of the sequence, and at
   the root with weight 1/mu (the sequence there is at stationarity). An
   inserted character has a state from the stationary frequencies, changes
   state by the substitution model and is deleted at rate mu. Each
   character makes one column of the alignment, independently of the
   others, so the probability of an alignment of n columns is

       nu^n exp(-nu (1 - p0)) / n!  *  product over the columns of p(c),

   with nu = lambda (tree length + 1/mu), p(c) the probability that one
   character makes the column c and p0 the probability that it makes a
   column with no residue, which is not seen. The order of the columns
   does not change the value (it does under TKF91).

   p(c) is the sum, over the nodes v that have every residue of the column
   at or below them, of

       iota(v) beta(v) sum_s pi(s) L_v(s)

   where iota(v) is the probability that the character was inserted on the
   branch above v (the length of the branch over tree length + 1/mu; 1/mu
   over the same at the root), beta(v) the probability that it was still
   there at v ((1 - exp(-mu b)) / (mu b); 1 at the root), and L_v(s) the
   probability of the column at and below v when the character has state s
   at v. L is computed in one pass up the tree, so the work for a word is
   proportional to the number of its columns times the number of nodes.

   The tree is rooted at a tip (see Tree.hpp). The process is time
   reversible, so the value does not depend on which tip that is, nor on
   the order of the descendants of a node.

   With gamma-distributed substitution rates a column has the rate of one
   category, each with the same probability. The rate does not change the
   deletion rate, so p0 is as without rate variation.

   The independent Python version is Tests/pip_reference.py. */
class PIPLikelihood : public LikelihoodTask {

    public:
                                        // finite stand-in for -infinity (see LikelihoodCalculator.hpp)
        static constexpr double         impossibleLnLikelihood = -1.0e100;

                                        PIPLikelihood(void) = delete;
                                        PIPLikelihood(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f);
                                        PIPLikelihood(const PIPLikelihood&) = delete;
        PIPLikelihood&                  operator = (const PIPLikelihood&) = delete;
                                       ~PIPLikelihood(void);

    protected:
        double                          computeLnLikelihood(void) override;

    protected:
        void                            readTree(void);
        void                            setBranchFactors(void);
        double                          columnProbability(size_t column);
        int                             readColumn(size_t column);
        void                            upwardPass(size_t k, int numResidues);
        double*                         partialAt(size_t node) { return partials.data() + node * numStates; }

                                        // a partial below this is brought back to one, and its log kept
        static constexpr double         smallPartial = 1.0e-100;

        TransitionProbabilities*        tiProbs;
        ParameterAlignment*             myAlignment;
        ParameterTree*                  myTree;
        ParameterIndelRates*            myIndelRates;
        ParameterFrequencies*           myFrequencies;
        TaxonMask                       taxonMask;

        Tree*                           tree;
        Alignment*                      alignment;
        size_t                          numNodes;
        size_t                          numStates;
        size_t                          numSegments;
        size_t                          numCategories;

                                        // the tree in post-order: the root, a tip, is last
        std::vector<Node*>              poNode;
        std::vector<int>                poLeft;          // -1 when absent
        std::vector<int>                poRight;
        std::vector<int>                poSeqRow;        // alignment row for a tip (the root tip included), -1 otherwise
        std::vector<double>             poBranchLength;
        std::unordered_map<const Node*,int> nodePosition;

                                        // for the branch above each node
        std::vector<double>             survival;        // exp(-mu b): a character at the top of the branch is still there at the node
        std::vector<double>             iotaBeta;        // iota(v) beta(v)
        std::vector<double>             noResidueBelow;  // the branch and everything below it show no residue, given a character at the top
        double                          nu;              // lambda (tree length + 1/mu)
        double                          emptyColumn;     // p0
        std::vector<double>             equilibriumFrequencies;

                                        // scratch, for one column and one rate category
        std::vector<int>                residuesBelow;   // residues of the column at and below a node
        std::vector<int>                tipState;        // the state of a tip in the column, -1 for no residue
        std::vector<double>             partials;        // numNodes * numStates
        std::vector<double>             lnScale;
        std::vector<double>             termValue;
        std::vector<double>             termLnScale;
        std::vector<int>                termNode;        // the node of a term
        std::vector<int>                termCategory;    // and its rate category
};

#endif
