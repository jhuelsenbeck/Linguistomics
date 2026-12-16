#ifndef PIPStochasticMapping_hpp
#define PIPStochasticMapping_hpp

#include <string>
#include <vector>
#include "HistoryMapper.hpp"
#include "PIPLikelihood.hpp"
class RandomVariable;
class RateMatrix;


/* Draws a history of one word under the Poisson Indel Process, given its
   alignment, the tree and the parameters: for every character where it
   was inserted, its state at every node it reaches, where it was deleted,
   and its substitutions.

   The tree is rooted at a tip (see Tree.hpp). The sequence at that tip
   is at stationarity and the process runs away from it, so a history is
   a history away from the root tip. The likelihood does not depend on
   which tip is the root. The history does.

   Given the alignment the characters are independent, so the history is
   drawn column by column:

     1. the rate category of the column and the node above which the
        character was inserted (or the root), together, in proportion to
        the terms of the likelihood of the column (PIPLikelihood);
     2. the state at that node, in proportion to pi(s) L(s);
     3. the time of the insertion on the branch above that node, given
        that the character is still there at the node, and the
        substitutions between the insertion and the node;
     4. down the tree from that node, for every branch: if there is a
        residue at or below the lower end, the character is there, with
        a state drawn in proportion to p(s -> s') L(s'), and the
        substitutions are drawn given both ends; if there is none, the
        character is deleted on the branch or is at the lower end and
        leaves no residue below it, in proportion to the probabilities
        of the two, with a deletion time or a state drawn accordingly.

   The characters that reach no tip are not in the alignment. Their
   number does not depend on the alignment. On the branch above a node v,
   of length b, two kinds are drawn, each a Poisson number:

     with mean lambda b (1 - beta(v))        inserted and deleted on the
                                             branch ("hidden links")
     with mean lambda b beta(v) none(v)      at v, with no residue below
                                             ("silent lineages")

   beta(v) = (1 - exp(-mu b)) / (mu b), and none(v) is the probability
   that a character at v leaves no residue at a tip.

   The order of the characters. PIP gives the characters of a sequence no
   order of their own; the alignment has the order of its columns. So that
   a record reads like one of TKF91 (lineages in the order of the
   sequence, an insertion "after" the link to its left), the characters
   that are not in the alignment are put among the columns in a uniform
   random order.

   The record is that of TKF91StochasticMapping (HistoryMapper writes
   both), with "indelModel": "pip" added.

   The independent Python version is Tests/pip_mapping.py. */
class PIPStochasticMapping : public PIPLikelihood, public HistoryMapper {

    public:
                                        PIPStochasticMapping(void) = delete;
                                        PIPStochasticMapping(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f,
                                                             RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng);
                                        PIPStochasticMapping(const PIPStochasticMapping&) = delete;
        PIPStochasticMapping&           operator = (const PIPStochasticMapping&) = delete;
                                       ~PIPStochasticMapping(void);

        MappedHistory                   sampleHistory(void) override;
        int                             getCognateIndex(void) override;

    protected:
        void                            describeTree(MappedTree& t) const override;
        const char*                     indelModelName(void) const override { return "pip"; }

    private:
        size_t                          drawPoisson(double mean);
        double                          drawTimeBeforeEnd(size_t node);
        size_t                          drawCategory(void);
        double                          noneBelow(size_t node) const;
        void                            newLineage(MappedLineage& lin, int column, size_t category) const;
        void                            drawColumn(size_t column, int lineage, MappedHistory& hist);
        void                            drawSilentLineage(size_t node, int lineage, MappedHistory& hist);
        void                            drawHiddenLink(size_t node, int link, MappedHistory& hist);
        void                            drawInsertion(size_t node, int lineage, MappedHistory& hist);
        void                            drawBelow(size_t top, int lineage, bool inAlignment, MappedHistory& hist);
        void                            orderBranch(size_t node, MappedHistory& hist);

        std::vector<int>                poParent;          // -1 for the root
        std::vector<double>             allPartials;       // of the column, for every rate category
        std::vector<double>             linkKey;           // the place of a link in the order of the characters
        std::vector<double>             keyWork;
        std::vector<int>                orderWork;
        std::vector<int>                replayLinks;
        std::vector<int>                replayStates;
};

#endif
