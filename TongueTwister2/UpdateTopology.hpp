#ifndef UpdateTopology_hpp
#define UpdateTopology_hpp

#include <vector>
#include "Update.hpp"
class Model;
class Node;
class ParameterTree;
class Tree;



/* The LOCAL move of Larget and Simon (1999) for a tree without a clock. It
   changes the lengths of three branches that form a path, and it can change
   the topology by a nearest-neighbor interchange.

   The alignments are not changed. A state of the chain is the tree with
   its branch lengths and a column-ordered alignment for every word, and
   this move changes the tree only. The likelihood of every word is then
   computed again on the new tree.

   The tree is rooted at a tip (see Tree.hpp). The move treats the tree as
   unrooted: the root tip is a tip like the others, and it stays the root. */
class UpdateTopology : public Update {

    public:
                                            UpdateTopology(void) = delete;
                                            UpdateTopology(Model* m, RandomVariable* r, ParameterTree* p);
        double                              getTuningParameter(void) override { return updateInfo[0].tuningParameter; }
        size_t                              getUpdateIdx(void) override { return 0; }
        uint64_t                            getUpdateId(void) override { return updateInfo[0].updateHash; }
        UpdateType                          getUpdateType(void) override { return updateInfo[0].updateType;}
        std::string                         getUpdateName(void) override { return "LOCAL Topology Update"; }
        std::string                         parameterType(void) override { return "ParameterTree"; }
        void                                setDependants(void) override;
        double                              update(void) override;
        double                              update(double power) override;
        double                              updateFromPrior(void);
    
    private:
        void                                interchange(Node* u, Node* v, Node* fromU, Node* fromV);
        Node*                               randomlyChooseInternalBranch(Tree* t);
        Node*                               sibling(Node* p);

        ParameterTree*                      myParm;
        double                              maxBrlen;
};

#endif
