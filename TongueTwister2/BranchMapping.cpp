#include <cmath>
#include <cstdint>
#include <iostream>
#include <set>
#include "BranchMapping.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "Tree.hpp"


/* Find, for every branch of the subtree, the branches of the full tree that
   make it up.

   A branch divides the taxa into two sets. A branch of the full tree is
   part of a branch of the subtree when, with the taxa that are not in the
   subtree left out, the two divide the taxa in the same way. A branch of
   the full tree that leaves all of the subtree's taxa on one side is not
   part of the subtree. This definition does not depend on where either
   tree is rooted, which matters because the subtree may be rooted at a
   different tip than the full tree.

   Branches are named by the offset of the node below them. */
void BranchMapping::buildMapping(Tree* fullTree, Tree* subTree) {

    subToFullBranches.clear();
    fullToSubBranch.clear();
    
    const std::vector<Node*>& fullPostOrder = fullTree->getPostOrder();
    const std::vector<Node*>& subPostOrder = subTree->getPostOrder();
    Node* fullRoot = fullTree->getRoot();
    Node* subRoot = subTree->getRoot();
    if (fullTree->getNumTaxa() > 64)
        Msg::error("The branch mapping handles at most 64 taxa");
    
    // the taxa of the subtree, and the taxa below each of its nodes, as
    // sets of leaf indices of the full tree
    uint64_t subTaxa = 0;
    std::unordered_map<Node*, uint64_t> below;
    for (Node* p : subPostOrder)
        {
        uint64_t m = 0;
        if (p->getIsLeaf() == true)
            {
            Node* fullLeaf = fullTree->getLeafNamed(p->getName());
            if (fullLeaf == nullptr)
                Msg::error("Could not find a taxon of the subtree in the full tree in BranchMapping::buildMapping");
            m = ((uint64_t)1 << fullLeaf->getIndex());
            subTaxa |= m;
            }
        for (size_t i=0; i<p->numDescendants(); i++)
            m |= below[p->getDescendant(i)];
        below[p] = m;
        }
    uint64_t subRootTaxon = ((uint64_t)1 << fullTree->getLeafNamed(subRoot->getName())->getIndex());
    
    // every branch of the subtree, by the set of taxa below it; the root
    // of the subtree is never in that set
    std::unordered_map<uint64_t, int> subBranch;
    for (Node* p : subPostOrder)
        {
        if (p == subRoot)
            continue;
        subBranch[below[p]] = p->getOffset();
        subToFullBranches[p->getOffset()] = std::vector<int>();
        }
        
    // every branch of the full tree, reduced to the taxa of the subtree
    below.clear();
    for (Node* p : fullPostOrder)
        {
        uint64_t m = 0;
        if (p->getIsLeaf() == true)
            m = ((uint64_t)1 << p->getIndex());
        for (size_t i=0; i<p->numDescendants(); i++)
            m |= below[p->getDescendant(i)];
        below[p] = m;
        if (p == fullRoot)
            continue;
            
        uint64_t side = m & subTaxa;
        if (side == 0 || side == subTaxa)
            continue;                                   // not a branch of the subtree
        if ((side & subRootTaxon) != 0)
            side = subTaxa & ~side;                     // name the branch by the side without the subtree's root
        std::unordered_map<uint64_t, int>::iterator it = subBranch.find(side);
        if (it == subBranch.end())
            Msg::error("Could not find the subtree branch for a branch of the full tree in BranchMapping::buildMapping");
        fullToSubBranch[p->getOffset()] = it->second;
        subToFullBranches[it->second].push_back(p->getOffset());
        }
}

void BranchMapping::propagateChange(Node* fullTreeNode, double delta, Tree* subTree) {

    std::unordered_map<int,int>::iterator it = fullToSubBranch.find(fullTreeNode->getOffset());
    if (it == fullToSubBranch.end())
        return;
        
    int subOffset = it->second;
    const std::vector<Node*>& subPostOrder = subTree->getPostOrder();
    
    for (Node* p : subPostOrder)
        {
        if (p->getOffset() == subOffset)
            {
            p->setBranchLength(p->getBranchLength() + delta);
            return;
            }
        }
}

void BranchMapping::copyBranchLengths(Tree* src, Tree* dst) {

    // trees are clones with identical topology, so nodes at same offset correspond
    const std::vector<Node*>& srcPostOrder = src->getPostOrder();
    const std::vector<Node*>& dstPostOrder = dst->getPostOrder();
    
    // postOrder vectors have same size and corresponding nodes at same index
    for (size_t i=0; i<srcPostOrder.size(); i++)
        dstPostOrder[i]->setBranchLength(srcPostOrder[i]->getBranchLength());
}

double BranchMapping::recomputeBranchLength(int subTreeNodeOffset, Tree* fullTree) {

    std::unordered_map<int, std::vector<int>>::iterator it = subToFullBranches.find(subTreeNodeOffset);
    if (it == subToFullBranches.end())
        return 0.0;
        
    const std::vector<Node*>& fullPostOrder = fullTree->getPostOrder();
    
    double sum = 0.0;
    for (int fullOffset : it->second)
        {
        for (Node* p : fullPostOrder)
            {
            if (p->getOffset() == fullOffset)
                {
                sum += p->getBranchLength();
                break;
                }
            }
        }
        
    return sum;
}

void BranchMapping::recomputeAllBranchLengths(Tree* fullTree, Tree* subTree) {

    const std::vector<Node*>& subPostOrder = subTree->getPostOrder();
    Node* subRoot = subTree->getRoot();
    
    for (Node* subNode : subPostOrder)
        {
        if (subNode == subRoot)
            continue;
            
        int subOffset = subNode->getOffset();
        subNode->setBranchLength( recomputeBranchLength(subOffset, fullTree) );
        }
}

bool BranchMapping::affectsSubtree(int fullTreeNodeOffset) {

    return fullToSubBranch.count(fullTreeNodeOffset) > 0;
}

void BranchMapping::print(void) {

    std::cout << "Branch Mapping:" << std::endl;
    std::cout << "  Subtree -> Full Tree branches:" << std::endl;
    for (auto& [subOffset, fullOffsets] : subToFullBranches)
        {
        std::cout << "    Subtree node " << subOffset << " <- Full nodes: ";
        for (int fo : fullOffsets)
            std::cout << fo << " ";
        if (fullOffsets.empty())
            std::cout << "(empty - zero length)";
        std::cout << std::endl;
        }
}
