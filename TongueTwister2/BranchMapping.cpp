#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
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
    // A set of taxa is a mask of leaf indices of the full tree, in as many
    // 64-bit words as the number of taxa needs.
    typedef std::vector<uint64_t> TaxonSet;
    const size_t numWords = (fullTree->getNumTaxa() + 63) / 64;
    auto leafSet = [numWords](int index) {
        TaxonSet m(numWords, 0);
        m[(size_t)index / 64] = ((uint64_t)1 << ((size_t)index % 64));
        return m;
    };
    auto addTo = [numWords](TaxonSet& m, const TaxonSet& x) {
        for (size_t w=0; w<numWords; w++)
            m[w] |= x[w];
    };
    
    // the taxa of the subtree, and the taxa below each of its nodes, as
    // sets of leaf indices of the full tree
    TaxonSet subTaxa(numWords, 0);
    std::unordered_map<Node*, TaxonSet> below;
    for (Node* p : subPostOrder)
        {
        TaxonSet m(numWords, 0);
        if (p->getIsLeaf() == true)
            {
            Node* fullLeaf = fullTree->getLeafNamed(p->getName());
            if (fullLeaf == nullptr)
                Msg::error("Could not find a taxon of the subtree in the full tree in BranchMapping::buildMapping");
            m = leafSet(fullLeaf->getIndex());
            addTo(subTaxa, m);
            }
        for (size_t i=0; i<p->numDescendants(); i++)
            addTo(m, below[p->getDescendant(i)]);
        below[p] = m;
        }
    const TaxonSet subRootTaxon = leafSet(fullTree->getLeafNamed(subRoot->getName())->getIndex());
    
    // every branch of the subtree, by the set of taxa below it; the root
    // of the subtree is never in that set
    std::map<TaxonSet, int> subBranch;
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
        TaxonSet m(numWords, 0);
        if (p->getIsLeaf() == true)
            m = leafSet(p->getIndex());
        for (size_t i=0; i<p->numDescendants(); i++)
            addTo(m, below[p->getDescendant(i)]);
        below[p] = m;
        if (p == fullRoot)
            continue;
            
        TaxonSet side(numWords, 0);
        bool isEmpty = true, isAll = true, hasSubRoot = false;
        for (size_t w=0; w<numWords; w++)
            {
            side[w] = m[w] & subTaxa[w];
            if (side[w] != 0)
                isEmpty = false;
            if (side[w] != subTaxa[w])
                isAll = false;
            if ((side[w] & subRootTaxon[w]) != 0)
                hasSubRoot = true;
            }
        if (isEmpty == true || isAll == true)
            continue;                                   // not a branch of the subtree
        if (hasSubRoot == true)
            {
            for (size_t w=0; w<numWords; w++)
                side[w] = subTaxa[w] & ~side[w];        // name the branch by the side without the subtree's root
            }
        std::map<TaxonSet, int>::iterator it = subBranch.find(side);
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
