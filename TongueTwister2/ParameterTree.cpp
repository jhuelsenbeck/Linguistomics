#include <iomanip>
#include <iostream>
#include <set>
#include "BitMask.hpp"
#include "JsonData.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "ParameterTree.hpp"
#include "Probability.hpp"
#include "Tree.hpp"



ParameterTree::ParameterTree(Model* m, RandomVariable* r, std::string n) : Parameter(m, r, n) {

    brlenLambda = 10.0;
    lnProbLessMax = log( 1.0 - exp(-brlenLambda * MAX_BRLEN) );
    topologyChanged = false;
}

ParameterTree::~ParameterTree(void) {

    delete fullTree.trees[0];
    delete fullTree.trees[1];
    for (auto [key, val] : subTrees)
        {
        delete val.trees[0];
        delete val.trees[1];
        }
}

void ParameterTree::applyNniToSubtrees(void) {
    
    // After NNI on the full tree, we must reinitialize the full tree's postOrder
    // because the topology changed. Node offsets depend on postOrder position.
    fullTree.trees[0]->initializeDownPassSequence();
        
    // Then rebuild all subtrees from the modified full tree.
    // Trying to surgically apply NNI to pruned subtrees is error-prone because
    // node collapsing during pruning changes the local topology.
    rebuildSubtrees();
}

void ParameterTree::rebuildSubtrees(void) {

    // Rebuild trees[0] (working copies) from the full tree.
    // IMPORTANT: We use assignment operator instead of delete/new to keep
    // the same Tree* address, since other objects (like ParameterAlignment)
    // may have cached pointers to these trees.
    
    for (auto& [mask, treePair] : subTrees)
        {
        // Create temporary tree from full tree
        Tree* tempTree = new Tree(*fullTree.trees[0]);
        
        // Prune the temporary tree to make subtree
        makeSubtree(*tempTree, mask);
        
        // Assignment copies content but preserves the Tree object's address
        *treePair.trees[0] = *tempTree;
        
        // Ensure postOrder is reinitialized after assignment
        treePair.trees[0]->initializeDownPassSequence();
        
        // Delete the temporary
        delete tempTree;
        }
    
    branchMappings.clear();
}

bool ParameterTree::checkTipToTipDistances(double threshhold) {

    std::map<std::pair<std::string,std::string>,std::set<double>> allDistances;
    for (auto st : subTrees)
        {
        Tree* t = st.second.trees[0];
        dMap distances = t->pairwiseDistances();
        for (auto [key,val] : distances)
            {
            std::map<std::pair<std::string,std::string>,std::set<double>>::iterator it = allDistances.find(key);
            if (it == allDistances.end())
                {
                std::set<double> x;
                x.insert(val);
                allDistances.insert( std::make_pair(key,x) );
                }
            else
                {
                it->second.insert(val);
                }
            }
        }
    
    for (auto [key,val] : allDistances)
        {
        auto first = val.begin();
        auto last  = val.rbegin();
        double diff = fabs(*last - *first);
        if (fabs(diff) > threshhold)
            return false;
        }
    return true;
}

size_t ParameterTree::getNumTaxa(void) {

    return fullTree.trees[0]->getNumTaxa();
}

/* The taxa of a mask as a string of 0 and 1, the first taxon first. */
static std::string maskString(const TaxonMask& mask) {

    std::string str = "";
    for (size_t i=0; i<mask.size(); i++)
        str += (mask.isSet(i) == true) ? "1" : "0";
    return str;
}

Tree* ParameterTree::getTree(const TaxonMask& mask) {

    std::unordered_map<TaxonMask,TreePair,TaxonMaskHash>::iterator it = subTrees.find(mask);
    if (it != subTrees.end())
        return it->second.trees[0];
    return nullptr;
}

void ParameterTree::getTrees(std::vector<Tree*>& allTrees) {

    allTrees.resize(subTrees.size());
    int i = 0;
    for (auto key : subTrees)
        allTrees[i++] = key.second.trees[0];
}

void ParameterTree::initialize(const std::set<TaxonMask,TaxonMaskLess>& uniqueTaxonCombinations) {

    // check that the necessary keys are in the JSON object
    JsonData& jd = JsonData::jsonInstance();
    if (jd.hasKey("Tree") == false)
        Msg::error("Could not find \"Tree\" key in JSON object");
    if (jd.hasKey("Taxa") == false)
        Msg::error("Could not find \"Taxa\" key in JSON object");
        
    // get the prior for the branch length (default value is 10.0)
    if (jd.hasKey("BranchLengthLambda") == true)
        brlenLambda = jd.getValue<double>("BranchLengthLambda");
        
    // read the taxon names
    canonicalTaxonList = jd.getValue<std::vector<std::string>>("Taxa");

    // read the Newick string
    std::string newickString = jd.getValue<std::string>("Tree");
    
    // instantiate the full tree
    fullTree.trees[0] = new Tree(rng, newickString, canonicalTaxonList, brlenLambda, MAX_BRLEN);
    fullTree.trees[1] = new Tree(*fullTree.trees[0]);
    
    // instantiate the subtrees
    for (const TaxonMask& bs : uniqueTaxonCombinations)
        {
        Tree* st0 = new Tree(*fullTree.trees[0]);
        makeSubtree(*st0, bs);
        Tree* st1 = new Tree(*st0);
        subTrees.insert( std::make_pair(bs, TreePair(st0, st1)) );
        }
        
    if (checkTipToTipDistances(0.001) == false)
        Msg::error("Problem with subtree branch lengths");
        
    initializeBranchMappings();
}

void ParameterTree::initializeBranchMappings(void) {
    
    branchMappings.clear();
    
    // Build mappings using trees[0] (the working copy)
    // Note: When called after rebuildSubtrees(), the subtrees already have
    // correct branch lengths from makeSubtree(), so we don't need to recompute.
    // When called after restoreTopology(), the subtrees also have correct
    // branch lengths from the backup.
    for (auto& [mask, treePair] : subTrees)
        {
        BranchMapping mapping;
        mapping.buildMapping(fullTree.trees[0], treePair.trees[0]);
        branchMappings[mask] = mapping;
        }
}

void ParameterTree::keep(void) {

    // Called when MCMC proposal is accepted
    // Copy state from trees[0] to trees[1] for all trees
    
    if (topologyChanged)
        {
        // Topology changed: do full clone to backup the new topology
        saveTopology();
        topologyChanged = false;
        }
    else
        {
        // Only branch lengths changed: just copy branch lengths
        const std::vector<Node*>& srcPostOrder = fullTree.trees[0]->getPostOrder();
        const std::vector<Node*>& dstPostOrder = fullTree.trees[1]->getPostOrder();
        for (size_t i=0; i<srcPostOrder.size(); i++)
            {
            Node* srcNode = srcPostOrder[i];
            Node* dstNode = dstPostOrder[i];
            dstNode->setBranchLength(srcNode->getBranchLength());
            }
        
        // copy subtree branch lengths
        for (auto& [mask, treePair] : subTrees)
            {
            std::unordered_map<TaxonMask,BranchMapping,TaxonMaskHash>::iterator it = branchMappings.find(mask);
            if (it != branchMappings.end())
                it->second.copyBranchLengths(treePair.trees[0], treePair.trees[1]);
            }
        }
}

double ParameterTree::lnPriorProbability(void) {
        
    Tree* t = fullTree.trees[0];
    Node* r = t->getRoot();
    
    // Every node but the root holds the length of one branch of the tree,
    // and every branch has the same truncated exponential prior.
    double lnP = 0.0;
    const std::vector<Node*>& dp = t->getPostOrder();
    for (Node* p : dp)
        {
        if (p != r)
            lnP += Probability::Exponential::lnPdf(brlenLambda, p->getBranchLength()) - lnProbLessMax;
        }
        
    return lnP;
}

/* Turn t, a copy of the full tree, into the tree for the taxa in taxonMask.
   The subtree is rooted at its taxon with the smallest index, like every
   tree (see Tree.hpp). Taxa that are not in the mask are removed, and an
   interior node left with one descendant is taken out, its branch added
   to the branch of that descendant. */
void ParameterTree::makeSubtree(Tree& t, const TaxonMask& taxonMask) {

    // 0. root the tree at the first taxon of the subtree
    Node* firstLeaf = nullptr;
    for (size_t i=0; i<canonicalTaxonList.size(); i++)
        {
        if (taxonMask.isSet(i) == true)
            {
            firstLeaf = t.getLeafIndexed(i);
            break;
            }
        }
    if (firstLeaf == nullptr)
        Msg::error("Could not find the first taxon of the subtree");
    t.rerootAtLeaf(firstLeaf);
    t.initializeDownPassSequence();

    // 1. mark all nodes that are part of the subtree
    t.setAllFlags(false);
    std::map<int,int> tipMap;
    for (size_t i=0, k=0; i<canonicalTaxonList.size(); i++)
        {
        if (taxonMask.isSet(i) == true)
            {
            Node* p = t.getLeafIndexed(i);
            if (p == nullptr)
                Msg::error("Could not find leaf to mark path to root");
            do
                {
                p->setFlag(true);
                p = p->getAncestor();
                } while (p != nullptr);
            tipMap.insert( std::make_pair(i,k) );
            k++;
            }
        }
        
    // 2. remove nodes that are not part of the subtree
    const std::vector<Node*>& dpseq1 = t.getPostOrder();
    for (Node* p : dpseq1)
        {
        if (p->getFlag() == false)
            {
            p->removeDescendants();
            Node* a = p->getAncestor();
            if (a != nullptr)
                a->removeDescendant(p);
            p->setAncestor(nullptr);
            }
        }
        
    // 3. remove superfluous nodes from the tree: an interior node with one
    //    descendant left. (The root is a tip, and keeps its one descendant.)
    for (Node* p : dpseq1)
        {
        if (p->getFlag() == true && p->getIsLeaf() == false)
            {
            if (p->numDescendants() == 1)
                {
                Node* d = p->getDescendant(0);
                if (d == nullptr)
                    Msg::error("Could not find first descendant");
                Node* a = p->getAncestor();
                if (a == nullptr)
                    Msg::error("Found an interior node without an ancestor when pruning taxa");
                d->setAncestor(a);
                a->removeDescendant(p);
                a->addDescendant(d);
                d->setBranchLength( d->getBranchLength() + p->getBranchLength() );
                p->removeDescendants();
                p->setAncestor(nullptr);
                }
            }
        }
        
    // 4. reinitialize down pass sequence
    t.initializeDownPassSequence();
    const std::vector<Node*>& dpseq2 = t.getPostOrder();
            
    // 5. reindex nodes
    int intIdx = static_cast<int>(taxonMask.getNumberSetBits());
    for (Node* p : dpseq2)
        {
        if (p->getIsLeaf() == true)
            {
            std::map<int,int>::iterator it = tipMap.find(p->getIndex());
            if (it == tipMap.end())
                Msg::error("Could not find tip index in tipMat for tip reindexing");
            p->setIndex(it->second);
            }
        else
            {
            p->setIndex(intIdx++);
            }
        }
        
    // 6. update the number of taxa and number of nodes
    t.numTaxa = 0;
    for (Node* p : dpseq2)
        {
        if (p->getIsLeaf() == true)
            t.numTaxa++;
        }
    if (t.numTaxa != taxonMask.getNumberSetBits())
        Msg::error("Inconsistency between the number of tips and number of set bits when pruning taxa");
}

void ParameterTree::print(void) {

    std::cout << "   Canonical tree" << std::endl;
    fullTree.trees[0]->print();
    int i = 0;
    for (auto& [key,val] : subTrees)
        {
        std::cout << "   Subtree " << ++i << ": " << maskString(key) << std::endl;
        val.trees[0]->print();
        }
}

void ParameterTree::restore(void) {

    // Called when MCMC proposal is rejected
    // Copy state from trees[1] back to trees[0] for all trees
    
    if (topologyChanged)
        {
        // Topology changed: do full restore from backup
        restoreTopology();
        topologyChanged = false;
        }
    else
        {
        // Only branch lengths changed: just copy branch lengths back
        const std::vector<Node*>& srcPostOrder = fullTree.trees[1]->getPostOrder();
        const std::vector<Node*>& dstPostOrder = fullTree.trees[0]->getPostOrder();
        for (size_t i=0; i<srcPostOrder.size(); i++)
            {
            Node* srcNode = srcPostOrder[i];
            Node* dstNode = dstPostOrder[i];
            dstNode->setBranchLength(srcNode->getBranchLength());
            }
        
        // restore subtree branch lengths
        for (auto& [mask, treePair] : subTrees)
            {
            std::unordered_map<TaxonMask,BranchMapping,TaxonMaskHash>::iterator it = branchMappings.find(mask);
            if (it != branchMappings.end())
                it->second.copyBranchLengths(treePair.trees[1], treePair.trees[0]);
            }
        }
}

void ParameterTree::restoreTopology(void) {

    // Full topology restore from trees[1] to trees[0]
    // Use the assignment operator which preserves the Tree object's address
    // while copying content, since other objects may cache Tree* pointers
    
    *fullTree.trees[0] = *fullTree.trees[1];
    
    // Reinitialize postOrder
    fullTree.trees[0]->initializeDownPassSequence();
    
    // For subtrees, also use assignment to preserve addresses
    for (auto& [mask, treePair] : subTrees)
        {
        *treePair.trees[0] = *treePair.trees[1];
        treePair.trees[0]->initializeDownPassSequence();
        }
    
    // Rebuild branch mappings since we restored topology
    initializeBranchMappings();
}

void ParameterTree::saveTopology(void) {

    // Full topology save from trees[0] to trees[1]
    // Use assignment operator to copy content
    
    *fullTree.trees[1] = *fullTree.trees[0];
    fullTree.trees[1]->initializeDownPassSequence();
    
    // For subtrees, after rebuildSubtrees() trees[0] has new structure.
    // We need trees[1] to match so restore will work correctly.
    // Since trees[1] addresses don't need to be preserved (nothing caches them),
    // we can delete and recreate, or use assignment if structure is compatible.
    
    for (auto& [mask, treePair] : subTrees)
        {
        // After rebuildSubtrees, trees[0] structure may differ from trees[1].
        // Delete old backup and create new one matching current state.
        delete treePair.trees[1];
        treePair.trees[1] = new Tree(*treePair.trees[0]);
        treePair.trees[1]->initializeDownPassSequence();
        }
}

void ParameterTree::setBranchLength(Node* p, double v) {

    // only modify trees[0] (the working copy)
    double delta = v - p->getBranchLength();
    
    // update full tree (trees[0])
    p->setBranchLength(v);
    
    // propagate to all subtrees (trees[0] only)
    for (auto& [mask, treePair] : subTrees)
        {
        std::unordered_map<TaxonMask,BranchMapping,TaxonMaskHash>::iterator it = branchMappings.find(mask);
        if (it != branchMappings.end())
            it->second.propagateChange(p, delta, treePair.trees[0]);
        }
}

size_t ParameterTree::taxonIndex(const std::string& tName) {

    for (size_t i=0, n=canonicalTaxonList.size(); i<n; i++)
        {
        if (tName == canonicalTaxonList[i])
            return i;
        }
    return canonicalTaxonList.size();
}
