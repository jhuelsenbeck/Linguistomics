#include <cmath>
#include <limits>
#include "Model.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "ParameterTree.hpp"
#include "RandomVariable.hpp"
#include "Tree.hpp"
#include "UpdateTopology.hpp"



UpdateTopology::UpdateTopology(Model* m, RandomVariable* r, ParameterTree* p) : Update(m, r), myParm(p) {

    updateInfo.resize(1);
    updateInfo[0].updateIdx = 0;
    updateInfo[0].updateName = getUpdateName();
    updateInfo[0].updateHash = hashUpdateName(getUpdateName());
    updateInfo[0].updateType = factor;
    updateInfo[0].tuningParameter = 2.0 * log(2.0);
    
    maxBrlen = myParm->getMaximumBrlen();
    setDependants();
}

/* Nearest-neighbor interchange across the branch between u and its
   ancestor v: the descendant fromU of u and the descendant fromV of v
   change places. Each keeps its own branch length. */
void UpdateTopology::interchange(Node* u, Node* v, Node* fromU, Node* fromV) {

    u->removeDescendant(fromU);
    v->removeDescendant(fromV);
    u->addDescendant(fromV);
    v->addDescendant(fromU);
    fromU->setAncestor(v);
    fromV->setAncestor(u);
}

/* Choose one of the interior branches of the tree at random, each with the
   same probability, and return the node below it. A branch is interior
   when the nodes at both of its ends are interior nodes. The tree is
   rooted at a tip, so these are the branches above the interior nodes
   whose ancestor is not the root. A tree of n taxa has n-3 of them. */
Node* UpdateTopology::randomlyChooseInternalBranch(Tree* t) {

    const std::vector<Node*>& dpseq = t->getPostOrder();
    size_t n = dpseq.size();
    Node* rootNode = t->getRoot();
    Node* p = nullptr;
    while (p == nullptr)
        {
        p = dpseq[static_cast<size_t>(rng->uniformRv() * n)];
        if (p == rootNode || p->numDescendants() != 2 || p->getAncestor() == rootNode)
            p = nullptr;
        }
    return p;
}

void UpdateTopology::setDependants(void) {

    clearDependencyFlags();
    
    updatedParameter      = myParm;
    rateMatrixNeedsUpdate = false;
    allTiprobsNeedUpdate  = true;   // topology/branch changes require full recomputation
    singleBranchChanged   = false;
}

/* The other descendant of the ancestor of p. */
Node* UpdateTopology::sibling(Node* p) {

    Node* v = p->getAncestor();
    for (size_t i=0; i<v->numDescendants(); i++)
        {
        if (v->getDescendant(i) != p)
            return v->getDescendant(i);
        }
    Msg::error("Could not find the sibling of a node in the LOCAL update");
    return nullptr;
}

double UpdateTopology::update(void) {

    // LOCAL algorithm without molecular clock
    // Larget, B. and Simon, D. L. 1999. Markov chain Monte Carlo algorithms for 
    //   the Bayesian analysis of phylogenetic trees. Mol. Biol. Evol. 16:750-759.
    // The Hastings ratio (m*/m)^3 is from
    // Holder, M. T., P. O. Lewis, D. L. Swofford, and B. Larget. 2005. Hastings
    //   ratio of the LOCAL proposal used in Bayesian phylogenetics. Syst. Biol.
    //   54:961-965.
    
    setDependants();
    
    Tree* t = myParm->getTree();
    if (t->getNumTaxa() <= 3)
        Msg::error("Can only update topology on trees with more than three taxa");
            
    // Choose an interior branch. Its lower end is u and its upper end is v.
    // Each end has two more neighbors: u has its two descendants, and v has
    // its other descendant (s) and its ancestor.
    Node* u = randomlyChooseInternalBranch(t);
    Node* v = u->getAncestor();
    Node* s = sibling(u);
    
    // Choose a neighbor of u (a; the other one is b) and a neighbor of v (c).
    // The move works on the path a - u - v - c, which has three branches.
    Node* a = u->getDescendant(0);
    Node* b = u->getDescendant(1);
    if (rng->uniformRv() < 0.5)
        std::swap(a, b);
    bool cIsAncestor = (rng->uniformRv() < 0.5);
    
    // The length of a branch is held by the node below it, so the three
    // branches of the path are held by a, by u, and by s (when c is s) or
    // by v (when c is the ancestor of v).
    Node* third = (cIsAncestor == true) ? v : s;
            
    // Current distances along the path, measured from a
    // x = distance to u
    // y = distance to v
    // m = distance to c (the length of the path)
    double x = a->getBranchLength();
    double y = x + u->getBranchLength();
    double m = y + third->getBranchLength();
    
    // propose new total path length: m* = m × exp(λ(U₁ - 0.5))
    double mStar = m * exp(updateInfo[0].tuningParameter * (rng->uniformRv() - 0.5));
    
    // Propose new node positions
    // Choose to move u or v with equal probability
    double xStar, yStar;
    bool moveU = (rng->uniformRv() < 0.5);
    double U2 = rng->uniformRv();
    if (moveU)
        {
        // u moves to random position, v's relative position preserved
        xStar = U2 * mStar;
        yStar = y * (mStar / m);
        }
    else
        {
        // v moves to random position, u's relative position preserved
        xStar = x * (mStar / m);
        yStar = U2 * mStar;
        }
    
    // The topology changes when u and v pass each other on the path. Then
    // the node next to a is the one that carries the other neighbor of v,
    // and the node next to c is the one that carries b.
    bool topologyChanges = (xStar > yStar);
    double nearStar = (topologyChanges == false) ? xStar : yStar;
    double farStar  = (topologyChanges == false) ? yStar : xStar;
    
    // new lengths of the three branches of the path, from a to c
    double newALen     = nearStar;
    double newULen     = farStar - nearStar;
    double newThirdLen = mStar - farStar;
    
    // A branch length outside (0, maximum) has prior probability zero. The
    // proposal is rejected and the tree is left as it is.
    if (!(newALen > 0.0) || !(newULen > 0.0) || !(newThirdLen > 0.0) ||
        newALen > maxBrlen || newULen > maxBrlen || newThirdLen > maxBrlen)
        return -std::numeric_limits<double>::infinity();
    
    // apply changes
    if (topologyChanges == true)
        {
        // Mark that topology is changing (for proper backup/restore)
        myParm->setTopologyChanged(true);
        
        // In the rooted tree u stays below v. When c is s, the new path is
        // a - v - u - s: a and s change places. When c is the ancestor of
        // v, the new path is a - u - v - c with s on u and b on v: b and s
        // change places. In both cases a, u and the third node still hold
        // the three branches of the path, in order.
        if (cIsAncestor == false)
            interchange(u, v, a, s);
        else
            interchange(u, v, b, s);
        
        // Put the descendants in their standard order again, and make the
        // trees of the words that lack taxa again from the new full tree
        myParm->applyNniToSubtrees();
        
        // Rebuild branch mappings since topology changed
        myParm->initializeBranchMappings();
        }
    
    // update branch lengths (propagates to subtrees via mappings)
    myParm->setBranchLength(a, newALen);
    myParm->setBranchLength(u, newULen);
    myParm->setBranchLength(third, newThirdLen);
    
    // Hastings ratio = (m*/m)^3
    return 3.0 * log(mStar / m);
}

double UpdateTopology::update(double power) {

    if (rng->uniformRv() < priorSampleProb(power))
        return updateFromPrior();
    return update();
}

/* A move that leaves the prior unchanged: a nearest-neighbor interchange
   across an interior branch chosen at random, with every branch length
   kept. The prior is the same for every topology and the branch lengths
   are independent with the same distribution, so the prior ratio is one,
   and the move is as likely as its reverse, so the proposal ratio is one. */
double UpdateTopology::updateFromPrior(void) {

    setDependants();
    
    Tree* t = myParm->getTree();
    if (t->getNumTaxa() <= 3)
        Msg::error("Can only update topology on trees with more than three taxa");
        
    Node* u = randomlyChooseInternalBranch(t);
    Node* v = u->getAncestor();
    Node* s = sibling(u);
    Node* a = u->getDescendant( (rng->uniformRv() < 0.5) ? 0 : 1 );
    
    myParm->setTopologyChanged(true);
    interchange(u, v, a, s);
    myParm->applyNniToSubtrees();
    myParm->initializeBranchMappings();
    
    return 0.0;
}
