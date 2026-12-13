#include <cmath>
#include <cstdint>
#include <cstring>
#include "Alignment.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "ParameterAlignment.hpp"
#include "ParameterFrequencies.hpp"
#include "ParameterIndelRates.hpp"
#include "ParameterTree.hpp"
#include "TKF91BranchFactors.hpp"
#include "TKF91Chain.hpp"
#include "TransitionProbabilitiesGpu.hpp"
#include "Tree.hpp"


TKF91Chain::TKF91Chain(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f, const std::string& u) :
    tiProbs(tpc), myAlignment(a), myTree(t), myIndelRates(r), myFrequencies(f), user(u) {

    taxonMask = myAlignment->getTaxonMask();

    numStates = myAlignment->getNumStates();
    if (numStates == 0)
        Msg::error("Expecting at least one character state in " + user);
    equilibriumFrequencies.assign(numStates, 0.0);
    numCategories = tiProbs->getNumRateCategories();

    readTreeAndAlignment();

    // initializeTopology establishes numNodes, numTaxa and every derived size
    initializeTopology();
}

TKF91Chain::~TKF91Chain(void) {
}

void TKF91Chain::readTreeAndAlignment(void) {

    tree = myTree->getTree(taxonMask);
    if (tree == nullptr)
        Msg::error("Could not find the tree in " + user);
    alignment = myAlignment->getAlignment();
    if (alignment == nullptr)
        Msg::error("Could not find the alignment in " + user);
    numSegments = alignment->getNumSegments();
}

void TKF91Chain::buildChain(void) {

    initializeTopology();
    setBirthDeathProbabilities();
    setStationaryFrequencies();
    cacheTransitionMatrices();
    buildColumns();

    // silent events do not depend on the column, so their table is built once
    buildEventTable(0, silentColumn, silentEvents);
}

void TKF91Chain::initializeTopology(void) {

    const std::vector<Node*>& postOrder = tree->getPostOrder();

    numNodes = postOrder.size();
    if (numNodes == 0)
        Msg::error("Empty post-order traversal in " + user);

    // a state is a bitmask over post-order positions, so the tree must fit a uint64_t
    if (numNodes > maxNodes)
        Msg::error("The tree has " + std::to_string(numNodes) + " nodes, and " + user + " handles at most " +
                   std::to_string(maxNodes) + " nodes (" + std::to_string(maxNodes / 2) + " taxa)");

    poNode.assign(numNodes, nullptr);
    poLeft.assign(numNodes, -1);
    poRight.assign(numNodes, -1);
    poParent.assign(numNodes, -1);
    poSeqRow.assign(numNodes, -1);
    poIsLeaf.assign(numNodes, 0);
    poSubtreeSize.assign(numNodes, 0);
    poSubtree.assign(numNodes, 0);
    poDisjointLower.assign(numNodes, 0);
    poBranchLength.assign(numNodes, 0.0);
    poTiMatrix.assign(numNodes * numCategories, nullptr);

    // map each Node to its post-order position. Held as a member so the buckets
    // survive between evaluations; this runs on every likelihood call.
    std::unordered_map<const Node*,int>& position = nodePosition;
    position.clear();
    position.reserve(numNodes * 2);
    for (size_t i=0; i<numNodes; i++)
        {
        if (postOrder[i] == nullptr)
            Msg::error("Null node at post-order position " + std::to_string(i) + " in " + user);
        poNode[i] = postOrder[i];
        position[postOrder[i]] = (int)i;
        }

    size_t numRoots = 0;
    size_t numLeaves = 0;

    for (size_t i=0; i<numNodes; i++)
        {
        Node* p = poNode[i];

        if (p->getAncestor() == nullptr)
            numRoots++;
        else if (position.find(p->getAncestor()) == position.end())
            Msg::error("Node at post-order position " + std::to_string(i) +
                       " has an ancestor that is not in the traversal; the tree passed to " + user +
                       " is not a single connected tree");
        else
            poParent[i] = position[p->getAncestor()];
        poBranchLength[i] = p->getBranchLength();

        // A tip has a row in the alignment. The tree is rooted at a tip (see
        // Tree.hpp), so one tip, the root, also has a descendant: the root
        // sequence is observed. Here a "leaf" is a node with no descendants.
        const size_t numDescendants = p->numDescendants();
        if (p->getIsLeaf() == true)
            {
            numLeaves++;
            poSeqRow[i] = p->getIndex();
            }
        poIsLeaf[i] = (numDescendants == 0) ? 1 : 0;

        if (p->getIsLeaf() == true && numDescendants == 1 && p->getAncestor() == nullptr)
            {
            // the root tip: one descendant, held as the left one
            poLeft[i] = position[p->getDescendant(0)];
            }
        else if (p->getIsLeaf() == false && numDescendants == 2)
            {
            // children precede their parent in post-order, so they are already placed
            poLeft[i] = position[p->getDescendant(0)];
            poRight[i] = position[p->getDescendant(1)];
            }
        else if (!(p->getIsLeaf() == true && numDescendants == 0))
            {
            Msg::error("Node at post-order position " + std::to_string(i) +
                       " has " + std::to_string(numDescendants) +
                       " descendants; " + user + " expects a tree rooted at a tip, "
                       "in which every interior node has two descendants");
            }

        uint64_t m = ((uint64_t)1 << i);
        size_t sz = 1;
        if (poLeft[i] >= 0)
            {
            m |= poSubtree[poLeft[i]];
            sz += poSubtreeSize[poLeft[i]];
            }
        if (poRight[i] >= 0)
            {
            m |= poSubtree[poRight[i]];
            sz += poSubtreeSize[poRight[i]];
            }
        poSubtree[i] = m;
        poSubtreeSize[i] = sz;
        }

    if (numRoots != 1)
        Msg::error("Found " + std::to_string(numRoots) + " nodes without an ancestor in the tree "
                   "passed to " + user + "; expecting exactly one root");

    // The alignment supplies one row per leaf of THIS tree. If a subtree is being
    // scored, its alignment must have been reduced to match it.
    numTaxa = numLeaves;
    if (alignment->getNumTaxa() != numTaxa)
        Msg::error("The tree passed to " + user + " has " + std::to_string(numTaxa) +
                   " leaves but the alignment has " + std::to_string(alignment->getNumTaxa()) +
                   " rows (post-order length " + std::to_string(numNodes) +
                   ", Tree::getNumNodes() " + std::to_string(tree->getNumNodes()) + ")");

    if (poSeqRow[numNodes-1] < 0)
        Msg::error("The tree passed to " + user + " is not rooted at a tip");

    std::vector<int> seen(numTaxa, 0);
    for (size_t i=0; i<numNodes; i++)
        {
        if (postOrder[i]->getIsLeaf() == false)
            continue;
        const int row = poSeqRow[i];
        if (row < 0 || (size_t)row >= numTaxa)
            Msg::error("Leaf at post-order position " + std::to_string(i) + " has Node::index " +
                       std::to_string(row) + ", which is not a valid alignment row for a tree with " +
                       std::to_string(numTaxa) + " leaves. If this is a subtree, its leaves are "
                       "probably still carrying indices from the full taxon list.");
        if (seen[row] != 0)
            Msg::error("Alignment row " + std::to_string(row) +
                       " is claimed by more than one leaf in " + user);
        seen[row] = 1;
        }

    for (size_t r=0; r<numNodes; r++)
        {
        uint64_t m = 0;
        for (size_t k=0; k<r; k++)
            {
            const bool kBelowR = ((poSubtree[r] >> k) & 1) != 0;
            const bool rBelowK = ((poSubtree[k] >> r) & 1) != 0;
            if (kBelowR == false && rBelowK == false)
                m |= ((uint64_t)1 << k);
            }
        poDisjointLower[r] = m;
        }

    beta.resize(numNodes);
    birthProbability.resize(numNodes);
    extinctionProbability.resize(numNodes);
    homologousProbability.resize(numNodes);
    nonHomologousProbability.resize(numNodes);
    fWork.resize(numCategories * numNodes * numStates);
}

void TKF91Chain::cacheTransitionMatrices(void) {

    for (size_t i=0; i<numNodes; i++)
        {
        Node* p = poNode[i];
        for (size_t k=0; k<numCategories; k++)
            {
            if (p->getAncestor() != nullptr)
                {
                DoubleMatrix& tp = tiProbs->getTransitionProbability(p->getBranchLength(), k);
                poTiMatrix[i * numCategories + k] = tp.begin();
                }
            else
                {
                poTiMatrix[i * numCategories + k] = nullptr;
                }
            }
        }
}

void TKF91Chain::setBirthDeathProbabilities(void) {

    insertionRate = myIndelRates->getInsertionRate();
    deletionRate  = myIndelRates->getDeletionRate();

    const double lambda = insertionRate;
    const double mu     = deletionRate;

    // TKF91 requires lambda < mu for a finite equilibrium sequence length. Without
    // it beta and the root factors are meaningless rather than merely extreme.
    if (TKF91::isPositiveFinite(lambda) == false || TKF91::isNotFinite(mu) || !(mu > lambda))
        Msg::error("TKF91 requires 0 < lambda < mu");

    immortalProbability = 1.0;
    for (size_t i=0; i<numNodes; i++)
        {
        Node* p = poNode[i];
        // Root: tau = infinity by the stationarity assumption, so beta -> 1/mu,
        // giving B = lambda/mu, E = 1 and H = N = 0. The formulas, written so
        // that they keep their digits on short branches and when lambda is
        // close to mu, are in TKF91BranchFactors.hpp.
        TKF91::BranchFactors f;
        if (p->getAncestor() == nullptr)
            f = TKF91::rootFactors(lambda, mu);
        else
            f = TKF91::branchFactors(lambda, mu, p->getBranchLength());
        beta[i]                     = f.beta;
        birthProbability[i]         = f.birth;
        extinctionProbability[i]    = f.extinction;
        homologousProbability[i]    = f.homologous;
        nonHomologousProbability[i] = f.nonHomologous;
        // the immortal link prefactor of Theorem 1 runs over all nodes, root included
        immortalProbability *= f.oneMinusBirth;
        }
}

void TKF91Chain::setStationaryFrequencies(void) {

    if (myFrequencies == nullptr)
        {
        const double x = 1.0 / numStates;
        for (size_t i=0; i<numStates; i++)
            equilibriumFrequencies[i] = x;
        }
    else
        {
        std::vector<double>& x = myFrequencies->getFrequencies();
        if (x.size() != numStates)
            Msg::error("Stationary frequency vector has the wrong dimension in " + user);
        for (size_t i=0; i<numStates; i++)
            equilibriumFrequencies[i] = x[i];
        }
}

/* Turn the fixed alignment into one emission bitmask per column. Bits are
   post-order positions of the emitting tips (the root tip included). */
void TKF91Chain::buildColumns(void) {

    columnEmit.assign(numSegments, 0);

    for (size_t segment=0; segment<numSegments; segment++)
        {
        uint64_t emit = 0;
        for (size_t i=0; i<numNodes; i++)
            {
            if (poSeqRow[i] < 0)
                continue;
            const size_t charState = (size_t)(*alignment)(poSeqRow[i], segment);
            if (charState == numStates)
                continue;                       // gap
            if (charState > numStates)
                {
                Msg::error("Unrepresentable character state " + std::to_string(charState) +
                           " at alignment row " + std::to_string(poSeqRow[i]) +
                           ", column " + std::to_string(segment) +
                           " (ambiguity codes are not supported by " + user + ")");
                }
            emit |= ((uint64_t)1 << i);
            }

        if (emit == 0)
            Msg::error("All-gap column " + std::to_string(segment) + " in the alignment passed to " + user);

        columnEmit[segment] = emit;
        }
}

/* The sets of nodes at which a link born at r can be present, given the
   tips that have a residue in the column (emitMask). */
void TKF91Chain::enumerateAlivePatterns(int r, uint64_t emitMask, std::vector<uint64_t>& out) {

    out.clear();

    if (poIsLeaf[r])
        {
        // a leaf birth node is alive by definition, so it must be the emitting leaf
        if ((emitMask >> r) & 1)
            out.push_back((uint64_t)1 << r);
        return;
        }

    // The root is a tip with a descendant. Its sequence is observed, so a
    // link is alive there exactly when the column has a residue there. (No
    // silent event is born at the root.)
    if (poSeqRow[r] >= 0 && ((emitMask >> r) & 1) == 0)
        return;

    std::vector<uint64_t> lftOptions;
    std::vector<uint64_t> rhtOptions;

    for (int pass=0; pass<2; pass++)
        {
        const int c = (pass == 0) ? poLeft[r] : poRight[r];
        std::vector<uint64_t>& options = (pass == 0) ? lftOptions : rhtOptions;
        options.clear();

        if (c < 0)
            {
            options.push_back(0);               // the root tip has one descendant only
            continue;
            }

        const uint64_t needed = emitMask & poSubtree[c];
        if (needed == 0)
            options.push_back(0);               // the whole child subtree dies

        if (poIsLeaf[c])
            {
            if (needed != 0)
                options.push_back((uint64_t)1 << c);
            }
        else
            {
            std::vector<uint64_t> sub;
            enumerateAlivePatterns(c, emitMask, sub);
            for (uint64_t s : sub)
                options.push_back(s);
            }
        }

    const uint64_t rBit = ((uint64_t)1 << r);
    for (uint64_t l : lftOptions)
        {
        for (uint64_t h : rhtOptions)
            out.push_back(rBit | l | h);
        }
}

void TKF91Chain::peel(int r, uint64_t aliveMask, size_t column, size_t category) {

    const size_t n = numStates;
    const size_t lo = (size_t)r + 1 - poSubtreeSize[r];

    for (size_t i=lo; i<=(size_t)r; i++)
        {
        if (((aliveMask >> i) & 1) == 0)
            continue;

        double* const fi = fAt(category, i);

        if (poSeqRow[i] >= 0)
            {
            // f(tip)[alpha] = 1 for the observed character, 0 otherwise. For
            // the root tip this is then multiplied by the factor of its
            // descendant, below. (A silent event has no tips.)
            std::memset(fi, 0, n * sizeof(double));
            const size_t charState = (size_t)(*alignment)(poSeqRow[i], column);
            fi[charState] = 1.0;
            if (poIsLeaf[i])
                continue;
            }
        else
            {
            for (size_t a=0; a<n; a++)
                fi[a] = 1.0;
            }

        for (int pass=0; pass<2; pass++)
            {
            const int c = (pass == 0) ? poLeft[i] : poRight[i];
            if (c < 0)
                continue;                       // the root tip has one descendant only

            if (((aliveMask >> c) & 1) == 0)
                {
                // the child is labelled "-", contributing p(-|X^gamma) = E_c, and
                // everything below it is also "-", contributing p(-|-) = 1
                const double e = extinctionProbability[c];
                for (size_t a=0; a<n; a++)
                    fi[a] *= e;
                continue;
                }

            const double* const fc = fAt(category, (size_t)c);
            const double* const tp = tiMatrixAt(category, (size_t)c);
            const double hc = homologousProbability[c];
            const double nc = nonHomologousProbability[c];

            // sum_gamma ( H_c p_c(alpha->gamma) + N_c pi(gamma) ) f(c)[gamma].
            // The N part does not depend on alpha, so it is hoisted.
            double piDotF = 0.0;
            for (size_t g=0; g<n; g++)
                piDotF += equilibriumFrequencies[g] * fc[g];
            const double newTerm = nc * piDotF;

            for (size_t a=0; a<n; a++)
                {
                const double* const row = tp + a * n;   // row = from-state, column = to-state
                double dot = 0.0;
                for (size_t g=0; g<n; g++)
                    dot += row[g] * fc[g];
                fi[a] *= (hc * dot + newTerm);
                }
            }
        }
}

/* The weight of the event in which a link is born at r and is present at
   the nodes of aliveMask. With more than one rate category it is the
   average of the weights of the categories. */
double TKF91Chain::patternWeight(int r, uint64_t aliveMask, size_t column) {

    // A link that is present at one node only crosses no branch, so its
    // weight is the same for every category.
    const bool oneNode = ((aliveMask & (aliveMask - 1)) == 0);
    const size_t numPeels = (oneNode == true) ? 1 : numCategories;

    const size_t n = numStates;
    double total = 0.0;
    for (size_t k=0; k<numPeels; k++)
        {
        peel(r, aliveMask, column, k);

        // the birth itself: p(B^alpha|-) = B_r pi(alpha)
        const double* const fr = fAt(k, (size_t)r);
        for (size_t a=0; a<n; a++)
            total += equilibriumFrequencies[a] * fr[a];
        }
    if (numPeels > 1)
        total /= (double)numPeels;

    return birthProbability[r] * total;
}

void TKF91Chain::buildEventTable(uint64_t emitMask, size_t column, std::vector<TKF91Event>& out) {

    out.clear();

    for (size_t r=0; r<numNodes; r++)
        {
        if ((emitMask & ~poSubtree[r]) != 0)
            continue;                           // some emitting leaf lies outside subtree(r)

        enumerateAlivePatterns((int)r, emitMask, patternWork);

        for (uint64_t alive : patternWork)
            {
            const double w = patternWeight((int)r, alive, column);
            if (w == 0.0)
                continue;
            TKF91Event e;
            e.birthNode = (int)r;
            e.aliveMask = alive;
            e.clearMask = poSubtree[r] | poDisjointLower[r];
            e.weight    = w;
            e.column    = (column == silentColumn) ? -1 : (int)column;
            out.push_back(e);
            }
        }
}
