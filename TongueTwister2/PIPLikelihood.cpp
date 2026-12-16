#include <cmath>
#include "Alignment.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "ParameterAlignment.hpp"
#include "ParameterFrequencies.hpp"
#include "ParameterIndelRates.hpp"
#include "ParameterTree.hpp"
#include "PIPLikelihood.hpp"
#include "TKF91Chain.hpp"
#include "TransitionProbabilities.hpp"
#include "Tree.hpp"


PIPLikelihood::PIPLikelihood(TransitionProbabilities* tpc, ParameterAlignment* a, ParameterTree* t, ParameterIndelRates* r, ParameterFrequencies* f) :
    tiProbs(tpc), myAlignment(a), myTree(t), myIndelRates(r), myFrequencies(f) {

    taxonMask = myAlignment->getTaxonMask();
    numStates = myAlignment->getNumStates();
    if (numStates == 0)
        Msg::error("Expecting at least one character state in the PIP calculator");
    numCategories = tiProbs->getNumRateCategories();
    equilibriumFrequencies.assign(numStates, 1.0 / numStates);
    tree = nullptr;
    alignment = nullptr;
    numNodes = 0;
    numSegments = 0;
    nu = 0.0;
    emptyColumn = 0.0;
}

PIPLikelihood::~PIPLikelihood(void) {
}

/* The present tree of the word, in post-order. */
void PIPLikelihood::readTree(void) {

    const std::vector<Node*>& postOrder = tree->getPostOrder();
    numNodes = postOrder.size();
    if (numNodes == 0)
        Msg::error("Empty post-order traversal in the PIP calculator");

    poNode.assign(numNodes, nullptr);
    poLeft.assign(numNodes, -1);
    poRight.assign(numNodes, -1);
    poSeqRow.assign(numNodes, -1);
    poBranchLength.assign(numNodes, 0.0);
    nodePosition.clear();
    nodePosition.reserve(numNodes * 2);
    for (size_t i=0; i<numNodes; i++)
        {
        poNode[i] = postOrder[i];
        nodePosition[postOrder[i]] = (int)i;
        }

    size_t numTips = 0;
    for (size_t i=0; i<numNodes; i++)
        {
        Node* p = poNode[i];
        const size_t numDescendants = p->numDescendants();
        if (p->getAncestor() == nullptr && i != numNodes - 1)
            Msg::error("The root is not the last node of the traversal in the PIP calculator");
        poBranchLength[i] = (p->getAncestor() == nullptr) ? 0.0 : p->getBranchLength();
        if (p->getIsLeaf() == true)
            {
            poSeqRow[i] = p->getIndex();
            numTips++;
            }
        // (descendants come before their ancestor in the traversal)
        if (numDescendants >= 1)
            poLeft[i] = nodePosition[p->getDescendant(0)];
        if (numDescendants == 2)
            poRight[i] = nodePosition[p->getDescendant(1)];
        if (numDescendants > 2 || (p->getIsLeaf() == false && numDescendants != 2) ||
            (p->getIsLeaf() == true && numDescendants == 1 && p->getAncestor() != nullptr))
            Msg::error("The PIP calculator expects a tree rooted at a tip, in which every interior node has two descendants");
        }
    if (poNode[numNodes-1]->getAncestor() != nullptr || poSeqRow[numNodes-1] < 0)
        Msg::error("The tree passed to the PIP calculator is not rooted at a tip");
    if (alignment->getNumTaxa() != numTips)
        Msg::error("The tree passed to the PIP calculator has " + std::to_string(numTips) + " tips but the alignment has " +
                   std::to_string(alignment->getNumTaxa()) + " rows");
    for (size_t i=0; i<numNodes; i++)
        {
        if (poSeqRow[i] >= (int)numTips)
            Msg::error("A tip of the tree passed to the PIP calculator has no row in the alignment");
        }

    survival.resize(numNodes);
    iotaBeta.resize(numNodes);
    noResidueBelow.resize(numNodes);
    residuesBelow.resize(numNodes);
    tipState.resize(numNodes);
    partials.resize(numNodes * numStates);
    lnScale.resize(numNodes);
}

/* What depends on the tree and the two rates and not on the column: for
   every branch the probability of survival and of insertion, and the
   probability p0 of a column with no residue. */
void PIPLikelihood::setBranchFactors(void) {

    const double lambda = myIndelRates->getInsertionRate();
    const double mu     = myIndelRates->getDeletionRate();
    if (TKF91::isPositiveFinite(lambda) == false || TKF91::isPositiveFinite(mu) == false)
        Msg::error("PIP requires an insertion rate and a deletion rate greater than zero");

    if (myFrequencies != nullptr)
        {
        std::vector<double>& x = myFrequencies->getFrequencies();
        if (x.size() != numStates)
            Msg::error("Stationary frequency vector has the wrong dimension in the PIP calculator");
        for (size_t s=0; s<numStates; s++)
            equilibriumFrequencies[s] = x[s];
        }

    double treeLength = 0.0;
    for (size_t i=0; i+1<numNodes; i++)
        treeLength += poBranchLength[i];
    const double weight = treeLength + 1.0 / mu;
    nu = lambda * weight;

    emptyColumn = 0.0;
    const size_t root = numNodes - 1;
    for (size_t i=0; i<numNodes; i++)
        {
        // a character at this node leaves no residue below it: never at a tip
        double none = 0.0;
        if (poSeqRow[i] < 0)
            none = noResidueBelow[poLeft[i]] * noResidueBelow[poRight[i]];

        if (i == root)
            {
            survival[i] = 1.0;
            iotaBeta[i] = (1.0 / mu) / weight;
            noResidueBelow[i] = none;
            emptyColumn += iotaBeta[i] * none;
            continue;
            }

        const double x = mu * poBranchLength[i];
        const double dead = -std::expm1(-x);                // 1 - exp(-mu b)
        survival[i] = 1.0 - dead;
        // beta = (1 - exp(-mu b)) / (mu b), which is 1 - x/2 + ... on a very short branch
        const double beta = (x > 1.0e-8) ? dead / x : 1.0 - 0.5 * x;
        const double iota = poBranchLength[i] / weight;
        iotaBeta[i] = iota * beta;
        noResidueBelow[i] = dead + survival[i] * none;
        // inserted on this branch: deleted before the node, or there and without a residue below
        emptyColumn += iota * (1.0 - beta) + iotaBeta[i] * none;
        }
}

/* The residues of the column at and below every node, and the states
   at the tips. Returns the number of residues of the column. */
int PIPLikelihood::readColumn(size_t column) {

    const size_t n = numStates;

    int numResidues = 0;
    for (size_t i=0; i<numNodes; i++)
        {
        int count = 0;
        tipState[i] = -1;
        if (poSeqRow[i] >= 0)
            {
            const size_t charState = (size_t)(*alignment)(poSeqRow[i], column);
            if (charState > n)
                Msg::error("Unrepresentable character state " + std::to_string(charState) + " in the PIP calculator (ambiguity codes are not supported)");
            if (charState < n)
                {
                tipState[i] = (int)charState;
                count = 1;
                numResidues++;
                }
            }
        if (poLeft[i] >= 0)
            count += residuesBelow[poLeft[i]];
        if (poRight[i] >= 0)
            count += residuesBelow[poRight[i]];
        residuesBelow[i] = count;
        }
    if (numResidues == 0)
        Msg::error("All-gap column " + std::to_string(column) + " in the alignment passed to the PIP calculator");

    return numResidues;
}

/* One pass up the tree for the rate category k: the partials of every
   node with a residue at or below it, and a term for every node above
   which the character can have been inserted. */
void PIPLikelihood::upwardPass(size_t k, int numResidues) {

    const size_t n = numStates;
    const size_t root = numNodes - 1;

    for (size_t i=0; i<numNodes; i++)
        {
        if (residuesBelow[i] == 0)
            continue;                       // its branch counts as noResidueBelow
        lnScale[i] = 0.0;
        double* const li = partialAt(i);

        if (poLeft[i] < 0)
            {
            // a tip with a residue and no descendant
            for (size_t a=0; a<n; a++)
                li[a] = 0.0;
            li[tipState[i]] = 1.0;
            }
        else
            {
            for (size_t a=0; a<n; a++)
                li[a] = 1.0;
            for (int pass=0; pass<2; pass++)
                {
                const int c = (pass == 0) ? poLeft[i] : poRight[i];
                if (c < 0)
                    continue;               // the root tip has one descendant
                if (residuesBelow[c] == 0)
                    {
                    const double q = noResidueBelow[c];
                    for (size_t a=0; a<n; a++)
                        li[a] *= q;
                    continue;
                    }
                // the character is still there at the descendant (a residue below it needs that)
                const double* const tp = tiProbs->getTransitionProbability(poBranchLength[c], k).begin();
                const double sc = survival[c];
                if (poLeft[c] < 0)
                    {
                    const size_t g = (size_t)tipState[c];
                    for (size_t a=0; a<n; a++)
                        li[a] *= sc * tp[a * n + g];
                    }
                else
                    {
                    const double* const lc = partialAt((size_t)c);
                    for (size_t a=0; a<n; a++)
                        {
                        const double* const row = tp + a * n;   // row = from-state, column = to-state
                        double dot = 0.0;
                        for (size_t g=0; g<n; g++)
                            dot += row[g] * lc[g];
                        li[a] *= sc * dot;
                        }
                    lnScale[i] += lnScale[c];
                    }
                }
            if (i == root)
                {
                // the root is a tip: the character there has the state that is seen, or the root shows no residue
                const int seen = tipState[i];
                for (size_t a=0; a<n; a++)
                    {
                    if ((int)a != seen)
                        li[a] = 0.0;
                    }
                }
            }

        // keep the partials away from zero on large trees
        double biggest = 0.0;
        for (size_t a=0; a<n; a++)
            {
            if (li[a] > biggest)
                biggest = li[a];
            }
        if (biggest > 0.0 && biggest < smallPartial)
            {
            const double inv = 1.0 / biggest;
            for (size_t a=0; a<n; a++)
                li[a] *= inv;
            lnScale[i] += std::log(biggest);
            }

        // a node with every residue of the column at or below it is a place the character can have been inserted above
        if (residuesBelow[i] == numResidues)
            {
            double sum = 0.0;
            for (size_t a=0; a<n; a++)
                sum += equilibriumFrequencies[a] * li[a];
            if (sum > 0.0)
                {
                termValue.push_back(iotaBeta[i] * sum);
                termLnScale.push_back(lnScale[i]);
                termNode.push_back((int)i);
                termCategory.push_back((int)k);
                }
            }
        }
}

/* p(c) for one column: the average over the rate categories. */
double PIPLikelihood::columnProbability(size_t column) {

    const int numResidues = readColumn(column);

    termValue.clear();
    termLnScale.clear();
    termNode.clear();
    termCategory.clear();
    for (size_t k=0; k<numCategories; k++)
        upwardPass(k, numResidues);

    if (termValue.empty())
        return 0.0;
    // (the terms have their own scales, which are zero except on large trees)
    double top = termLnScale[0];
    for (size_t j=1; j<termLnScale.size(); j++)
        {
        if (termLnScale[j] > top)
            top = termLnScale[j];
        }
    double total = 0.0;
    for (size_t j=0; j<termValue.size(); j++)
        total += termValue[j] * std::exp(termLnScale[j] - top);
    lnScale[0] = top;       // (handed back to computeLnLikelihood with the value)
    return total / (double)numCategories;
}

double PIPLikelihood::computeLnLikelihood(void) {

    tree = myTree->getTree(taxonMask);
    if (tree == nullptr)
        Msg::error("Could not find the tree in the PIP calculator");
    alignment = myAlignment->getAlignment();
    if (alignment == nullptr)
        Msg::error("Could not find the alignment in the PIP calculator");
    numSegments = alignment->getNumSegments();

    readTree();
    setBranchFactors();

    // the number of columns: Poisson with mean nu (1 - p0)
    double lnL = -nu * (1.0 - emptyColumn) + (double)numSegments * std::log(nu) - std::lgamma((double)numSegments + 1.0);
    for (size_t column=0; column<numSegments; column++)
        {
        const double p = columnProbability(column);
        if (TKF91::isPositiveFinite(p) == false)
            return impossibleLnLikelihood;
        lnL += std::log(p) + lnScale[0];
        }
    if (TKF91::isNotFinite(lnL))
        return impossibleLnLikelihood;
    return lnL;
}
