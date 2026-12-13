#include "Node.hpp"
#include "ParameterGammaShape.hpp"
#include "ParameterTree.hpp"
#include "TransitionProbabilities.hpp"
#include "Tree.hpp"



/* The length under which the matrix of rate category k is held for a
   branch of length v. The product goes through a volatile variable so
   that every caller gets the same double: the matrices are looked up by
   this value, and with -ffast-math the compiler may otherwise fold the
   multiplication into the arithmetic around it in different ways in
   different places. */
double TransitionProbabilities::categoryLength(double v, size_t k) const {

    if (gammaShape == nullptr)
        return v;
    volatile double x = v * gammaShape->getRate(k);
    return x;
}

void TransitionProbabilities::collectLengths(ParameterTree* treeParm, std::vector<double>& lengths) const {

    lengths.clear();
    const size_t numCategories = getNumRateCategories();
    std::vector<Tree*> allTrees;
    treeParm->getTrees(allTrees);
    for (Tree* t : allTrees)
        {
        const std::vector<Node*>& dp = t->getPostOrder();
        for (Node* p : dp)
            {
            if (p == t->getRoot())
                continue;
            for (size_t k=0; k<numCategories; k++)
                lengths.push_back( categoryLength(p->getBranchLength(), k) );
            }
        }
}

double TransitionProbabilities::getCategoryRate(size_t k) const {

    if (gammaShape == nullptr)
        return 1.0;
    return gammaShape->getRate(k);
}

size_t TransitionProbabilities::getNumRateCategories(void) const {

    if (gammaShape == nullptr)
        return 1;
    return gammaShape->getNumCategories();
}
