#include "CtmcAccelerated.hpp"
#include "MathCacheAccelerated.hpp"
#include "RateMatrix.hpp"
#include "Msg.hpp"
#include <cmath>
#include <vector>



CtmcAccelerated::CtmcAccelerated(size_t ns, RateMatrix* r) : Ctmc(ns), rateMatrix(r) {

}

CtmcAccelerated::~CtmcAccelerated(void) {

}

MathCache* CtmcAccelerated::allocateMathCache(void) {

    return new MathCacheAccelerated;
}

void CtmcAccelerated::computeTransitionProbs(double branchLength, DoubleMatrix* output, MathCache* cache) const {

    if (branchLength < 0.0)
        Msg::error("Cannot compute transition probabilities for negative branch length: " + std::to_string(branchLength));
    
    // The rate matrix is time reversible, so the probabilities come from
    // its eigen system (see RateMatrix.hpp). When the eigen system cannot
    // be used (very unequal frequencies), or its result fails the check of
    // the row sums, the matrix exponential is computed by the Pade method.
    if (rateMatrix->eigenSystemIsUsable() == true)
        {
        static thread_local std::vector<double> work;
        if (rateMatrix->computeTransitionProbabilities(branchLength, output->begin(), work) == true)
            return;
        }
    RateMatrix::countNotFromEigenSystem();

    MathCacheAccelerated* accCache = static_cast<MathCacheAccelerated*>(cache);
    DoubleMatrix& Q = rateMatrix->getQ();
    
    accCache->computeMatrixExponential(Q, branchLength, *output);
    
#   if defined(CHECK_TIPROBS)
    if (checkTransitionProbabilities(output, 0.00001) == false)
        Msg::error("Problem calculating transition probabilities");
#   endif
}

bool CtmcAccelerated::computesQuickly(void) const {

    return rateMatrix->eigenSystemIsUsable();
}

const double* CtmcAccelerated::getQData(void) const {

    return rateMatrix->getQ().begin();
}
