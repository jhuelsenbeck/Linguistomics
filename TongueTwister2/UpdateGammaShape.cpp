#include <cmath>
#include "ParameterGammaShape.hpp"
#include "RandomVariable.hpp"
#include "UpdateGammaShape.hpp"



UpdateGammaShape::UpdateGammaShape(Model* m, RandomVariable* r, ParameterGammaShape* p) : Update(m, r), myParm(p) {

    updateInfo.resize(1);
    updateInfo[0].updateIdx = 0;
    updateInfo[0].updateName = getUpdateName();
    updateInfo[0].updateHash = hashUpdateName(getUpdateName());
    updateInfo[0].updateType = factor;
    updateInfo[0].tuningParameter = log(4.0);
}

void UpdateGammaShape::setDependants(void) {

    clearDependencyFlags();

    // The rate matrix does not change. The transition matrices do: the
    // matrix of a category on a branch is for the length of the branch
    // times the rate of the category, and every rate has changed.
    updatedParameter      = myParm;
    rateMatrixNeedsUpdate = false;
    allTiprobsNeedUpdate  = true;
    singleBranchChanged   = false;
}

double UpdateGammaShape::update(void) {

    const double tuning = updateInfo[0].tuningParameter;
    const double lnMin = std::log(ParameterGammaShape::minShape);
    const double lnMax = std::log(ParameterGammaShape::maxShape);

    const double oldAlpha = myParm->getShape();
    double x = std::log(oldAlpha) + tuning * (rng->uniformRv() - 0.5);

    // reflect at the limits until the value is between them
    while (x < lnMin || x > lnMax)
        {
        if (x < lnMin)
            x = 2.0 * lnMin - x;
        if (x > lnMax)
            x = 2.0 * lnMax - x;
        }
    double newAlpha = std::exp(x);
    if (newAlpha < ParameterGammaShape::minShape)
        newAlpha = ParameterGammaShape::minShape;
    if (newAlpha > ParameterGammaShape::maxShape)
        newAlpha = ParameterGammaShape::maxShape;

    myParm->setShape(newAlpha);
    setDependants();

    return std::log(newAlpha) - std::log(oldAlpha);
}

double UpdateGammaShape::update(double power) {

    if (rng->uniformRv() < priorSampleProb(power))
        return updateFromPrior();
    return update();
}

double UpdateGammaShape::updateFromPrior(void) {

    const double oldAlpha = myParm->getShape();
    const double newAlpha = myParm->drawFromPrior();

    const double lnForwardProposal = myParm->lnPriorProbability(newAlpha);
    const double lnReverseProposal = myParm->lnPriorProbability(oldAlpha);

    myParm->setShape(newAlpha);
    setDependants();

    return lnReverseProposal - lnForwardProposal;
}
