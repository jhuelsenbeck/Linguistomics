#include <cmath>
#include <iomanip>
#include <iostream>
#include "Msg.hpp"
#include "ParameterGammaShape.hpp"
#include "Probability.hpp"
#include "RandomVariable.hpp"



ParameterGammaShape::ParameterGammaShape(Model* m, RandomVariable* r, std::string n, size_t nc, double pr) :
    Parameter(m, r, n), numCategories(nc), priorRate(pr) {

    if (numCategories < 2)
        Msg::error("Expecting at least two categories for the gamma distribution of rates");
    if (!(priorRate > 0.0))
        Msg::error("The rate of the prior on the gamma shape parameter must be positive");

    setShape(drawFromPrior());
    keep();
}

/* A value from the prior: exponential with rate priorRate, kept between
   minShape and maxShape. Drawn by inverting the distribution function. */
double ParameterGammaShape::drawFromPrior(void) {

    const double lo = std::exp(-priorRate * minShape);
    const double hi = std::exp(-priorRate * maxShape);
    const double u = rng->uniformRv();
    double alpha = -std::log(lo - u * (lo - hi)) / priorRate;
    if (alpha < minShape)
        alpha = minShape;
    if (alpha > maxShape)
        alpha = maxShape;
    return alpha;
}

void ParameterGammaShape::keep(void) {

    shape[1] = shape[0];
    rates[1] = rates[0];
}

double ParameterGammaShape::lnPriorProbability(void) {

    return lnPriorProbability(shape[0]);
}

double ParameterGammaShape::lnPriorProbability(double alpha) {

    return std::log(priorRate) - priorRate * alpha -
           std::log(std::exp(-priorRate * minShape) - std::exp(-priorRate * maxShape));
}

void ParameterGammaShape::print(void) {

    std::cout << "Gamma shape = " << std::fixed << std::setprecision(6) << shape[0] << ", rates =";
    for (double x : rates[0])
        std::cout << " " << x;
    std::cout << std::endl;
}

void ParameterGammaShape::restore(void) {

    shape[0] = shape[1];
    rates[0] = rates[1];
}

/* Set alpha and work out the rates of the categories. */
void ParameterGammaShape::setShape(double alpha) {

    if (!(alpha >= minShape && alpha <= maxShape))
        Msg::error("The gamma shape parameter must be between " + std::to_string(minShape) + " and " + std::to_string(maxShape));
    shape[0] = alpha;
    Probability::Gamma::discretization(rates[0], alpha, alpha, numCategories, false);
}
