#ifndef ParameterGammaShape_hpp
#define ParameterGammaShape_hpp

#include <vector>
#include "Parameter.hpp"
class Model;



/* The shape parameter, alpha, of the gamma distribution of substitution
   rates across the columns of an alignment (Yang 1994). The distribution
   has mean one, so its shape and its rate parameter are both alpha. It is
   cut into categories of equal probability, and each category has the
   mean rate of its part of the distribution, so the rates of the
   categories also have mean one.

   A column of an alignment has the rate of one category, each category
   with the same probability. The rate multiplies the substitution rate
   only: the insertion and deletion rates are the same for every column.

   The prior on alpha is exponential, kept between minShape and maxShape. */
class ParameterGammaShape : public Parameter {

    public:
                                    ParameterGammaShape(void) = delete;
                                    ParameterGammaShape(Model* m, RandomVariable* r, std::string n, size_t numCategories, double priorRate);
        size_t                      getNumCategories(void) const { return numCategories; }
        double                      getPriorRate(void) const { return priorRate; }
        double                      getRate(size_t k) const { return rates[0][k]; }
        const std::vector<double>&  getRates(void) const { return rates[0]; }
        double                      getShape(void) const { return shape[0]; }
        void                        keep(void);
        double                      lnPriorProbability(void);
        double                      lnPriorProbability(double alpha);
        void                        print(void);
        void                        restore(void);
        double                      drawFromPrior(void);
        void                        setShape(double alpha);

        static constexpr double     minShape = 0.05;
        static constexpr double     maxShape = 100.0;

    protected:
        size_t                      numCategories;
        double                      priorRate;      // rate of the exponential prior
        double                      shape[2];       // current value and the value to go back to
        std::vector<double>         rates[2];       // the rates of the categories, for each of the two
};

#endif
