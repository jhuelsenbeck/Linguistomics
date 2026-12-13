#ifndef TransitionProbabilities_hpp
#define TransitionProbabilities_hpp

#include <cstddef>
#include <vector>
#include "Container.hpp"
class ParameterGammaShape;
class ParameterTree;



/* Abstract base class for transition probability management.
   Allows switching between different compute backends (CPU threaded,
   CPU batched with Accelerate, GPU batched) at runtime.

   A transition matrix is held under a length. Without rate variation the
   length is the length of a branch. With gamma-distributed rates
   (ParameterGammaShape) a branch has one matrix for each rate category,
   held under the length of the branch times the rate of the category:
   categoryLength(v, k). */
class TransitionProbabilities {

    public:
        virtual                            ~TransitionProbabilities(void) = default;
        
                                            // lookup transition matrix by branch length
        virtual DoubleMatrix*               find(double branchLength) = 0;
        virtual DoubleMatrix&               getTransitionProbability(double v) = 0;

                                            // rate categories (one category, of rate one, without rate variation)
        size_t                              getNumRateCategories(void) const;
        double                              getCategoryRate(size_t k) const;
        ParameterGammaShape*                getGammaShape(void) const { return gammaShape; }
        double                              categoryLength(double v, size_t k) const;
        DoubleMatrix&                       getTransitionProbability(double v, size_t k) { return getTransitionProbability(categoryLength(v, k)); }
        
                                            // MCMC cycle management
        virtual void                        keep(void) = 0;
        virtual void                        restore(void) = 0;
        
                                            // update methods 
        virtual void                        updateBranch(void) = 0;
        virtual void                        updateAllBranches(void) = 0;
        virtual void                        rebuildFromTree(void) = 0;
        
                                            // diagnostics
        virtual void                        print(void) const = 0;

    protected:
        explicit                            TransitionProbabilities(ParameterGammaShape* g) : gammaShape(g) { }
                                            // the lengths a matrix is needed for: every branch of the full
                                            // tree and of the trees of the words, for every rate category
        void                                collectLengths(ParameterTree* treeParm, std::vector<double>& lengths) const;

        ParameterGammaShape*                gammaShape;     // nullptr when there is no rate variation
};

#endif
