#ifndef ParameterIndelRates_hpp
#define ParameterIndelRates_hpp

#include "Parameter.hpp"
class Model;



class ParameterIndelRates : public Parameter {

    public:
                    ParameterIndelRates(void) = delete;
                    // ordered: the insertion rate is less than the deletion rate, as TKF91 needs.
                    // Under the Poisson Indel Process the two rates are free.
                    ParameterIndelRates(Model* m, RandomVariable* r, std::string n, double lamLam, double muLam, bool ordered = true);
        bool        getIsOrdered(void) { return isOrdered; }
        double      getDeletionLambda(void) { return deletionLambda; }
        double      getDeletionRate(void) { return deletionRate[0]; }
        double      getInsertionLambda(void) { return insertionLambda; }
        double      getInsertionRate(void) { return insertionRate[0]; }
        void        keep(void);
        double      lnPriorProbability(void);
        double      lnPriorProbability(double lambda, double mu);
        void        print(void);
        void        restore(void);
        void        setDeletionRate(double x) { deletionRate[0] = x; }
        void        setInsertionRate(double x) { insertionRate[0] = x; }
        
    protected:
                    // current values accessed during likelihood calculation
        double      insertionRate[2];      // 16 bytes
        double      deletionRate[2];       // 16 bytes
        
                    // exponential parameter values for prior calculation
        double      insertionLambda;       // 8 bytes
        double      deletionLambda;        // 8 bytes
        bool        isOrdered;
};

#endif
