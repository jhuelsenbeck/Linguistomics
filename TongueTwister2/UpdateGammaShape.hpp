#ifndef UpdateGammaShape_hpp
#define UpdateGammaShape_hpp

#include "Update.hpp"
class Model;
class ParameterGammaShape;



/* Changes the shape parameter, alpha, of the gamma distribution of
   substitution rates. The new value is the old one times a random factor.
   A value that falls outside the limits of the parameter is reflected
   back, on the scale of log alpha, so the log of the Hastings ratio is
   log(new alpha / old alpha) in every case. */
class UpdateGammaShape : public Update {

    public:
                                    UpdateGammaShape(void) = delete;
                                    UpdateGammaShape(Model* m, RandomVariable* r, ParameterGammaShape* p);
        double                      getTuningParameter(void) { return updateInfo[0].tuningParameter; }
        size_t                      getUpdateIdx(void) { return 0; }
        uint64_t                    getUpdateId(void) { return updateInfo[0].updateHash; }
        UpdateType                  getUpdateType(void) { return updateInfo[0].updateType;}
        std::string                 getUpdateName(void) { return "Gamma Shape Update"; }
        std::string                 parameterType(void) { return "ParameterGammaShape"; }
        void                        setDependants(void);
        double                      update(void);
        double                      update(double power);
        double                      updateFromPrior(void);

    private:
        ParameterGammaShape*        myParm;
};

#endif
