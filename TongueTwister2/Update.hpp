#ifndef Update_hpp
#define Update_hpp

#include <string>
#include <vector>
class Model;
class Parameter;
class RandomVariable;
enum UpdateType { undef, window, probability, simplex, factor };

struct UpdateParameters {

    size_t      updateIdx;
    std::string updateName;
    uint64_t    updateHash;
    UpdateType  updateType;
    double      tuningParameter;
};


class Update {

    public:
                                        Update(void) = delete;
                                        Update(Model* m, RandomVariable* r);
        virtual                        ~Update(void) { }
        
        virtual double                  getTuningParameter(void) = 0;      
                                        // accessors for dependency flags
        Parameter*                      getUpdatedParameter(void) { return updatedParameter; }
        virtual size_t                  getUpdateIdx(void) = 0;
        virtual uint64_t                getUpdateId(void) = 0;
        virtual UpdateType              getUpdateType(void) = 0;
        void                            setUpdateTuningParameter(size_t idx, double x) { updateInfo[idx].tuningParameter = x; }
        bool                            getRateMatrixNeedsUpdate(void) { return rateMatrixNeedsUpdate; }
        
                                        // transition probability update types
        bool                            getAllTiprobsNeedUpdate(void) { return allTiprobsNeedUpdate; }
        bool                            getSingleBranchChanged(void) { return singleBranchChanged; }
        double                          getChangedBranchLength(void) { return changedBranchLength; }
        
                                        /* For updates that modify more than one parameter. These additional
                                           parameters are kept/restored along with the primary updatedParameter.
                                           No update does so at present: the topology move changes the tree only. */
        virtual std::vector<Parameter*> getAdditionalModifiedParameters(void) { return {}; }
        
        virtual std::string             getUpdateName(void) = 0;
        virtual std::string             parameterType(void) = 0;
        virtual void                    setDependants(void) = 0;
        virtual double                  update(void) = 0;
        virtual double                  update(double power) = 0;
        
    protected:
        void                            clearDependencyFlags(void);
        uint64_t                        hashUpdateName(const std::string& name);
        uint64_t                        load_tail_le(const unsigned char* p, size_t n);
        uint64_t                        load64_le(const unsigned char* p);
        double                          priorSampleProb(double power);
        uint64_t                        rotl64(uint64_t x, int b);
        uint64_t                        siphash24(const unsigned char* data, size_t len, uint64_t k0, uint64_t k1);
        void                            sip_round(uint64_t& v0, uint64_t& v1, uint64_t& v2, uint64_t& v3);
        
        Model*                          model;
        RandomVariable*                 rng;
        Parameter*                      updatedParameter;
        std::vector<UpdateParameters>   updateInfo;
        double                          changedBranchLength;        // the new branch length (if singleBranchChanged)
        bool                            rateMatrixNeedsUpdate;
        bool                            allTiprobsNeedUpdate;       // model changed -> recompute all matrices
        bool                            singleBranchChanged;        // one branch length changed -> recompute one matrix
};

#endif
