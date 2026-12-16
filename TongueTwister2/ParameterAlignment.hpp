#ifndef ParameterAlignment_hpp
#define ParameterAlignment_hpp

#include "json.hpp"
#include "Parameter.hpp"
#include "TaxonMask.hpp"
class Alignment;



class ParameterAlignment: public Parameter {

    public:
                                        ParameterAlignment(void) = delete;
                                        ParameterAlignment(Model* m, RandomVariable* r, std::string n);
                                       ~ParameterAlignment(void);
        Alignment*                      getAlignment(void) { return alignment[0]; }
        Alignment*                      getAlignment(size_t idx) { return alignment[idx]; }
        size_t                          getCognateIndex(void) const { return cognateIndex; }
        size_t                          getNumStates(void) { return numStates; }
        size_t                          getNumTaxa(void);
        const TaxonMask&                getTaxonMask(void) const { return taxonMask; }
        const std::vector<std::string>& getTaxonNames(void) const { return taxonNames; }
        bool                            initializeFromJson(nlohmann::json j, size_t ns, std::vector<std::string> ctl);
        void                            keep(void);
        double                          lnPriorProbability(void);
        void                            print(void);
        void                            restore(void);
        void                            setCanonicalTaxonList(std::vector<std::string> cl) { canonicalTaxonList = cl; }
        void                            setCognateIndex(size_t idx) { cognateIndex = idx; }
        
    private:
        size_t                          calculateMaximumAlignmentLength(nlohmann::json j);
        size_t                          longestNameLength(void);
        Alignment*                      alignment[2];              // 16 bytes
        size_t                          gapCode;                   // 8 bytes
        size_t                          numStates;                 // 8 bytes
        size_t                          cognateIndex;              // 8 bytes - index in Model's calculators array
        TaxonMask                       taxonMask;                 // one bit for every taxon of the analysis
        std::vector<std::string>        canonicalTaxonList;        // containers (24 bytes each due to std::vector guts)
        std::vector<std::string>        taxonNames;
};

#endif
