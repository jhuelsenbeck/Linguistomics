#ifndef UserSettings_hpp
#define UserSettings_hpp

#include <set>
#include <string>
#include "json.hpp"


enum SubstitutionModel { jc69, f81, gtr, custom };
enum MatrixExpBackend { autoBackend, cpuThreaded, cpuBatched, gpuBatched };

class UserSettings {

    public:
        static UserSettings&    userSettings(void) {
                                    static UserSettings us;
                                    return us;
                                }
        bool                    getCalculateMarginalLikelihood(void) { return calculateMarginalLikelihood; }
        int                     getCheckPointFrequency(void) { return checkPointFrequency; }
        std::string             getDataFile(void) { return dataFile; }
        double                  getBranchLengthLambda(void) { return branchLengthLambda; }
        int                     getBurnLength(void) { return burnLength; }
        int                     getFirstBurnLength(void) { return firstBurnLength; }
        MatrixExpBackend        getMatrixExpBackend(void) { return matrixExpBackend; }
        std::string             getOutFile(void) { return outFile; }
        int                     getMappingFrequency(void) { return mappingFrequency; }
        int                     getNumChains(void) { return numChains; }
        int                     getNumMcmcCycles(void) { return numMcmcCycles; }
        int                     getNumIndelCategories(void) { return numIndelCategories; }
        int                     getNumRateCategories(void) { return numRateCategories; }
        void                    setNumRateCategories(int x) { numRateCategories = x; }

        static constexpr int    maxNumRateCategories = 20;
        int                     getPreburninLength(void) { return preburninLength; }
        int                     getPrintFrequency(void) { return printFrequency; }
        int                     getSampleFrequency(void) { return sampleFrequency; }
        int                     getSampleLength(void) { return sampleLength; }
        uint32_t                getSeed(void) { return seed; }
        SubstitutionModel       getSubstitutionModel(void) { return substitutionModel; }
        double                  getTemperature(void) { return temperature; }
        int                     getTuneLength(void) { return tuneLength; }
        void                    print(void);
        void                    readCommandLineArguments(int argc, char* argv[]);
        bool                    getUseOnlyCompleteWords(void) { return useOnlyCompleteWords; }
        bool                    getUseClockConstraint(void) { return useClockConstraint; }
        bool                    getEstimateTopology(void) { return estimateTopology; }
        bool                    getUseEigenSystem(void) { return useEigenSystem; }
        void                    setUseEigenSystem(bool tf) { useEigenSystem = tf; }
                                // insertions and deletions by the Poisson Indel Process (PIPLikelihood) and not by TKF91
        bool                    getUsePIP(void) { return usePIP; }
        void                    setUsePIP(bool tf) { usePIP = tf; }
    
    private:
                                UserSettings(void);
                                UserSettings(const UserSettings& s) = delete;
        void                    readJsonSettings(void);
        bool                    isGivenOnCommandLine(const char* option) const;
        std::string             getVariable(nlohmann::json& settings, const char *name);
        std::string             outFile;
        std::string             dataFile;
        std::string             executablePath;
        std::set<std::string>   givenOnCommandLine;     // the options given on the command line, by their short names
        double                  branchLengthLambda;
        int                     checkPointFrequency;
        int                     numIndelCategories;
        int                     numMcmcCycles;
        int                     numRateCategories;
        int                     printFrequency;
        SubstitutionModel       substitutionModel;
        MatrixExpBackend        matrixExpBackend;
        bool                    useOnlyCompleteWords;
        bool                    calculateMarginalLikelihood;
        int                     preburninLength;
        uint32_t                seed;
        int                     numChains;
        double                  temperature;
        bool                    useClockConstraint;
        bool                    estimateTopology;
        bool                    useEigenSystem;
        bool                    usePIP;
        int                     firstBurnLength;
        int                     tuneLength;
        int                     burnLength;
        int                     sampleLength;
        int                     sampleFrequency;
        int                     mappingFrequency;
};

#endif
