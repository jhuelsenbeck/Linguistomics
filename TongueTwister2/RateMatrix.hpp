#ifndef RateMatrix_hpp
#define RateMatrix_hpp

#include <atomic>
#include <vector>
#include "Container.hpp"
class ParameterExchangeabilities;
class ParameterFrequencies;
class Partition;
class RateMatrixHelper;



/* The eigen system of a time-reversible rate matrix.

   A rate matrix Q with stationary frequencies pi is time reversible when
   pi_i q_ij = pi_j q_ji. Then

       S = Pi^(1/2) Q Pi^(-1/2),    s_ij = sqrt(pi_i) q_ij / sqrt(pi_j)

   is symmetric (Pi is the diagonal matrix of the frequencies). A symmetric
   matrix has real eigenvalues and orthonormal eigenvectors, S = U L U^T,
   so no matrix has to be inverted and no complex numbers arise. The
   transition probabilities for a branch of length t are

       P(t) = Pi^(-1/2) U exp(L t) U^T Pi^(1/2)

   They are computed here as

       P(t) = I - Pi^(-1/2) W W^T Pi^(1/2),    W = U diag( sqrt(1 - exp(l_k t)) )

   which is the same thing (U U^T = I), but in which a probability of
   change on a very short branch is a sum of small terms and not the
   difference of numbers close to one, so that it keeps its relative
   accuracy. The eigenvalues are not positive, so the square root is real.

   The decomposition is made once for a rate matrix. A matrix of transition
   probabilities then costs one symmetric matrix product.

   The error of P(t) grows with the ratio of the largest to the smallest
   frequency, because Pi^(-1/2) ... Pi^(1/2) multiplies the rounding errors
   of U by sqrt(pi_j / pi_i). The eigen system is marked as not usable when
   that ratio is more than maxFrequencyRatio, and the caller then computes
   the matrix exponential another way.

   One more limit. The error of an entry p_ij on a short branch is about
   1e-16 t times the largest rate, whatever q_ij is. Relative to p_ij this
   is small as long as q_ij is not many orders of magnitude smaller than
   the largest rate. When q_ij is exactly zero, so that p_ij is of order
   t^2, the relative error is about 1e-12 / t: nothing at t = 0.001, but
   0.3% at t = 1e-9, where p_ij itself is about 1e-22. The gtr and custom
   models have no exchangeability of zero. */
struct RateMatrixEigenSystem {

    std::vector<double>         vectors;        // U, eigenvector k in vectors[k*n] ... vectors[k*n + n-1]
    std::vector<double>         values;         // the eigenvalues
    std::vector<double>         sqrtFreqs;      // sqrt(pi_i)
    std::vector<double>         invSqrtFreqs;   // 1 / sqrt(pi_i)
    bool                        usable = false;
};

class RateMatrix {

    public:
                                    RateMatrix(void) = delete;
                                    RateMatrix(size_t ns);
        virtual                    ~RateMatrix(void);
        virtual RateMatrixHelper*   getHelper(void) = 0;
        DoubleMatrix&               getQ(void) { return *Q[activeMatrix]; }
        size_t                      getNumStates(void) const { return numStates; }
        void                        flipActiveValues(void);
        void                        keep(void);
        void                        print(void);
        void                        restore(void);
        virtual void                updateRateMatrix(void) = 0;

                                    // transition probabilities from the eigen system of the rate matrix
        bool                        computeTransitionProbabilities(double t, double* p, std::vector<double>& work) const;
        bool                        eigenSystemIsUsable(void) const { return useEigenSystem && eigenSystem[activeMatrix].usable; }
        const RateMatrixEigenSystem& getEigenSystem(void) const { return eigenSystem[activeMatrix]; }
        static bool                 getUseEigenSystem(void) { return useEigenSystem; }
        static void                 setUseEigenSystem(bool tf) { useEigenSystem = tf; }
        static long                 getNumFromEigenSystem(void) { return numFromEigenSystem.load(); }
        static long                 getNumNotFromEigenSystem(void) { return numNotFromEigenSystem.load(); }
        static void                 countNotFromEigenSystem(long n=1) { numNotFromEigenSystem.fetch_add(n, std::memory_order_relaxed); }
        static void                 symmetricEigenJacobi(size_t n, std::vector<double>& a, std::vector<double>& values, std::vector<double>& vectors);

        static constexpr double     maxFrequencyRatio = 1.0e6;     // largest frequency over smallest, for the eigen system to be used
        static constexpr double     maxRowSumError = 1.0e-9;       // a row of P(t) from the eigen system must sum to one this closely
        
    protected:
                                    RateMatrix(const RateMatrix&) = delete;
        void                        updateEigenSystem(const double* freqs);
        DoubleMatrix*               Q[2];
        RateMatrixEigenSystem       eigenSystem[2];     // of Q[0] and Q[1]; kept and restored with them
        size_t                      numStates;
        size_t                      activeMatrix;

    private:
        static bool                 useEigenSystem;
        static std::atomic<long>    numFromEigenSystem;      // matrices of transition probabilities computed from an eigen system
        static std::atomic<long>    numNotFromEigenSystem;   // and those the caller had to compute another way
        std::vector<double>         symmetricWork;      // S, then scratch for the decomposition
        std::vector<double>         lapackWork;
};



class RateMatrixGTR : public RateMatrix {

    public:
                                    RateMatrixGTR(void) = delete;
                                    RateMatrixGTR(size_t ns, ParameterExchangeabilities* e, ParameterFrequencies* f);
        RateMatrixHelper*           getHelper(void) { return nullptr; }
        void                        updateRateMatrix(void);
    
    private:
        ParameterExchangeabilities* exchParm;
        ParameterFrequencies*       freqParm;
};



class RateMatrixCustom : public RateMatrix {

    public:
                                    RateMatrixCustom(void) = delete;
                                    RateMatrixCustom(size_t ns, ParameterExchangeabilities* e, ParameterFrequencies* f, Partition* p);
                                   ~RateMatrixCustom(void);
        RateMatrixHelper*           getHelper(void) { return rateMatrixHelper; }
        void                        updateRateMatrix(void);
    
    private:
        ParameterExchangeabilities* exchParm;
        ParameterFrequencies*       freqParm;
        RateMatrixHelper*           rateMatrixHelper;
        const int*                  rateIndexMap;       // cached pointers for inner loop (points into helper)
};

#endif
