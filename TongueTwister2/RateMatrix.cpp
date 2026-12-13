#include <cmath>
#include <iomanip>
#include <iostream>
#if defined(__APPLE__)
#   ifndef ACCELERATE_NEW_LAPACK
#   define ACCELERATE_NEW_LAPACK
#   endif
#   include <Accelerate/Accelerate.h>
#endif
#include "Msg.hpp"
#include "ParameterExchangeabilities.hpp"
#include "ParameterFrequencies.hpp"
#include "RateMatrix.hpp"
#include "RateMatrixHelper.hpp"



bool              RateMatrix::useEigenSystem = true;
std::atomic<long> RateMatrix::numFromEigenSystem(0);
std::atomic<long> RateMatrix::numNotFromEigenSystem(0);

RateMatrix::RateMatrix(size_t ns) : numStates(ns), activeMatrix(0) {

    Q[0] = new DoubleMatrix(numStates, numStates);
    Q[1] = new DoubleMatrix(numStates, numStates);
}

RateMatrix::~RateMatrix(void) {

    delete Q[0];
    delete Q[1];
}

/* The transition probabilities for a branch of length t, from the eigen
   system of the active rate matrix (see RateMatrix.hpp). p has room for
   numStates * numStates values and is filled by rows. work is scratch
   space that belongs to the caller, so that several threads can call this
   at once. Returns false, with p not to be used, when the eigen system is
   not usable or when a row of the result does not sum to one. */
bool RateMatrix::computeTransitionProbabilities(double t, double* p, std::vector<double>& work) const {

    const RateMatrixEigenSystem& es = eigenSystem[activeMatrix];
    if (es.usable == false)
        return false;
    const size_t n = numStates;
    if (work.size() < n * n)
        work.resize(n * n);

    // W = U diag( sqrt(1 - exp(l_k t)) ), one column for each eigenvalue
    double* w = work.data();
    for (size_t k=0; k<n; k++)
        {
        const double x = -std::expm1(es.values[k] * t);
        const double scale = (x > 0.0) ? std::sqrt(x) : 0.0;
        const double* u = es.vectors.data() + k * n;
        double* wk = w + k * n;
        for (size_t i=0; i<n; i++)
            wk[i] = u[i] * scale;
        }

    // p = W W^T (symmetric; only the part with row <= column is filled)
#   if defined(__APPLE__)
    cblas_dsyrk(CblasColMajor, CblasUpper, CblasNoTrans, (__LAPACK_int)n, (__LAPACK_int)n, 1.0, w, (__LAPACK_int)n, 0.0, p, (__LAPACK_int)n);
#   else
    for (size_t j=0; j<n; j++)
        for (size_t i=0; i<=j; i++)
            p[j * n + i] = 0.0;
    for (size_t k=0; k<n; k++)
        {
        const double* wk = w + k * n;
        for (size_t j=0; j<n; j++)
            {
            const double wjk = wk[j];
            double* pj = p + j * n;
            for (size_t i=0; i<=j; i++)
                pj[i] += wk[i] * wjk;
            }
        }
#   endif

    // P = I - Pi^(-1/2) (W W^T) Pi^(1/2). The value for row i and column j
    // (i < j) of W W^T is in p[j*n + i].
    const double* sq = es.sqrtFreqs.data();
    const double* isq = es.invSqrtFreqs.data();
    for (size_t j=0; j<n; j++)
        {
        for (size_t i=0; i<j; i++)
            {
            double s = -p[j * n + i];
            if (s < 0.0)
                s = 0.0;
            p[i * n + j] = isq[i] * s * sq[j];
            p[j * n + i] = isq[j] * s * sq[i];
            }
        }
    bool rowsSumToOne = true;
    for (size_t i=0; i<n; i++)
        {
        double* row = p + i * n;
        double diagonal = 1.0 - row[i];
        if (diagonal < 0.0)
            diagonal = 0.0;
        row[i] = diagonal;
        double sum = 0.0;
        for (size_t j=0; j<n; j++)
            sum += row[j];
        if (!(std::fabs(sum - 1.0) < maxRowSumError))
            rowsSumToOne = false;
        }
    if (rowsSumToOne == false)
        return false;

    numFromEigenSystem.fetch_add(1, std::memory_order_relaxed);
    return true;
}

void RateMatrix::flipActiveValues(void) {

    activeMatrix = 1 - activeMatrix;
}

void RateMatrix::keep(void) {

    // no need to flip the active rate matrix
}

void RateMatrix::print(void) {

    std::cout << std::fixed << std::setprecision(5);
    DoubleMatrix& QM = *Q[activeMatrix];
    for (size_t i=0; i<numStates; i++)
        {
        for (size_t j=0; j<numStates; j++)
            std::cout << QM(i, j) << " ";
        std::cout << std::endl;
        }
}

void RateMatrix::restore(void) {

    flipActiveValues();
}

/* The eigenvalues and eigenvectors of a symmetric matrix by the cyclic
   Jacobi method (Golub and Van Loan 1996, section 8.4). a holds the matrix
   (n * n values; it is symmetric, so rows and columns are the same) and is
   destroyed. Eigenvector k is returned in vectors[k*n] ... vectors[k*n + n-1].
   The eigenvalues are in no particular order.

   This is the decomposition that is used where LAPACK is not available.
   It is slower than LAPACK (for 84 states, some tens of milliseconds) and
   at least as accurate. The tests use it to check the LAPACK result. */
void RateMatrix::symmetricEigenJacobi(size_t n, std::vector<double>& a, std::vector<double>& values, std::vector<double>& vectors) {

    vectors.assign(n * n, 0.0);
    for (size_t i=0; i<n; i++)
        vectors[i * n + i] = 1.0;
    values.assign(n, 0.0);

    for (int sweep=0; sweep<100; sweep++)
        {
        double off = 0.0, diag = 0.0;
        for (size_t i=0; i<n; i++)
            {
            diag += a[i * n + i] * a[i * n + i];
            for (size_t j=i+1; j<n; j++)
                off += a[i * n + j] * a[i * n + j];
            }
        if (!(off > 1.0e-32 * diag))
            break;

        for (size_t p=0; p<n; p++)
            {
            for (size_t q=p+1; q<n; q++)
                {
                const double apq = a[p * n + q];
                if (apq == 0.0)
                    continue;
                // the rotation that makes a_pq zero
                const double theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                const double tn = ((theta >= 0.0) ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(tn * tn + 1.0);
                const double s = tn * c;
                // columns p and q
                for (size_t k=0; k<n; k++)
                    {
                    const double akp = a[k * n + p], akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                    }
                // rows p and q
                double* ap = a.data() + p * n;
                double* aq = a.data() + q * n;
                for (size_t k=0; k<n; k++)
                    {
                    const double apk = ap[k], aqk = aq[k];
                    ap[k] = c * apk - s * aqk;
                    aq[k] = s * apk + c * aqk;
                    }
                // the eigenvectors
                double* vp = vectors.data() + p * n;
                double* vq = vectors.data() + q * n;
                for (size_t k=0; k<n; k++)
                    {
                    const double vpk = vp[k], vqk = vq[k];
                    vp[k] = c * vpk - s * vqk;
                    vq[k] = s * vpk + c * vqk;
                    }
                }
            }
        }
    for (size_t i=0; i<n; i++)
        values[i] = a[i * n + i];
}

/* Decompose the active rate matrix (see RateMatrix.hpp). freqs are its
   stationary frequencies. Each updateRateMatrix calls this when it has
   filled the matrix. */
void RateMatrix::updateEigenSystem(const double* freqs) {

    RateMatrixEigenSystem& es = eigenSystem[activeMatrix];
    es.usable = false;
    if (useEigenSystem == false)
        return;
    const size_t n = numStates;
    es.sqrtFreqs.resize(n);
    es.invSqrtFreqs.resize(n);
    es.values.resize(n);
    es.vectors.resize(n * n);

    // the frequencies must be positive and not too unequal
    double smallest = freqs[0], largest = freqs[0];
    for (size_t i=0; i<n; i++)
        {
        if (!(freqs[i] > 0.0) || std::isinf(freqs[i]))
            return;
        if (freqs[i] < smallest)
            smallest = freqs[i];
        if (freqs[i] > largest)
            largest = freqs[i];
        es.sqrtFreqs[i] = std::sqrt(freqs[i]);
        es.invSqrtFreqs[i] = 1.0 / es.sqrtFreqs[i];
        }
    if (!(largest <= maxFrequencyRatio * smallest))
        return;

    // S = Pi^(1/2) Q Pi^(-1/2). It is symmetric up to rounding; the two
    // halves are averaged so that it is symmetric exactly.
    const double* q = Q[activeMatrix]->begin();
    symmetricWork.resize(n * n);
    double* s = symmetricWork.data();
    for (size_t i=0; i<n; i++)
        {
        for (size_t j=i; j<n; j++)
            {
            const double x = es.sqrtFreqs[i] * q[i * n + j] * es.invSqrtFreqs[j];
            const double y = es.sqrtFreqs[j] * q[j * n + i] * es.invSqrtFreqs[i];
            if (std::isnan(x) || std::isnan(y) || std::isinf(x) || std::isinf(y))
                return;
            s[i * n + j] = s[j * n + i] = 0.5 * (x + y);
            }
        }

#   if defined(__APPLE__)
    // LAPACK: divide and conquer for a symmetric matrix. The eigenvectors
    // replace S, one in each column.
    char jobz = 'V', uplo = 'U';
    __LAPACK_int order = (__LAPACK_int)n, info = 0, lwork = -1, liwork = -1, intQuery = 0;
    double workQuery = 0.0;
    dsyevd_(&jobz, &uplo, &order, s, &order, es.values.data(), &workQuery, &lwork, &intQuery, &liwork, &info);
    if (info != 0)
        return;
    lwork = (__LAPACK_int)workQuery;
    liwork = intQuery;
    if (lapackWork.size() < (size_t)lwork)
        lapackWork.resize((size_t)lwork);
    std::vector<__LAPACK_int> intWork((size_t)liwork);
    dsyevd_(&jobz, &uplo, &order, s, &order, es.values.data(), lapackWork.data(), &lwork, intWork.data(), &liwork, &info);
    if (info != 0)
        return;
    es.vectors.assign(symmetricWork.begin(), symmetricWork.begin() + n * n);
#   else
    symmetricEigenJacobi(n, symmetricWork, es.values, es.vectors);
#   endif

    // The eigenvalues of a rate matrix are zero (once) and negative. Rounding
    // can leave the zero slightly positive; anything more means the matrix
    // was not a reversible rate matrix.
    double mostNegative = 0.0;
    for (size_t k=0; k<n; k++)
        {
        if (std::isnan(es.values[k]) || std::isinf(es.values[k]))
            return;
        if (es.values[k] < mostNegative)
            mostNegative = es.values[k];
        }
    for (size_t k=0; k<n; k++)
        {
        if (es.values[k] > 1.0e-9 * (1.0 - mostNegative))
            return;
        if (es.values[k] > 0.0)
            es.values[k] = 0.0;
        }

    es.usable = true;
}

RateMatrixGTR::RateMatrixGTR(size_t ns, ParameterExchangeabilities* e, ParameterFrequencies* f) : 
    RateMatrix(ns), exchParm(e), freqParm(f) {

}

void RateMatrixGTR::updateRateMatrix(void) {

    // flip to work on inactive matrix
    flipActiveValues();

    // get raw pointers for inner loop performance
    DoubleMatrix& QM = *Q[activeMatrix];
    double* qData = QM.begin();
    const double* r = exchParm->getRates().data();
    const double* f = freqParm->getFrequencies().data();
    const size_t n = numStates;
    
    // fill off-diagonal and accumulate row sums simultaneously
    double averageRate = 0.0;
    for (size_t i=0; i<n; i++)
        {
        double* qRow_i = qData + i * n;
        double rowSum = 0.0;
        const double fi = f[i];
        
        // upper triangle: j > i
        size_t k = (i * (2 * n - i - 1)) / 2;  // index into symmetric rate array
        for (size_t j=i+1; j<n; j++, k++)
            {
            double rk = r[k];
            double qij = rk * f[j];
            double qji = rk * fi;
            
            qRow_i[j] = qij;
            qData[j * n + i] = qji;  // symmetric element
            
            rowSum += qij;
            }
        
        // lower triangle was filled when we processed earlier rows
        // Just sum those values
        for (size_t j=0; j<i; j++)
            rowSum += qRow_i[j];
        
        // set diagonal
        qRow_i[i] = -rowSum;
        
        // accumulate average rate
        averageRate += fi * rowSum;
        }
    
    // rescale so average rate = 1.0
    if (averageRate > 0.0)
        {
        double scaleFactor = 1.0 / averageRate;
        size_t totalElements = n * n;
        for (size_t i = 0; i < totalElements; i++)
            qData[i] *= scaleFactor;
        }

    // the eigen system of the new matrix, for the transition probabilities
    updateEigenSystem(f);
}

RateMatrixCustom::RateMatrixCustom(size_t ns, ParameterExchangeabilities* e, ParameterFrequencies* f, Partition* p) : 
    RateMatrix(ns), exchParm(e), freqParm(f), rateIndexMap(nullptr) {

    rateMatrixHelper = new RateMatrixHelper(ns, p);
    
    if (rateMatrixHelper->getNumRates() != static_cast<int>(e->getNumRates()))
        Msg::error("Mismatch in number of exchangeability rates for Custom model");
    
    // cache pointer to rate index map for inner loop
    rateIndexMap = rateMatrixHelper->getRateIndexMapPtr();
}

RateMatrixCustom::~RateMatrixCustom(void) {

    delete rateMatrixHelper;
}

void RateMatrixCustom::updateRateMatrix(void) {

    // flip to work on inactive matrix
    flipActiveValues();

    // get raw pointers for maximum inner loop performance
    DoubleMatrix& QM = *Q[activeMatrix];
    double* qData = QM.begin();
    const double* r = exchParm->getRates().data();
    const double* f = freqParm->getFrequencies().data();
    const int* rateMap = rateIndexMap;
    const size_t n = numStates;
    
    // fill off-diagonal and accumulate row sums simultaneously
    double averageRate = 0.0;
    
    for (size_t i=0; i<n; i++)
        {
        double* qRow_i = qData + i * n;
        const int* mapRow_i = rateMap + i * n;
        double rowSum = 0.0;
        const double fi = f[i];
        
        // upper diagonal
        for (size_t j=i+1; j<n; j++)
            {
            int rateIdx = mapRow_i[j];
            double rk = r[rateIdx];
            double qij = rk * f[j];
            double qji = rk * fi;
            
            qRow_i[j] = qij;
            qData[j * n + i] = qji;  // symmetric element
            
            rowSum += qij;
            }
        
        // lower triangle: sum values filled from earlier rows
        for (size_t j=0; j<i; j++)
            rowSum += qRow_i[j];
        
        // set diagonal
        qRow_i[i] = -rowSum;
        
        // accumulate average rate
        averageRate += fi * rowSum;
        }
    
    // rescale so average rate = 1.0
    if (averageRate > 0.0)
        {
        double scaleFactor = 1.0 / averageRate;
        size_t totalElements = n * n;
        for (size_t i = 0; i < totalElements; i++)
            qData[i] *= scaleFactor;
        }

    // the eigen system of the new matrix, for the transition probabilities
    updateEigenSystem(f);
}
