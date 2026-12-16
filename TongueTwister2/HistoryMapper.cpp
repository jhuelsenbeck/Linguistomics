#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <system_error>
#include "Container.hpp"
#include "HistoryMapper.hpp"
#include "Msg.hpp"
#include "ParameterGammaShape.hpp"
#include "RandomVariable.hpp"
#include "RateMatrix.hpp"
#include "TKF91Chain.hpp"
#include "TransitionProbabilities.hpp"


using TKF91::isNotFinite;
using TKF91::isPositiveFinite;


HistoryMapper::HistoryMapper(RateMatrix* rateMatrix, SubstitutionModel mt, RandomVariable* rng, TransitionProbabilities* tpc) :
    myRateMatrix(rateMatrix), modelType(mt), randomVariable(rng), mapTiProbs(tpc) {

    mapNumStates = 0;
    rateMatrixIsReversible = false;
    lineageRate = 1.0;
}

HistoryMapper::~HistoryMapper(void) {
}

// --------------------------------------------------------------- rng helpers

double HistoryMapper::uniform01(void) {

    if (randomVariable == nullptr)
        Msg::error("Stochastic mapping has no RandomVariable");
    return randomVariable->uniformRv();
}

double HistoryMapper::exponential(double rate) {

    if (isPositiveFinite(rate) == false)
        return neverHappens;
    return -std::log(1.0 - uniform01()) / rate;
}

int HistoryMapper::drawFromEquilibrium(void) {

    double u = uniform01(), acc = 0.0;
    for (size_t s=0; s<mapNumStates; s++)
        {
        acc += mapFrequencies[s];
        if (u <= acc)
            return (int)s;
        }
    return (int)mapNumStates - 1;
}

// ------------------------------------------------------------ rate matrix

void HistoryMapper::buildF81RateMatrix(void) {

    double sumSquared = 0.0;
    for (size_t i=0; i<mapNumStates; i++)
        sumSquared += mapFrequencies[i] * mapFrequencies[i];

    const double denominator = 1.0 - sumSquared;
    if (isPositiveFinite(denominator) == false)
        Msg::error("Degenerate stationary frequencies in stochastic mapping: cannot normalize the rate matrix");
    const double c = 1.0 / denominator;

    rateMatrix.assign(mapNumStates * mapNumStates, 0.0);
    for (size_t i=0; i<mapNumStates; i++)
        {
        double rowSum = 0.0;
        for (size_t j=0; j<mapNumStates; j++)
            {
            if (i == j)
                continue;
            rateMatrix[i * mapNumStates + j] = c * mapFrequencies[j];
            rowSum += rateMatrix[i * mapNumStates + j];
            }
        rateMatrix[i * mapNumStates + i] = -rowSum;
        }

    rateMatrixIsReversible = true;      // pi(i) c pi(j) == pi(j) c pi(i), identically
}

void HistoryMapper::cacheRateMatrix(size_t numStates, const std::vector<double>& frequencies) {

    mapNumStates = numStates;
    mapFrequencies = frequencies;

    if (myRateMatrix == nullptr)
        {
        if (modelType == jc69 || modelType == f81)
            {
            buildF81RateMatrix();
            return;
            }
        Msg::error("Stochastic mapping was constructed without a rate matrix, so substitution histories cannot be recorded");
        }
    DoubleMatrix& Q = myRateMatrix->getQ();
    if (Q.getNumRows() != mapNumStates || Q.getNumCols() != mapNumStates)
        Msg::error("Rate matrix dimension does not match the number of states in stochastic mapping");
    rateMatrix.assign(mapNumStates * mapNumStates, 0.0);
    for (size_t i=0; i<mapNumStates; i++)
        for (size_t j=0; j<mapNumStates; j++)
            rateMatrix[i * mapNumStates + j] = Q(i, j);

    rateMatrixIsReversible = true;
    for (size_t i=0; i<mapNumStates && rateMatrixIsReversible == true; i++)
        {
        for (size_t k=i+1; k<mapNumStates; k++)
            {
            const double forward = mapFrequencies[i] * rateMatrix[i * mapNumStates + k];
            const double reverse = mapFrequencies[k] * rateMatrix[k * mapNumStates + i];
            const double scale = std::fabs(forward) + std::fabs(reverse);
            if (std::fabs(forward - reverse) > reversibilityTolerance * ((scale > 0.0) ? scale : 1.0))
                {
                rateMatrixIsReversible = false;
                break;
                }
            }
        }
}

// ------------------------------------------------------------- default layer 3

void HistoryMapper::requireRateMatrix(void) const {

    if (rateMatrix.empty())
        Msg::error("No rate matrix is cached in stochastic mapping, so substitutions cannot be drawn");
}

void HistoryMapper::emitSubstitutions(std::vector<MappedEvent>& branchEvents, const std::vector<MappedEvent>& subs, double offset, int link) const {

    // the samplers work in segment-local time; branch time is what gets recorded
    branchEvents.reserve(branchEvents.size() + subs.size());
    for (size_t i=0; i<subs.size(); i++)
        {
        MappedEvent e = subs[i];
        e.time += offset;
        e.link = link;
        branchEvents.push_back(e);
        }
}

int HistoryMapper::simulateForward(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out) {

    out.clear();
    const size_t n = mapNumStates;
    int cur = startState;
    double t = 0.0;
    for (;;)
        {
        const double qii = -rateMatrix[(size_t)cur*n + (size_t)cur];
        if (isPositiveFinite(qii) == false)
            break;                                    // absorbing state: nothing further happens
        t += exponential(qii * lineageRate);          // the lineage has its own substitution rate
        if (t >= segmentLength)
            break;
        double u = uniform01()*qii, acc = 0.0;
        int nxt = cur;
        for (size_t j=0; j<n; j++)
            {
            if ((int)j == cur)
                continue;
            acc += rateMatrix[(size_t)cur*n + j];
            if (u <= acc)
                {
                nxt = (int)j;
                break;
                }
            }
        MappedEvent e;
        e.kind      = MappedEvent::Substitution;
        e.time      = t;
        e.lineage   = lineage;
        e.fromState = cur;
        e.toState   = nxt;
        out.push_back(e);
        cur = nxt;
        }
    return cur;
}

/* Both ends pinned: the link is present at both nodes and its states there are
   already drawn. endProbability is the transition probability from the one
   state to the other over the branch, for the rate of the lineage. */
void HistoryMapper::drawEndpointConditionedSubstitutions(double segmentLength, int startState, int endState, double endProbability, int lineage, std::vector<MappedEvent>& out) {

    requireRateMatrix();
    if (sampleEndpointConditionedPath(rateMatrix.data(), mapNumStates, lineageRate, segmentLength, startState, endState,
                                      endProbability, randomVariable, lineage, out, pathWork, pathTerms) == false)
        Msg::error("No substitution history leads from state " + std::to_string(startState) + " to state " + std::to_string(endState) + " in stochastic mapping");
}

/* Draw the substitutions on a stretch of branch of length segmentLength,
   given the state at its start and the state at its end, for the rate
   matrix q (n * n, by rows) run at the given rate. Returns false if the end
   state cannot be reached from the start state.

   The method is uniformization (Jensen 1953; for histories given both
   ends, Hobolth and Stone 2009, section 2.3). With mu the largest rate of
   leaving a state, the process is a chain with transition matrix
   R = I + Q/mu that makes its moves at the times of a Poisson process of
   rate mu. Some of those moves leave the state as it is. Then

       p(a -> g in time T) = sum_k Poisson(k; mu T) (R^k)_ag

   and a history is drawn in three steps:

     1. the number of moves k, with probability in proportion to its term
        in the sum;
     2. the times of the moves, k uniform draws on the stretch, in order;
     3. the states, one after the other: from state x at move i, the next
        state is c with probability in proportion to R_xc (R^(k-i))_cg.

   Moves that leave the state as it is are not written to out. Nothing is
   rejected, so the cost does not depend on how improbable the end state
   is. (Simulating forward until the history happens to end in the right
   state, which this replaces, needs about 1/p tries.)

   endProbability is p(a -> g in time T), which the caller has. It lets
   step 1 stop at the first k at which the running sum reaches the drawn
   point, which is k = 0 for most stretches. If it is a little larger than
   the sum (it may have been computed for a branch length that differs in
   the tenth decimal place), the sum itself is used.

   work and terms are scratch space. */
bool HistoryMapper::sampleEndpointConditionedPath(const double* q, size_t n, double rate, double segmentLength, int startState, int endState,
                                                           double endProbability, RandomVariable* rng, int lineage, std::vector<MappedEvent>& out,
                                                           std::vector<double>& work, std::vector<double>& terms) {

    out.clear();
    const size_t a = (size_t)startState, g = (size_t)endState;

    // mu, and the expected number of moves
    double mu = 0.0;
    for (size_t i=0; i<n; i++)
        {
        if (-q[i * n + i] > mu)
            mu = -q[i * n + i];
        }
    const double expectedMoves = mu * rate * segmentLength;
    if (!(expectedMoves > 0.0) || std::isinf(expectedMoves))
        return (a == g);        // nothing can happen on this stretch

    // 1. the number of moves. work holds the vectors w_k = R^k e_g, so that
    //    (R^k)_ag = w_k[a].
    const size_t maxMoves = (size_t)(expectedMoves + 12.0 * std::sqrt(expectedMoves) + 40.0);
    const double u = rng->uniformRv();
    const double target = u * endProbability;
    const double logExpected = std::log(expectedMoves);
    double logPoisson = -expectedMoves;
    double sum = 0.0;
    bool found = false;
    size_t numMoves = 0;
    terms.clear();
    if (work.size() < n)
        work.resize(n);
    for (size_t c=0; c<n; c++)
        work[c] = 0.0;
    work[g] = 1.0;
    for (size_t k=0; k<=maxMoves; k++)
        {
        if (k > 0)
            {
            // w_k = R w_(k-1) = w_(k-1) + Q w_(k-1) / mu
            if (work.size() < (k + 1) * n)
                work.resize((k + 1) * n);
            const double* prev = work.data() + (k - 1) * n;
            double* next = work.data() + k * n;
            for (size_t x=0; x<n; x++)
                {
                const double* row = q + x * n;
                double dot = 0.0;
                for (size_t c=0; c<n; c++)
                    dot += row[c] * prev[c];
                const double value = prev[x] + dot / mu;
                next[x] = (value > 0.0) ? value : 0.0;
                }
            logPoisson += logExpected - std::log((double)k);
            }
        const double term = std::exp(logPoisson) * work[k * n + a];
        terms.push_back(term);
        sum += term;
        if (sum > 0.0 && endProbability > 0.0 && sum >= target)
            {
            numMoves = k;
            found = true;
            break;
            }
        }
    if (found == false)
        {
        // endProbability was more than the sum: draw from the terms themselves
        if (!(sum > 0.0))
            return false;
        const double target2 = u * sum;
        double acc = 0.0;
        for (size_t k=0; k<terms.size(); k++)
            {
            acc += terms[k];
            if (terms[k] > 0.0)
                numMoves = k;       // the last term that is possible, if rounding leaves acc short
            if (terms[k] > 0.0 && acc >= target2)
                break;
            }
        }
    if (numMoves == 0)
        return true;

    // 2. the times of the moves
    terms.resize(numMoves);
    for (size_t i=0; i<numMoves; i++)
        terms[i] = rng->uniformRv() * segmentLength;
    std::sort(terms.begin(), terms.end());

    // 3. the states
    size_t cur = a;
    for (size_t i=1; i<=numMoves; i++)
        {
        const double* w = work.data() + (numMoves - i) * n;
        const double* row = q + cur * n;
        double norm = 0.0;
        for (size_t c=0; c<n; c++)
            {
            const double r = ((c == cur) ? 1.0 : 0.0) + row[c] / mu;
            if (r > 0.0)
                norm += r * w[c];
            }
        if (!(norm > 0.0))
            return false;
        const double v = rng->uniformRv() * norm;
        double acc = 0.0;
        size_t nxt = n;
        size_t lastPossible = n;
        for (size_t c=0; c<n; c++)
            {
            const double r = ((c == cur) ? 1.0 : 0.0) + row[c] / mu;
            const double weight = (r > 0.0) ? r * w[c] : 0.0;
            if (weight > 0.0)
                lastPossible = c;
            acc += weight;
            if (weight > 0.0 && acc >= v)
                {
                nxt = c;
                break;
                }
            }
        if (nxt == n)
            nxt = lastPossible;
        if (nxt != cur)
            {
            MappedEvent e;
            e.kind      = MappedEvent::Substitution;
            e.time      = terms[i - 1];
            e.lineage   = lineage;
            e.fromState = (int)cur;
            e.toState   = (int)nxt;
            out.push_back(e);
            cur = nxt;
            }
        }
    return (cur == g);
}

int HistoryMapper::drawFreeEndSubstitutions(double segmentLength, int startState, int lineage, std::vector<MappedEvent>& out) {

    requireRateMatrix();
    return simulateForward(segmentLength, startState, lineage, out);
}

int HistoryMapper::drawFreshLinkSubstitutions(double segmentLength, int endState, int lineage, std::vector<MappedEvent>& out) {

    requireRateMatrix();

    if (rateMatrixIsReversible == true)
        {
        const int born = simulateForward(segmentLength, endState, lineage, reversalWork);
        out.clear();
        out.reserve(reversalWork.size());
        for (size_t i=reversalWork.size(); i>0; i--)
            {
            const MappedEvent& f = reversalWork[i-1];
            MappedEvent e;
            e.kind      = MappedEvent::Substitution;
            e.time      = segmentLength - f.time;     // later in the forward pass is earlier here
            e.lineage   = lineage;
            e.fromState = f.toState;                  // and the jump runs the other way
            e.toState   = f.fromState;
            out.push_back(e);
            }
        return born;
        }

    for (size_t attempt=0; attempt<maxRejectionAttempts; attempt++)
        {
        const int b = drawFromEquilibrium();
        if (simulateForward(segmentLength, b, lineage, out) == endState)
            return b;
        }
    Msg::error("Fresh-link substitution sampling failed to converge in stochastic mapping");
    return endState;
}

namespace {

    // full round-trip precision; std::to_string would silently truncate branch
    // lengths to six decimals and make the recorded tree not quite the one used
    std::string exact(double x) {

        std::ostringstream os;
        os << std::setprecision(17) << x;
        return os.str();
    }

    const char* kindName(MappedEvent::Kind k) {

        switch (k)
            {
            case MappedEvent::Substitution: return "substitution";
            case MappedEvent::Insertion:    return "insertion";
            case MappedEvent::Deletion:     return "deletion";
            }
        return "unknown";
    }
}

static void buildNewick(const MappedTree& t, int i, std::string& s) {

    if (t.isLeaf[i])
        {
        s += t.names[i];
        }
    else
        {
        s += "(";
        buildNewick(t, t.left[i], s);
        s += ",";
        buildNewick(t, t.right[i], s);
        s += ")";
        }
    if (t.parent[i] >= 0)
        s += ":" + exact(t.branchLength[i]);
}

/* The tree as an unrooted Newick string. The tree is rooted at a tip (see
   Tree.hpp). That tip is written first, with the length of the branch that
   joins it to the rest of the tree, followed by the descendants of the
   node at the other end of that branch: (root:v,X,Y); */
static std::string newickOf(const MappedTree& t) {

    std::string s;
    if (t.numNodes == 0)
        return s;
    const int root = (int)t.numNodes - 1;      // post-order puts the root last
    const int d = t.left[root];
    if (d < 0)
        return "(" + t.names[root] + ");";
    s = "(" + t.names[root] + ":" + exact(t.branchLength[d]);
    if (t.isLeaf[d])
        s += "," + t.names[d] + ":" + exact(0.0);
    else
        {
        s += ",";
        buildNewick(t, t.left[d], s);
        s += ",";
        buildNewick(t, t.right[d], s);
        }
    s += ");";
    return s;
}

std::string HistoryMapper::newickString(void) const {

    MappedTree t;
    describeTree(t);
    return newickOf(t);
}

nlohmann::json HistoryMapper::historyToJson(const MappedHistory& hist, int cognateIndex, long generation) const {

    using nlohmann::json;
    json j;
    MappedTree tree;
    describeTree(tree);

    j["format"]     = "tkf91-stochastic-map";
    // 2: records carry substitution events
    // 3: as 2, with the rate category of each lineage (written when the
    //    substitution rates are gamma distributed)
    // 4: the times of insertions and deletions are draws from the model, and
    //    the links that are inserted and deleted on the same branch are
    //    included. Every link has a number: an event has the number of its
    //    link ("link"), an insertion the link directly to its left ("after",
    //    -1 if it is the first), and a lineage its link at each node
    //    ("nodeLink"). An event of a link that is at no node has lineage -1.
    //    The rate category of a lineage is written as in 3.
    j["version"]    = 4;
    // (a record of TKF91 has no "indelModel"; its records are as they were)
    if (indelModelName() != nullptr)
        j["indelModel"] = indelModelName();
    j["cognate"]    = cognateIndex;
    j["generation"] = generation;

    {
        json t;
        t["numNodes"] = (uint64_t)tree.numNodes;
        t["numTaxa"]  = (uint64_t)tree.numTaxa;

        json parent = json::array(), left = json::array(), right = json::array();
        json isLeaf = json::array(), brlen = json::array();
        json leafRow = json::array(), names = json::array();
        for (size_t i=0; i<tree.numNodes; i++)
            {
            parent.push_back(tree.parent[i]);
            left.push_back(tree.left[i]);
            right.push_back(tree.right[i]);
            isLeaf.push_back(tree.isLeaf[i] ? 1 : 0);
            brlen.push_back(tree.branchLength[i]);
            leafRow.push_back(tree.seqRow[i]);                 // alignment row of a tip (the root tip included), -1 for interior
            names.push_back(tree.seqRow[i] >= 0 ? tree.names[i] : std::string());
            }
        t["parent"]       = parent;
        t["left"]         = left;
        t["right"]        = right;
        t["isLeaf"]       = isLeaf;
        t["branchLength"] = brlen;
        t["leafRow"]      = leafRow;
        t["taxonName"]    = names;
        t["newick"]       = newickOf(tree);                 // convenience for other tools
        j["tree"] = t;
    }

    // ---- the parameter values the draw was conditioned on ----
    {
        json p;
        p["insertionRate"] = tree.insertionRate;
        p["deletionRate"]  = tree.deletionRate;
        p["equilibriumFrequencies"] = tree.equilibriumFrequencies;
        if (tree.numCategories > 1)
            {
            p["gammaShape"] = mapTiProbs->getGammaShape()->getShape();
            p["categoryRates"] = mapTiProbs->getGammaShape()->getRates();
            }
        if (rateMatrix.empty() == false)
            {
            json Q = json::array();
            for (size_t i=0; i<tree.numStates; i++)
                {
                json row = json::array();
                for (size_t k=0; k<tree.numStates; k++)
                    row.push_back(rateMatrix[i * tree.numStates + k]);
                Q.push_back(row);
                }
            p["rateMatrix"] = Q;                            // as used: average rate 1
            }
        j["parameters"] = p;
    }

    j["alignment"] = { {"numColumns", (uint64_t)tree.numSegments}, {"numStates", (uint64_t)tree.numStates} };

    {
        json lins = json::array();
        for (size_t k=0; k<hist.lineages.size(); k++)
            {
            const MappedLineage& L = hist.lineages[k];
            json e;
            e["index"]  = (uint64_t)k;
            e["column"] = L.column;
            e["silent"] = (L.column < 0);
            if (tree.numCategories > 1)
                e["rateCategory"] = L.rateCategory;

            json pres = json::array();
            for (size_t i=0; i<L.presence.size(); i++)
                pres.push_back(L.presence[i] ? 1 : 0);      // vector<char> -> 0/1, not a string
            e["presence"]  = pres;
            e["nodeState"] = L.nodeState;                   // -1 where the lineage is absent
            e["nodeLink"]  = L.nodeLink;                    // -1 where the lineage is absent
            lins.push_back(e);
            }
        j["lineages"] = lins;
        j["numSilentLineages"] = (uint64_t)hist.numSilentLineages;
        j["numLinks"]          = (uint64_t)hist.numLinks;
        j["numHiddenLinks"]    = (uint64_t)hist.numHiddenLinks;
    }

    {
        json evs = json::array();
        for (size_t b=0; b<hist.events.size(); b++)
            {
            for (size_t m=0; m<hist.events[b].size(); m++)
                {
                const MappedEvent& e = hist.events[b][m];
                json o;
                o["branch"]  = (uint64_t)b;
                o["kind"]    = kindName(e.kind);
                o["time"]    = e.time;
                o["lineage"] = e.lineage;
                o["link"]    = e.link;
                if (e.kind == MappedEvent::Insertion)
                    o["after"] = e.leftLink;
                if (e.fromState >= 0)
                    o["from"] = e.fromState;
                if (e.toState >= 0)
                    o["to"] = e.toState;
                evs.push_back(o);
                }
            }
        j["events"] = evs;
    }

    return j;
}

void HistoryMapper::appendHistoryToJsonFile(const MappedHistory& hist, const std::string& path, int cognateIndex, long generation) {

    const std::string text = historyToJson(hist, cognateIndex, generation).dump();

    std::error_code ec;
    const bool exists = std::filesystem::exists(path, ec) && std::filesystem::file_size(path, ec) > 0;

    if (exists == false)
        {
        std::ofstream out(path, std::ios::binary | std::ios::trunc);
        if (out.is_open() == false)
            Msg::error("Could not create stochastic-mapping file " + path);
        out << "[\n" << text << "\n]\n";
        if (out.good() == false)
            Msg::error("Failed writing stochastic-mapping file " + path);
        return;
        }

    // locate the closing bracket, which our own writes put within the last few bytes
    std::ifstream in(path, std::ios::binary);
    if (in.is_open() == false)
        Msg::error("Could not open stochastic-mapping file " + path);
    in.seekg(0, std::ios::end);
    const std::streamoff size = in.tellg();
    const std::streamoff window = (size < 64) ? size : 64;

    std::string tail((size_t)window, '\0');
    in.seekg(size - window);
    in.read(&tail[0], window);
    in.close();

    const size_t rel = tail.find_last_of(']');
    if (rel == std::string::npos)
        Msg::error("File " + path + " does not end in a JSON array; refusing to append");
    const std::streamoff cut = (size - window) + (std::streamoff)rel;

    std::filesystem::resize_file(path, (std::uintmax_t)cut, ec);
    if (ec)
        Msg::error("Could not truncate stochastic-mapping file " + path + ": " + ec.message());

    std::ofstream out(path, std::ios::binary | std::ios::app);
    if (out.is_open() == false)
        Msg::error("Could not reopen stochastic-mapping file " + path);
    out << ",\n" << text << "\n]\n";
    if (out.good() == false)
        Msg::error("Failed appending to stochastic-mapping file " + path);
}
