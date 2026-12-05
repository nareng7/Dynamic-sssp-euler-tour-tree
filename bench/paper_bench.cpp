// Benchmark: runs one method (dijkstra, rr or ett) on one graph and writes CSV rows.
// Updates alternate between deleting a random edge and re-inserting a deleted one.
// Example: ./paper_bench --graph file:data/USA-road-d.NY.gr --method ett --updates 1000 --queries 10
// Options: --checkpoints 1000,5000  --run 1  --label NAME  --out results/x.csv
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#include <sys/resource.h>
#if defined(__APPLE__)
#include <mach/mach.h>
#else
#include <unistd.h>
#endif

#include "dimacs_loader.h"
#include "dynamic_sssp.h"
#include "naive_dijkstra.h"
#include "rr_sssp.h"
#include "static_connectivity.h"

using namespace dsp;
using Clock = std::chrono::steady_clock;
using Edges = std::vector<std::tuple<int, int, Weight>>;

static double nowRssMB() {
#if defined(__APPLE__)
    mach_task_basic_info info;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&info, &count) != KERN_SUCCESS) return 0;
    return info.resident_size / (1024.0 * 1024.0);
#else
    long pages = 0, res = 0;
    FILE* f = std::fopen("/proc/self/statm", "r");
    if (!f) return 0;
    if (std::fscanf(f, "%ld %ld", &pages, &res) != 2) res = 0;
    std::fclose(f);
    return res * (double)sysconf(_SC_PAGESIZE) / (1024.0 * 1024.0);
#endif
}
static double peakRssMB() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#if defined(__APPLE__)
    return ru.ru_maxrss / (1024.0 * 1024.0);  // bytes on macOS
#else
    return ru.ru_maxrss / 1024.0;  // kilobytes on Linux
#endif
}

static Edges randomGraph(int n, int m, std::mt19937_64& rng) {
    Edges E;
    Graph seen(n);
    auto w = [&]() { return static_cast<Weight>(1 + rng() % 100); };
    for (int v = 1; v < n; ++v) {
        int u = static_cast<int>(rng() % v);
        Weight x = w();
        seen.insertEdge(u, v, x);
        E.emplace_back(u, v, x);
    }
    while (static_cast<int>(E.size()) < m) {
        int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
        Weight x = w();
        if (seen.insertEdge(u, v, x)) E.emplace_back(u, v, x);
    }
    return E;
}
static Edges gridGraph(int side, std::mt19937_64& rng) {
    Edges E;
    auto id = [side](int r, int c) { return r * side + c; };
    for (int r = 0; r < side; ++r)
        for (int c = 0; c < side; ++c) {
            if (c + 1 < side) E.emplace_back(id(r, c), id(r, c + 1), static_cast<Weight>(1 + rng() % 100));
            if (r + 1 < side) E.emplace_back(id(r, c), id(r + 1, c), static_cast<Weight>(1 + rng() % 100));
        }
    return E;
}

struct Update { bool del; int u, v; Weight w; };

static std::vector<Update> makeUpdates(const Edges& E, int count, bool keepWeights, std::mt19937_64& rng) {
    std::vector<std::tuple<int, int, Weight>> present(E.begin(), E.end()), deleted;
    std::vector<Update> U;
    U.reserve(count);
    for (int k = 0; k < count; ++k) {
        bool isDelete = (k % 2 == 0) || deleted.empty();
        int u, v;
        Weight w = 0, w0 = 0;
        if (isDelete) {
            size_t i = rng() % present.size();
            std::tie(u, v, w0) = present[i];
            deleted.push_back(present[i]);
            present[i] = present.back();
            present.pop_back();
        } else {
            size_t i = rng() % deleted.size();
            std::tie(u, v, w0) = deleted[i];
            deleted[i] = deleted.back();
            deleted.pop_back();
            w = keepWeights ? w0 : static_cast<Weight>(1 + rng() % 100);
            present.emplace_back(u, v, w0);
        }
        U.push_back({isDelete, u, v, w});
    }
    return U;
}

[[noreturn]] static void die(const std::string& m) { std::fprintf(stderr, "ERROR: %s\n", m.c_str()); std::exit(1); }

int main(int argc, char** argv) {
    std::string graphSpec, method, label, outPath, cpList;
    int updates = 1000, queries = 0, run = 1;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { if (i + 1 >= argc) die("missing value for " + a); return std::string(argv[++i]); };
        if (a == "--graph") graphSpec = next();
        else if (a == "--method") method = next();
        else if (a == "--updates") updates = std::atoi(next().c_str());
        else if (a == "--queries") queries = std::atoi(next().c_str());
        else if (a == "--run") run = std::atoi(next().c_str());
        else if (a == "--label") label = next();
        else if (a == "--out") outPath = next();
        else if (a == "--checkpoints") cpList = next();
        else die("unknown option " + a);
    }
    if (method != "dijkstra" && method != "rr" && method != "ett") die("--method must be dijkstra, rr or ett");
    if (updates < 2) die("--updates must be at least 2");

    // graph and update sequence (same for every method)
    int n = 0;
    Edges E;
    std::string family;
    std::vector<Update> U;
    if (graphSpec.rfind("random:", 0) == 0) {
        n = std::atoi(graphSpec.c_str() + 7);
        std::mt19937_64 rng(12345 + n);
        E = randomGraph(n, 3 * n, rng);
        U = makeUpdates(E, updates, false, rng);
        family = "random";
    } else if (graphSpec.rfind("grid:", 0) == 0) {
        int side = std::atoi(graphSpec.c_str() + 5);
        n = side * side;
        std::mt19937_64 rng(777 + side);
        E = gridGraph(side, rng);
        U = makeUpdates(E, updates, false, rng);
        family = "grid";
    } else if (graphSpec.rfind("file:", 0) == 0) {
        std::string err;
        if (!loadDimacs(graphSpec.substr(5), n, E, err)) die(err);
        std::mt19937_64 rng(2026);
        U = makeUpdates(E, updates, true, rng);
        family = "road";
    } else die("--graph must be random:N, grid:SIDE or file:PATH");
    if (label.empty()) label = family + "_" + std::to_string(n);
    const int src = 0;

    std::mt19937_64 qrng(99);  // same questions for every method
    std::vector<std::pair<int, int>> Q(static_cast<size_t>(updates) * queries);
    for (auto& p : Q) p = {static_cast<int>(qrng() % n), static_cast<int>(qrng() % n)};

    std::vector<int> cps;
    if (!cpList.empty()) { std::stringstream ss(cpList); std::string t; while (std::getline(ss, t, ',')) cps.push_back(std::atoi(t.c_str())); }
    if (cps.empty() || cps.back() != updates) cps.push_back(updates);

    // build
    const double baseMB = nowRssMB();
    auto tb = Clock::now();
    Graph naiveG(1);
    ComponentLabels labels(n);
    RRSSSP* rr = nullptr;
    DynamicSSSP* dyn = nullptr;
    if (method == "dijkstra") { naiveG = Graph(n); for (auto& [u, v, w] : E) naiveG.insertEdge(u, v, w); }
    else if (method == "rr") { rr = new RRSSSP(n, src); rr->build(E); }
    else { dyn = new DynamicSSSP(n, src); dyn->build(E); }
    const double buildMs = std::chrono::duration<double, std::milli>(Clock::now() - tb).count();
    const double builtMB = nowRssMB();
    DijkstraResult last;
    if (method == "dijkstra") last = naiveDijkstra(naiveG, src);
    auto graphOf = [&]() -> const Graph& { return method == "dijkstra" ? naiveG : (rr ? rr->graph() : dyn->graph()); };

    // run
    double sumUpd = 0, sumL1 = 0, sumL2 = 0, sumQ = 0, sumK = 0, sumSettled = 0, winUpd = 0;
    long long ins = 0, caseA = 0, caseB = 0, cut = 0, yes = 0;
    int winStart = 0;
    size_t ci = 0;
    FILE* out = outPath.empty() ? stdout : std::fopen(outPath.c_str(), "a");
    if (!out) die("cannot open " + outPath);

    for (int k = 0; k < updates; ++k) {
        const Update& up = U[k];
        auto t0 = Clock::now();
        if (method == "dijkstra") {
            if (up.del) naiveG.deleteEdge(up.u, up.v); else naiveG.insertEdge(up.u, up.v, up.w);
            last = naiveDijkstra(naiveG, src);
        } else if (rr) {
            if (up.del) rr->deleteEdge(up.u, up.v); else rr->insertEdge(up.u, up.v, up.w);
        } else {
            if (up.del) dyn->deleteEdge(up.u, up.v); else dyn->insertEdge(up.u, up.v, up.w);
        }
        double us = std::chrono::duration<double, std::micro>(Clock::now() - t0).count();
        sumUpd += us; winUpd += us;
        if (method != "ett") labels.markDirty();

        if (queries > 0) {
            auto tq = Clock::now();
            const auto* q = &Q[static_cast<size_t>(k) * queries];
            long long y = 0;
            if (dyn) { for (int j = 0; j < queries; ++j) y += dyn->connectivity().connected(q[j].first, q[j].second); }
            else { const Graph& g = graphOf(); for (int j = 0; j < queries; ++j) y += labels.connected(g, q[j].first, q[j].second); }
            sumQ += std::chrono::duration<double, std::micro>(Clock::now() - tq).count();
            yes += y;
        }

        if (up.del) {
            bool tree = false, co = false;
            if (dyn) { tree = dyn->lastStats().spTreeEdge; co = dyn->lastStats().cutOff; sumK += dyn->lastStats().affected; }
            else if (rr) { tree = rr->lastStats().spTreeEdge; sumK += rr->lastStats().affected; }
            if (method != "dijkstra") { if (tree) { ++caseB; if (co) ++cut; } else ++caseA; }
        } else {
            ++ins;
            if (dyn) sumK += dyn->lastStats().affected; else if (rr) sumK += rr->lastStats().affected;
        }
        if (dyn) { sumL1 += dyn->lastStats().connNs / 1000.0; sumL2 += dyn->lastStats().distNs / 1000.0; }
        if (method == "dijkstra") sumSettled += static_cast<double>(last.nodesSettled);

        const int done = k + 1;
        if (method != "dijkstra" && (done % 50 == 0 || done == updates)) {  // correctness check (not timed)
            DijkstraResult ref = naiveDijkstra(graphOf(), src);
            const auto& d = rr ? rr->distances() : dyn->distances();
            if (ref.dist != d) die("distance mismatch after update " + std::to_string(done));
        }
        if (ci < cps.size() && done == cps[ci]) {
            const std::vector<Weight>& d = method == "dijkstra" ? last.dist : (rr ? rr->distances() : dyn->distances());
            unsigned long long cs = 1469598103934665603ULL;
            for (Weight x : d) { cs ^= static_cast<unsigned long long>(x); cs *= 1099511628211ULL; }
            double nowMB = nowRssMB();
            std::fprintf(out,
                "%s,%s,%d,%zu,%s,%d,%d,%d,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f,%.1f,%.2f,%.2f,%.2f,%.2f,%.1f,%lld,%lld,%lld,%lld,%lld,%016llx\n",
                label.c_str(), family.c_str(), n, E.size(), method.c_str(), run, queries, done,
                sumUpd / done, winUpd / (done - winStart), sumL1 / done, sumL2 / done, sumQ / done,
                (sumUpd + sumQ) / done, sumK / done, sumSettled / done,
                baseMB, builtMB - baseMB, nowMB - baseMB, peakRssMB() - baseMB, buildMs,
                ins, caseA, caseB, cut, yes, cs);
            std::fflush(out);
            winUpd = 0; winStart = done; ++ci;
        }
    }
    if (out != stdout) std::fclose(out);
    return 0;
}
