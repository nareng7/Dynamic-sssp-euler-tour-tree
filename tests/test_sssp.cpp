// Random update tests: distances compared with Dijkstra after every update.
#include <cstdio>
#include <cstdlib>
#include <random>
#include <tuple>
#include <vector>

#include "dynamic_sssp.h"
#include "naive_dijkstra.h"

using namespace dsp;

static long long g_updates = 0, g_vertexChecks = 0;
static long long g_caseA = 0, g_caseB = 0, g_cutOff = 0, g_inserts = 0;

static void verify(const DynamicSSSP& D, unsigned seed, long long step) {
    DijkstraResult ref = naiveDijkstra(D.graph(), D.source());
    for (int v = 0; v < D.graph().numVertices(); ++v) {
        if (D.distance(v) != ref.dist[v]) {
            std::printf("FAIL: dist[%d] = %lld, expected %lld (seed %u, step %lld)\n", v,
                        D.distance(v), ref.dist[v], seed, step);
            std::exit(1);
        }
        ++g_vertexChecks;
        bool reach = ref.dist[v] < INF;
        if (D.connectivity().connected(D.source(), v) != reach) {
            std::printf("FAIL: connectivity disagrees with reachability (seed %u)\n", seed);
            std::exit(1);
        }
    }
    if (!D.validateTree()) {
        std::printf("FAIL: shortest-path tree invalid (seed %u, step %lld)\n", seed, step);
        std::exit(1);
    }
}

static void tally(const DynamicSSSP& D) {
    const auto& s = D.lastStats();
    if (!s.changedGraph) return;
    ++g_updates;
    if (s.isInsert) ++g_inserts;
    else if (!s.spTreeEdge) ++g_caseA;
    else { ++g_caseB; if (s.cutOff) ++g_cutOff; }
}

// One random run; if startEmpty the graph is built by insertions only.
static void run(unsigned seed, int n, int initialEdges, int steps, int maxW, bool startEmpty) {
    std::mt19937 rng(seed);
    int src = static_cast<int>(rng() % n);
    DynamicSSSP D(n, src);
    std::vector<std::pair<int, int>> present;

    auto randW = [&]() { return static_cast<Weight>(rng() % (maxW + 1)); };

    std::vector<std::tuple<int, int, Weight>> init;
    for (int k = 0; k < initialEdges; ++k) {
        int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
        init.emplace_back(u, v, randW());
    }
    if (startEmpty) {
        long long step = 0;
        for (auto& [u, v, w] : init) {
            if (D.insertEdge(u, v, w)) present.push_back({u, v});
            tally(D);
            verify(D, seed, step++);
        }
    } else {
        D.build(init);
        Graph tmp(n);
        for (auto& [u, v, w] : init) if (tmp.insertEdge(u, v, w)) present.push_back({u, v});
        verify(D, seed, -1);
    }

    for (long long step = 0; step < steps; ++step) {
        int op = static_cast<int>(rng() % 10);
        if (op < 4 || present.empty()) {  // insert
            int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
            bool expect = (u != v) && !D.graph().hasEdge(u, v);
            bool ok = D.insertEdge(u, v, randW());
            if (ok != expect) { std::printf("FAIL: insert return (seed %u)\n", seed); std::exit(1); }
            if (ok) present.push_back({u, v});
        } else if (op < 8) {  // delete
            size_t i = rng() % present.size();
            auto [u, v] = present[i];
            present[i] = present.back();
            present.pop_back();
            if (!D.deleteEdge(v, u)) { std::printf("FAIL: delete return (seed %u)\n", seed); std::exit(1); }
        } else {  // weight change = delete + insert
            auto [u, v] = present[rng() % present.size()];
            D.deleteEdge(u, v);
            tally(D);
            verify(D, seed, step);
            D.insertEdge(u, v, randW());
        }
        tally(D);
        verify(D, seed, step);
    }
}

int main() {
    // many small graphs, both construction styles, weights 0..10
    for (unsigned seed = 1; seed <= 150; ++seed) {
        std::mt19937 r(seed * 31u);
        int n = 2 + static_cast<int>(r() % 60);
        int m = static_cast<int>(r() % (3 * n + 1));
        run(seed, n, m, 600, 10, seed % 2 == 0);
    }
    // a few bigger graphs, wider weights
    for (unsigned seed = 1000; seed < 1005; ++seed) run(seed, 1500, 4500, 4000, 100, false);
    // sparse graphs (many cut-offs)
    for (unsigned seed = 2000; seed < 2010; ++seed) run(seed, 300, 330, 3000, 20, false);

    std::printf("test_sssp: ALL PASSED\n");
    std::printf("  %lld updates, every one verified against a fresh Dijkstra (%lld vertex distance checks)\n",
                g_updates, g_vertexChecks);
    std::printf("  insertions: %lld | deletions of edges NOT on the shortest-path tree (case A): %lld\n"
                "  deletions of edges ON the shortest-path tree (case B): %lld, of which cut off by layer 1: %lld\n",
                g_inserts, g_caseA, g_caseB, g_cutOff);
    return 0;
}
