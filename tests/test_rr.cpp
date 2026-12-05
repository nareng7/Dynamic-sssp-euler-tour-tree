// Tests for the RR baseline and the static connectivity baselines.
#include <cstdio>
#include <cstdlib>
#include <random>
#include <tuple>
#include <utility>
#include <vector>

#include "dynamic_sssp.h"
#include "naive_dijkstra.h"
#include "rr_sssp.h"
#include "static_connectivity.h"

using namespace dsp;

static long long g_updates = 0, g_distChecks = 0, g_queryChecks = 0, g_cutoffs = 0;

[[noreturn]] static void fail(const char* what, unsigned seed, int step) {
    std::printf("FAIL: %s (seed %u, step %d)\n", what, seed, step);
    std::exit(1);
}

static void check(RRSSSP& rr, DynamicSSSP& ett, BfsQuery& bfs, ComponentLabels& labels,
                  std::mt19937& rng, int n, int src, unsigned seed, int step) {
    DijkstraResult ref = naiveDijkstra(rr.graph(), src);
    if (rr.distances() != ref.dist) fail("RR distances != Dijkstra", seed, step);
    if (ett.distances() != ref.dist) fail("ETT distances != Dijkstra", seed, step);
    g_distChecks += 2LL * n;
    labels.markDirty();
    for (int i = 0; i < 20; ++i) {
        int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
        bool truth = ett.connectivity().connected(u, v);
        if (bfs.connected(rr.graph(), u, v) != truth) fail("BFS query != ETT connectivity", seed, step);
        if (labels.connected(rr.graph(), u, v) != truth) fail("component labels != ETT connectivity", seed, step);
        g_queryChecks += 2;
    }
}

static void run(unsigned seed, int n, int initialEdges, int steps, int maxW) {
    std::mt19937 rng(seed);
    const int src = static_cast<int>(rng() % n);
    auto randW = [&]() { return static_cast<Weight>(rng() % (maxW + 1)); };

    std::vector<std::tuple<int, int, Weight>> init;
    for (int k = 0; k < initialEdges; ++k) {
        int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
        init.emplace_back(u, v, randW());
    }
    RRSSSP rr(n, src);
    DynamicSSSP ett(n, src);
    rr.build(init);
    ett.build(init);
    std::vector<std::pair<int, int>> present;
    {
        Graph tmp(n);
        for (auto& [u, v, w] : init) if (tmp.insertEdge(u, v, w)) present.push_back({u, v});
    }
    BfsQuery bfs(n);
    ComponentLabels labels(n);
    check(rr, ett, bfs, labels, rng, n, src, seed, -1);

    for (int step = 0; step < steps; ++step) {
        int op = static_cast<int>(rng() % 10);
        if (op < 4 || present.empty()) {
            int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
            Weight w = randW();
            bool a = rr.insertEdge(u, v, w), b = ett.insertEdge(u, v, w);
            if (a != b) fail("insert return values differ", seed, step);
            if (a) { present.push_back({u, v}); ++g_updates; }
        } else if (op < 8) {
            size_t i = rng() % present.size();
            auto [u, v] = present[i];
            present[i] = present.back();
            present.pop_back();
            if (!rr.deleteEdge(u, v) || !ett.deleteEdge(v, u)) fail("delete of existing edge failed", seed, step);
            if (ett.lastStats().cutOff) ++g_cutoffs;
            ++g_updates;
        } else {
            auto [u, v] = present[rng() % present.size()];
            rr.deleteEdge(u, v);
            ett.deleteEdge(u, v);
            if (ett.lastStats().cutOff) ++g_cutoffs;
            check(rr, ett, bfs, labels, rng, n, src, seed, step);
            Weight w = randW();
            rr.insertEdge(u, v, w);
            ett.insertEdge(u, v, w);
            g_updates += 2;
        }
        check(rr, ett, bfs, labels, rng, n, src, seed, step);
    }
}

int main() {
    for (unsigned seed = 1; seed <= 100; ++seed) {
        std::mt19937 r(seed * 17u);
        int n = 2 + static_cast<int>(r() % 60);
        int m = static_cast<int>(r() % (3 * n + 1));
        run(seed, n, m, 500, 10);
    }
    for (unsigned seed = 500; seed < 505; ++seed) run(seed, 1000, 3000, 2000, 100);
    for (unsigned seed = 600; seed < 610; ++seed) run(seed, 300, 330, 2000, 20);  // sparse: many cut-offs
    std::printf("test_phase1: ALL PASSED\n");
    std::printf("  %lld updates; %lld distance checks (RR and ETT vs Dijkstra); "
                "%lld query checks (BFS and labels vs ETT); %lld cut-off deletions\n",
                g_updates, g_distChecks, g_queryChecks, g_cutoffs);
    return 0;
}
