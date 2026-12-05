// Random insert/delete tests of dynamic connectivity against BFS, with invariant checks.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "dynamic_connectivity.h"

using namespace dsp;

struct BruteGraph {
    int n;
    std::vector<std::set<int>> adj;
    explicit BruteGraph(int n) : n(n), adj(n) {}
    std::vector<int> labels() const {
        std::vector<int> lab(n, -1);
        int c = 0;
        for (int s = 0; s < n; ++s) {
            if (lab[s] >= 0) continue;
            std::queue<int> q;
            q.push(s);
            lab[s] = c;
            while (!q.empty()) {
                int x = q.front();
                q.pop();
                for (int y : adj[x]) if (lab[y] < 0) { lab[y] = c; q.push(y); }
            }
            ++c;
        }
        return lab;
    }
};

static long long g_checks = 0;
static int g_maxLevelSeen = 0;

static void fullCheck(const DynamicConnectivity& D, const BruteGraph& B,
                      unsigned seed, int step, bool invariants) {
    auto lab = B.labels();
    std::vector<int> sz(B.n, 0);
    for (int v = 0; v < B.n; ++v) sz[lab[v]]++;
    for (int u = 0; u < B.n; ++u) {
        if (D.componentSize(u) != sz[lab[u]]) {
            std::printf("FAIL: componentSize mismatch (seed %u step %d)\n", seed, step);
            std::exit(1);
        }
        for (int v = u + 1; v < B.n; ++v) {
            if (D.connected(u, v) != (lab[u] == lab[v])) {
                std::printf("FAIL: connected(%d,%d) mismatch (seed %u step %d)\n", u, v, seed, step);
                std::exit(1);
            }
            ++g_checks;
        }
    }
    if (invariants) {
        std::string why;
        if (!D.checkInvariants(&why)) {
            std::printf("FAIL: invariant broken: %s (seed %u step %d)\n", why.c_str(), seed, step);
            std::exit(1);
        }
    }
    for (int u = 0; u < B.n; ++u)
        for (int v : B.adj[u]) g_maxLevelSeen = std::max(g_maxLevelSeen, D.level(u, v));
}

int main() {
    long long deletions = 0, treeDeletions = 0, replacements = 0;

    // random graphs, mixed inserts and deletes
    for (unsigned seed = 1; seed <= 60; ++seed) {
        std::mt19937 rng(seed);
        const int n = 2 + static_cast<int>(rng() % 40);
        DynamicConnectivity D(n);
        BruteGraph B(n);
        std::vector<std::pair<int, int>> present;
        const int insertBias = 4 + static_cast<int>(rng() % 5);
        for (int step = 0; step < 800; ++step) {
            bool doInsert = present.empty() || static_cast<int>(rng() % 10) < insertBias;
            if (doInsert) {
                int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
                bool ok = D.insertEdge(u, v);
                bool expect = (u != v) && !B.adj[u].count(v);
                if (ok != expect) { std::printf("FAIL: insert return value (seed %u)\n", seed); return 1; }
                if (ok) {
                    B.adj[u].insert(v);
                    B.adj[v].insert(u);
                    present.push_back({u, v});
                }
            } else {
                size_t i = rng() % present.size();
                auto [u, v] = present[i];
                present[i] = present.back();
                present.pop_back();
                auto r = D.deleteEdge(v, u);
                if (!r.existed) { std::printf("FAIL: delete of existing edge (seed %u)\n", seed); return 1; }
                ++deletions;
                if (r.wasTreeEdge) ++treeDeletions;
                if (r.replaced) ++replacements;
                B.adj[u].erase(v);
                B.adj[v].erase(u);
            }
            fullCheck(D, B, seed, step, /*invariants=*/true);
        }
    }

    // dense graph deleted edge by edge (many promotions)
    for (unsigned seed = 100; seed < 110; ++seed) {
        std::mt19937 rng(seed);
        const int n = 64;
        DynamicConnectivity D(n);
        BruteGraph B(n);
        std::vector<std::pair<int, int>> present;
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v)
                if (rng() % 4 == 0) {
                    D.insertEdge(u, v);
                    B.adj[u].insert(v);
                    B.adj[v].insert(u);
                    present.push_back({u, v});
                }
        std::shuffle(present.begin(), present.end(), rng);
        int step = 0;
        for (auto [u, v] : present) {
            auto r = D.deleteEdge(u, v);
            ++deletions;
            if (r.wasTreeEdge) ++treeDeletions;
            if (r.replaced) ++replacements;
            B.adj[u].erase(v);
            B.adj[v].erase(u);
            fullCheck(D, B, seed, step, /*invariants=*/(step % 10 == 0));
            ++step;
        }
    }

    std::printf("test_connectivity: ALL PASSED\n");
    std::printf("  %lld pairwise connectivity checks against BFS\n", g_checks);
    std::printf("  %lld deletions (%lld of tree edges, %lld replacement edges found)\n",
                deletions, treeDeletions, replacements);
    std::printf("  highest edge level reached: %d  (levels > 0 prove promotions happened)\n",
                g_maxLevelSeen);
    return 0;
}
