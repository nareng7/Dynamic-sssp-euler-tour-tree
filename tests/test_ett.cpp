// Random link/cut tests of the Euler Tour forest against a brute-force forest.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <queue>
#include <random>
#include <set>
#include <vector>

#include "euler_tour_tree.h"

using namespace dsp;

struct BruteForest {
    int n;
    std::vector<std::set<int>> adj;
    explicit BruteForest(int n) : n(n), adj(n) {}
    std::vector<int> component(int s) const {
        std::vector<int> seen(n, 0), out;
        std::queue<int> q;
        q.push(s);
        seen[s] = 1;
        while (!q.empty()) {
            int x = q.front();
            q.pop();
            out.push_back(x);
            for (int y : adj[x]) if (!seen[y]) { seen[y] = 1; q.push(y); }
        }
        std::sort(out.begin(), out.end());
        return out;
    }
    bool connected(int u, int v) const {
        auto c = component(u);
        return std::binary_search(c.begin(), c.end(), v);
    }
};

#define CHECK(cond, msg)                                                       \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::printf("FAIL: %s (seed %u, step %d)\n", msg, seed, step);     \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

int main() {
    long long checks = 0;
    for (unsigned seed = 1; seed <= 40; ++seed) {
        std::mt19937 rng(seed);
        const int n = 2 + static_cast<int>(rng() % 60);
        EulerTourForest F(n, seed * 7919ULL);
        BruteForest B(n);
        std::vector<std::pair<int, int>> edges;
        std::vector<int> vflag(n, 0);
        std::set<std::pair<int, int>> eflag;

        for (int step = 0; step < 1500; ++step) {
            int op = static_cast<int>(rng() % 10);
            if (op < 5) {  // link
                int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
                if (u != v && !B.connected(u, v)) {
                    F.link(u, v);
                    B.adj[u].insert(v);
                    B.adj[v].insert(u);
                    edges.push_back({std::min(u, v), std::max(u, v)});
                }
            } else if (op < 8) {  // cut
                if (!edges.empty()) {
                    size_t i = rng() % edges.size();
                    auto [u, v] = edges[i];
                    if (rng() % 2) F.cut(u, v); else F.cut(v, u);  // argument order must not matter
                    edges[i] = edges.back();
                    edges.pop_back();
                    B.adj[u].erase(v);
                    B.adj[v].erase(u);
                    eflag.erase({u, v});
                }
            } else if (op == 8) {  // toggle vertex flag
                int v = static_cast<int>(rng() % n);
                vflag[v] ^= 1;
                F.setVertexFlag(v, vflag[v]);
            } else {  // toggle edge flag
                if (!edges.empty()) {
                    auto [u, v] = edges[rng() % edges.size()];
                    bool on = !eflag.count({u, v});
                    if (on) eflag.insert({u, v}); else eflag.erase({u, v});
                    F.setEdgeFlag(v, u, on);
                }
            }

            for (int t = 0; t < 5; ++t) {
                int u = static_cast<int>(rng() % n), v = static_cast<int>(rng() % n);
                CHECK(F.connected(u, v) == B.connected(u, v), "connected() mismatch");
                ++checks;
            }
            int v = static_cast<int>(rng() % n);
            auto comp = B.component(v);
            CHECK(F.treeSize(v) == static_cast<int>(comp.size()), "treeSize() mismatch");
            auto tv = F.treeVertices(v);
            std::sort(tv.begin(), tv.end());
            CHECK(tv == comp, "treeVertices() mismatch");

            int fv = F.findFlaggedVertex(v);
            bool anyV = false;
            for (int x : comp) anyV |= vflag[x] != 0;
            CHECK((fv >= 0) == anyV, "findFlaggedVertex existence mismatch");
            if (fv >= 0) {
                CHECK(vflag[fv] && std::binary_search(comp.begin(), comp.end(), fv),
                      "findFlaggedVertex returned wrong vertex");
            }
            auto fe = F.findFlaggedEdge(v);
            bool anyE = false;
            for (auto& e : eflag)
                anyE |= std::binary_search(comp.begin(), comp.end(), e.first);
            CHECK((fe.first >= 0) == anyE, "findFlaggedEdge existence mismatch");
            if (fe.first >= 0) {
                CHECK(eflag.count({std::min(fe.first, fe.second), std::max(fe.first, fe.second)}),
                      "findFlaggedEdge returned unflagged edge");
            }
            checks += 5;
            if (step % 50 == 0) CHECK(F.validate(), "treap structure invalid");
        }
        int step = -1;
        CHECK(F.validate(), "treap structure invalid at end");
    }
    std::printf("test_ett: ALL PASSED (%lld checks, 40 random forests x 1500 operations)\n", checks);
    return 0;
}
