// Fully dynamic connectivity: level scheme of Holm, de Lichtenberg and Thorup
// on Euler Tour Trees. Updates O(log^2 n) amortized, queries O(log n).
#pragma once

#include <cassert>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "euler_tour_tree.h"
#include "graph.h"

namespace dsp {

class DynamicConnectivity {
public:
    struct DeleteResult {
        bool existed = false;
        bool wasTreeEdge = false;
        bool replaced = false;
        int repU = -1, repV = -1;
        int levelsSearched = 0;
        int edgesPromoted = 0;
    };

    explicit DynamicConnectivity(int n) : n_(n) {
        maxLevel_ = 0;
        while ((2LL << maxLevel_) <= n) ++maxLevel_;  // floor(log2 n)
        F_.resize(maxLevel_ + 1);
        nonTree_.resize(maxLevel_ + 1);
        forest(0);
    }

    int numVertices() const { return n_; }
    int maxLevel() const { return maxLevel_; }

    bool connected(int u, int v) const { return F_[0]->connected(u, v); }
    int componentSize(int v) const { return F_[0]->treeSize(v); }
    bool hasEdge(int u, int v) const { return edges_.count(edgeKey(u, v)) > 0; }
    bool isTreeEdge(int u, int v) const {
        auto it = edges_.find(edgeKey(u, v));
        return it != edges_.end() && it->second.isTree;
    }
    int level(int u, int v) const {
        auto it = edges_.find(edgeKey(u, v));
        return it == edges_.end() ? -1 : it->second.level;
    }

    bool insertEdge(int u, int v) {
        if (u == v || hasEdge(u, v)) return false;
        if (!forest(0).connected(u, v)) {
            forest(0).link(u, v);
            forest(0).setEdgeFlag(u, v, true);
            edges_[edgeKey(u, v)] = {0, true};
        } else {
            edges_[edgeKey(u, v)] = {0, false};
            addNonTree(0, u, v);
        }
        return true;
    }

    DeleteResult deleteEdge(int u, int v) {
        DeleteResult res;
        auto it = edges_.find(edgeKey(u, v));
        if (it == edges_.end()) return res;
        res.existed = true;
        const EdgeState st = it->second;
        edges_.erase(it);

        if (!st.isTree) {
            removeNonTree(st.level, u, v);
            return res;
        }

        res.wasTreeEdge = true;
        for (int i = 0; i <= st.level; ++i) forest(i).cut(u, v);

        for (int i = st.level; i >= 0; --i) {  // search from level l down to 0
            ++res.levelsSearched;
            EulerTourForest& Fi = forest(i);
            int small = u, big = v;
            if (Fi.treeSize(small) > Fi.treeSize(big)) std::swap(small, big);

            // Promote the level-i tree edges of the smaller piece.
            while (true) {
                auto [x, y] = Fi.findFlaggedEdge(small);
                if (x < 0) break;
                assert(i + 1 <= maxLevel_);
                Fi.setEdgeFlag(x, y, false);
                edges_[edgeKey(x, y)].level = i + 1;
                forest(i + 1).link(x, y);
                forest(i + 1).setEdgeFlag(x, y, true);
                ++res.edgesPromoted;
            }

            // Scan the level-i non-tree edges touching the smaller piece.
            while (true) {
                int x = Fi.findFlaggedVertex(small);
                if (x < 0) break;
                while (!nonTree_[i][x].empty()) {
                    int y = *nonTree_[i][x].begin();
                    removeNonTree(i, x, y);
                    if (!Fi.connected(x, y)) {
                        // replacement found
                        edges_[edgeKey(x, y)] = {i, true};
                        for (int j = 0; j <= i; ++j) forest(j).link(x, y);
                        Fi.setEdgeFlag(x, y, true);
                        res.replaced = true;
                        res.repU = x;
                        res.repV = y;
                        return res;
                    }
                    // both ends in the smaller piece: promote
                    assert(i + 1 <= maxLevel_);
                    edges_[edgeKey(x, y)].level = i + 1;
                    addNonTree(i + 1, x, y);
                    ++res.edgesPromoted;
                }
            }
        }
        return res;  // no replacement found
    }

    // Consistency check used by the tests.
    bool checkInvariants(std::string* why = nullptr) const {
        auto fail = [&](const char* m) { if (why) *why = m; return false; };
        for (const auto& [key, st] : edges_) {
            int u = static_cast<int>(key >> 32), v = static_cast<int>(key & 0xffffffffu);
            if (st.level < 0 || st.level > maxLevel_) return fail("edge level out of range");
            if (st.isTree) {
                for (int i = 0; i <= maxLevel_; ++i) {
                    bool in = F_[i] && F_[i]->hasEdge(u, v);
                    if (in != (i <= st.level)) return fail("tree edge missing from / extra in some F[i]");
                }
                if (!F_[st.level]->edgeFlag(u, v)) return fail("tree edge flag not set at its level");
                for (int i = 0; i < st.level; ++i)
                    if (F_[i]->edgeFlag(u, v)) return fail("tree edge flagged at wrong level");
            } else {
                if (!F_[st.level] || !F_[st.level]->connected(u, v))
                    return fail("non-tree edge endpoints not connected in F[level]");
                if (!nonTree_[st.level][u].count(v) || !nonTree_[st.level][v].count(u))
                    return fail("non-tree edge missing from its level list");
            }
        }
        for (int i = 0; i <= maxLevel_; ++i) {
            if (!F_[i]) continue;
            long long cap = static_cast<long long>(n_) >> i;
            for (int v = 0; v < n_; ++v) {
                if (F_[i]->treeSize(v) > cap) return fail("SIZE INVARIANT violated: tree in F[i] > n/2^i");
                bool hasNT = !nonTree_[i].empty() && !nonTree_[i][v].empty();
                if (F_[i]->vertexFlag(v) != hasNT) return fail("vertex flag inconsistent");
            }
            if (!F_[i]->validate()) return fail("Euler tour treap structure invalid");
        }
        return true;
    }

private:
    struct EdgeState {
        int level;
        bool isTree;
    };

    EulerTourForest& forest(int i) {
        if (!F_[i]) {
            F_[i] = std::make_unique<EulerTourForest>(n_, 0x9E3779B97F4A7C15ULL + 7919ULL * (i + 1));
            nonTree_[i].resize(n_);
        }
        return *F_[i];
    }

    void addNonTree(int i, int u, int v) {
        EulerTourForest& Fi = forest(i);
        nonTree_[i][u].insert(v);
        nonTree_[i][v].insert(u);
        Fi.setVertexFlag(u, true);
        Fi.setVertexFlag(v, true);
    }

    void removeNonTree(int i, int u, int v) {
        nonTree_[i][u].erase(v);
        nonTree_[i][v].erase(u);
        if (nonTree_[i][u].empty()) F_[i]->setVertexFlag(u, false);
        if (nonTree_[i][v].empty()) F_[i]->setVertexFlag(v, false);
    }

    int n_;
    int maxLevel_;
    std::vector<std::unique_ptr<EulerTourForest>> F_;  // F_[i]: tree edges of level >= i
    std::vector<std::vector<std::unordered_set<int>>> nonTree_;  // nonTree_[i][v]: non-tree edges of level i at v
    std::unordered_map<uint64_t, EdgeState> edges_;
};

}  // namespace dsp
