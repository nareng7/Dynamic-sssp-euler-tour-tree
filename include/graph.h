// Weighted undirected simple graph with O(1) expected edge insert/delete.
#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace dsp {

using Weight = long long;
// INF / 4 so that INF + w never overflows.
constexpr Weight INF = std::numeric_limits<Weight>::max() / 4;

// Key of edge {u, v}: (min << 32) | max.
inline uint64_t edgeKey(int u, int v) {
    if (u > v) std::swap(u, v);
    return (static_cast<uint64_t>(u) << 32) | static_cast<uint32_t>(v);
}

struct AdjEntry {
    int to;
    Weight w;
};

class Graph {
public:
    explicit Graph(int n) : n_(n), adj_(n) {}

    int numVertices() const { return n_; }
    size_t numEdges() const { return info_.size(); }

    bool hasEdge(int u, int v) const { return info_.count(edgeKey(u, v)) > 0; }

    Weight weight(int u, int v) const {
        auto it = info_.find(edgeKey(u, v));
        return it == info_.end() ? INF : it->second.w;
    }

    const std::vector<AdjEntry>& neighbors(int u) const { return adj_[u]; }

    bool insertEdge(int u, int v, Weight w) {
        if (u == v || hasEdge(u, v)) return false;
        int a = std::min(u, v), b = std::max(u, v);
        EdgeInfo e;
        e.w = w;
        e.posA = static_cast<int>(adj_[a].size());
        e.posB = static_cast<int>(adj_[b].size());
        adj_[a].push_back({b, w});
        adj_[b].push_back({a, w});
        info_.emplace(edgeKey(a, b), e);
        return true;
    }

    bool deleteEdge(int u, int v) {
        auto it = info_.find(edgeKey(u, v));
        if (it == info_.end()) return false;
        int a = std::min(u, v), b = std::max(u, v);
        EdgeInfo e = it->second;
        info_.erase(it);
        removeFromList(a, e.posA);
        removeFromList(b, e.posB);
        return true;
    }

private:
    // posA, posB = index of this edge in adj_[min] and adj_[max]
    struct EdgeInfo {
        Weight w;
        int posA;
        int posB;
    };

    // O(1) removal: move the last entry into the hole.
    void removeFromList(int x, int pos) {
        std::vector<AdjEntry>& list = adj_[x];
        int last = static_cast<int>(list.size()) - 1;
        if (pos != last) {
            list[pos] = list[last];
            int y = list[pos].to;
            EdgeInfo& moved = info_.at(edgeKey(x, y));
            if (x < y) moved.posA = pos; else moved.posB = pos;
        }
        list.pop_back();
    }

    int n_;
    std::vector<std::vector<AdjEntry>> adj_;
    std::unordered_map<uint64_t, EdgeInfo> info_;
};

}  // namespace dsp
