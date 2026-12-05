// Ramalingam-Reps style baseline: Layer 2 of DynamicSSSP without the
// connectivity layer.
#pragma once

#include <chrono>
#include <functional>
#include <queue>
#include <tuple>
#include <utility>
#include <vector>

#include "graph.h"
#include "naive_dijkstra.h"

namespace dsp {

class RRSSSP {
public:
    struct UpdateStats {
        bool isInsert = false;
        bool changedGraph = false;
        bool spTreeEdge = false;
        long long affected = 0;
    };

    RRSSSP(int n, int source)
        : g_(n), src_(source), dist_(n, INF), parent_(n, -1), childIdx_(n, -1),
          children_(n), inR_(n, 0) {
        dist_[src_] = 0;
    }

    void build(const std::vector<std::tuple<int, int, Weight>>& edges) {
        for (auto& [u, v, w] : edges) g_.insertEdge(u, v, w);
        DijkstraResult r = naiveDijkstra(g_, src_);
        for (int v = 0; v < g_.numVertices(); ++v) {
            dist_[v] = r.dist[v];
            if (r.parent[v] >= 0) attach(v, r.parent[v]);
        }
    }

    const std::vector<Weight>& distances() const { return dist_; }
    const Graph& graph() const { return g_; }
    const UpdateStats& lastStats() const { return stats_; }

    bool insertEdge(int u, int v, Weight w) {
        stats_ = UpdateStats();
        stats_.isInsert = true;
        if (!g_.insertEdge(u, v, w)) return false;
        stats_.changedGraph = true;
        if (dist_[u] < INF && dist_[u] + w < dist_[v]) improve(v, u, dist_[u] + w);
        else if (dist_[v] < INF && dist_[v] + w < dist_[u]) improve(u, v, dist_[v] + w);
        propagate();
        return true;
    }

    bool deleteEdge(int u, int v) {
        stats_ = UpdateStats();
        if (!g_.deleteEdge(u, v)) return false;
        stats_.changedGraph = true;

        int c = -1;
        if (parent_[v] == u) c = v;
        else if (parent_[u] == v) c = u;
        if (c < 0) return true;  // case A

        stats_.spTreeEdge = true;  // case B
        detach(c);
        collectSubtree(c);
        for (int x : region_) {
            inR_[x] = 1;
            dist_[x] = INF;
            for (int ch : children_[x]) { parent_[ch] = -1; childIdx_[ch] = -1; }
            children_[x].clear();
        }
        stats_.affected = static_cast<long long>(region_.size());
        for (int x : region_) {  // seed from outside R
            Weight best = INF;
            int bp = -1;
            for (const AdjEntry& e : g_.neighbors(x)) {
                if (!inR_[e.to] && dist_[e.to] < INF && dist_[e.to] + e.w < best) {
                    best = dist_[e.to] + e.w;
                    bp = e.to;
                }
            }
            if (bp >= 0) {
                dist_[x] = best;
                attach(x, bp);
                pq_.push({best, x});
            }
        }
        propagate();
        for (int x : region_) inR_[x] = 0;
        return true;
    }

private:
    using Item = std::pair<Weight, int>;

    void attach(int c, int p) {
        parent_[c] = p;
        childIdx_[c] = static_cast<int>(children_[p].size());
        children_[p].push_back(c);
    }
    void detach(int c) {
        int p = parent_[c];
        if (p < 0) return;
        std::vector<int>& list = children_[p];
        int i = childIdx_[c];
        int last = list.back();
        list[i] = last;
        childIdx_[last] = i;
        list.pop_back();
        parent_[c] = -1;
        childIdx_[c] = -1;
    }
    void improve(int x, int p, Weight d) {
        dist_[x] = d;
        detach(x);
        attach(x, p);
        pq_.push({d, x});
    }
    void propagate() {
        while (!pq_.empty()) {
            auto [d, x] = pq_.top();
            pq_.pop();
            if (d != dist_[x]) continue;
            if (stats_.isInsert) ++stats_.affected;
            for (const AdjEntry& e : g_.neighbors(x)) {
                Weight nd = d + e.w;
                if (nd < dist_[e.to]) improve(e.to, x, nd);
            }
        }
    }
    void collectSubtree(int c) {
        region_.clear();
        region_.push_back(c);
        for (size_t i = 0; i < region_.size(); ++i)
            for (int ch : children_[region_[i]]) region_.push_back(ch);
    }

    Graph g_;
    int src_;
    std::vector<Weight> dist_;
    std::vector<int> parent_, childIdx_;
    std::vector<std::vector<int>> children_;
    std::vector<char> inR_;
    std::vector<int> region_;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq_;
    UpdateStats stats_;
};

}  // namespace dsp
