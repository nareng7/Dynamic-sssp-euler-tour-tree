// Fully dynamic single-source shortest paths (undirected, non-negative weights).
// Layer 1: dynamic connectivity (dynamic_connectivity.h).
// Layer 2: affected-region repair of the shortest-path tree.
#pragma once

#include <chrono>
#include <functional>
#include <queue>
#include <tuple>
#include <utility>
#include <vector>

#include "dynamic_connectivity.h"
#include "graph.h"
#include "naive_dijkstra.h"

namespace dsp {

class DynamicSSSP {
public:
    // Statistics of the last update.
    struct UpdateStats {
        bool isInsert = false;
        bool changedGraph = false;
        bool spTreeEdge = false;
        bool cutOff = false;  // layer 1 found the region cut off from s
        bool connReplaced = false;
        long long affected = 0;
        long long connNs = 0;  // layer 1 time (ns)
        long long distNs = 0;  // layer 2 time (ns)
    };

    DynamicSSSP(int n, int source)
        : g_(n), conn_(n), src_(source),
          dist_(n, INF), parent_(n, -1), childIdx_(n, -1), children_(n), inR_(n, 0) {
        dist_[src_] = 0;
    }

    // Builds the structure from an initial edge list.
    void build(const std::vector<std::tuple<int, int, Weight>>& edges) {
        for (auto& [u, v, w] : edges) {
            if (g_.insertEdge(u, v, w)) conn_.insertEdge(u, v);
        }
        DijkstraResult r = naiveDijkstra(g_, src_);
        for (int v = 0; v < g_.numVertices(); ++v) {
            dist_[v] = r.dist[v];
            if (r.parent[v] >= 0) attach(v, r.parent[v]);
        }
    }

    int source() const { return src_; }
    Weight distance(int v) const { return dist_[v]; }
    const std::vector<Weight>& distances() const { return dist_; }
    int spParent(int v) const { return parent_[v]; }
    const Graph& graph() const { return g_; }
    const DynamicConnectivity& connectivity() const { return conn_; }
    const UpdateStats& lastStats() const { return stats_; }

    // Consistency check used by the tests.
    bool validateTree() const {
        const int n = g_.numVertices();
        size_t withParent = 0, inLists = 0;
        if (dist_[src_] != 0 || parent_[src_] != -1) return false;
        for (int v = 0; v < n; ++v) {
            inLists += children_[v].size();
            int p = parent_[v];
            if (v == src_) continue;
            if (dist_[v] >= INF) { if (p != -1) return false; continue; }
            if (p < 0 || !g_.hasEdge(p, v)) return false;
            if (dist_[p] + g_.weight(p, v) != dist_[v]) return false;
            if (childIdx_[v] < 0 || childIdx_[v] >= static_cast<int>(children_[p].size())) return false;
            if (children_[p][childIdx_[v]] != v) return false;
            ++withParent;
        }
        return withParent == inLists;
    }

    bool insertEdge(int u, int v, Weight w) {
        stats_ = UpdateStats();
        stats_.isInsert = true;
        if (!g_.insertEdge(u, v, w)) return false;
        stats_.changedGraph = true;

        auto t0 = Clock::now();
        conn_.insertEdge(u, v);  // layer 1
        auto t1 = Clock::now();

        // layer 2: only the improved endpoint can start a change
        if (dist_[u] < INF && dist_[u] + w < dist_[v]) improve(v, u, dist_[u] + w);
        else if (dist_[v] < INF && dist_[v] + w < dist_[u]) improve(u, v, dist_[v] + w);
        propagate();
        auto t2 = Clock::now();

        stats_.connNs = ns(t0, t1);
        stats_.distNs = ns(t1, t2);
        return true;
    }

    bool deleteEdge(int u, int v) {
        stats_ = UpdateStats();
        stats_.isInsert = false;
        if (!g_.deleteEdge(u, v)) return false;
        stats_.changedGraph = true;

        auto t0 = Clock::now();
        auto cres = conn_.deleteEdge(u, v);  // layer 1
        auto t1 = Clock::now();
        stats_.connReplaced = cres.replaced;
        long long queryNs = 0;

        // layer 2
        int c = -1;
        if (parent_[v] == u) c = v;
        else if (parent_[u] == v) c = u;

        if (c >= 0) {  // case B: shortest-path-tree edge
            stats_.spTreeEdge = true;
            detach(c);
            collectSubtree(c);

            // can c still reach s?
            auto tq0 = Clock::now();
            bool reachable = conn_.connected(src_, c);
            queryNs = ns(tq0, Clock::now());

            for (int x : region_) {
                inR_[x] = 1;
                dist_[x] = INF;
                for (int ch : children_[x]) { parent_[ch] = -1; childIdx_[ch] = -1; }
                children_[x].clear();
            }
            stats_.affected = static_cast<long long>(region_.size());

            if (!reachable) {
                stats_.cutOff = true;  // cut off: whole region unreachable
            } else {
                // Seed each vertex of R from its best neighbour outside R.
                for (int x : region_) {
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
                propagate();  // Dijkstra restricted to R
            }
            for (int x : region_) inR_[x] = 0;
        }
        // case A: not a shortest-path-tree edge, nothing changes
        auto t2 = Clock::now();

        stats_.connNs = ns(t0, t1) + queryNs;
        stats_.distNs = ns(t1, t2) - queryNs;
        return true;
    }

private:
    using Clock = std::chrono::steady_clock;
    using Item = std::pair<Weight, int>;

    static long long ns(Clock::time_point a, Clock::time_point b) {
        return std::chrono::duration_cast<std::chrono::nanoseconds>(b - a).count();
    }

    // children_[p]: children of p; childIdx_[c]: position of c in its
    // parent's list (O(1) removal).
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
            if (d != dist_[x]) continue;  // stale entry
            if (stats_.isInsert) ++stats_.affected;
            for (const AdjEntry& e : g_.neighbors(x)) {
                Weight nd = d + e.w;
                if (nd < dist_[e.to]) improve(e.to, x, nd);
            }
        }
    }

    // region_ = shortest-path subtree rooted at c.
    void collectSubtree(int c) {
        region_.clear();
        region_.push_back(c);
        for (size_t i = 0; i < region_.size(); ++i)
            for (int ch : children_[region_[i]]) region_.push_back(ch);
    }

    Graph g_;
    DynamicConnectivity conn_;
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
