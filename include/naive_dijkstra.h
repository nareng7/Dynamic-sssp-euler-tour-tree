// Baseline: Dijkstra from scratch with a binary heap, O((V + E) log V).
#pragma once

#include <functional>
#include <queue>
#include <utility>
#include <vector>

#include "graph.h"

namespace dsp {

struct DijkstraResult {
    std::vector<Weight> dist;
    std::vector<int> parent;
    long long nodesSettled = 0;  // vertices popped from the heap
};

inline DijkstraResult naiveDijkstra(const Graph& g, int src) {
    const int n = g.numVertices();
    DijkstraResult r;
    r.dist.assign(n, INF);
    r.parent.assign(n, -1);

    using Item = std::pair<Weight, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;

    r.dist[src] = 0;
    pq.push({0, src});
    while (!pq.empty()) {
        auto [d, x] = pq.top();
        pq.pop();
        if (d != r.dist[x]) continue;  // stale entry
        ++r.nodesSettled;
        for (const AdjEntry& e : g.neighbors(x)) {
            Weight nd = d + e.w;
            if (nd < r.dist[e.to]) {
                r.dist[e.to] = nd;
                r.parent[e.to] = x;
                pq.push({nd, e.to});
            }
        }
    }
    return r;
}

}  // namespace dsp
