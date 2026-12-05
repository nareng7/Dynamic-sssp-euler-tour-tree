// Connectivity queries for the baselines: BfsQuery (one BFS per query) and
// ComponentLabels (labels recomputed lazily after a change).
#pragma once

#include <algorithm>
#include <vector>

#include "graph.h"

namespace dsp {

class BfsQuery {
public:
    explicit BfsQuery(int n) : seen_(n, 0), queue_(n) {}

    bool connected(const Graph& g, int u, int v) {
        if (u == v) return true;
        if (++stamp_ == 0) {  // stamp wrapped: reset marks
            std::fill(seen_.begin(), seen_.end(), 0);
            stamp_ = 1;
        }
        int head = 0, tail = 0;
        queue_[tail++] = u;
        seen_[u] = stamp_;
        while (head < tail) {
            int x = queue_[head++];
            for (const AdjEntry& e : g.neighbors(x)) {
                if (seen_[e.to] == stamp_) continue;
                if (e.to == v) return true;
                seen_[e.to] = stamp_;
                queue_[tail++] = e.to;
            }
        }
        return false;
    }

private:
    std::vector<unsigned> seen_;
    std::vector<int> queue_;
    unsigned stamp_ = 0;
};

class ComponentLabels {
public:
    explicit ComponentLabels(int n) : label_(n, -1), queue_(n) {}

    void markDirty() { dirty_ = true; }

    bool connected(const Graph& g, int u, int v) {
        if (dirty_) recompute(g);
        return label_[u] == label_[v];
    }

    long long recomputations() const { return recomputations_; }

private:
    void recompute(const Graph& g) {
        const int n = g.numVertices();
        std::fill(label_.begin(), label_.end(), -1);
        int comp = 0;
        for (int s = 0; s < n; ++s) {
            if (label_[s] >= 0) continue;
            int head = 0, tail = 0;
            queue_[tail++] = s;
            label_[s] = comp;
            while (head < tail) {
                int x = queue_[head++];
                for (const AdjEntry& e : g.neighbors(x)) {
                    if (label_[e.to] < 0) {
                        label_[e.to] = comp;
                        queue_[tail++] = e.to;
                    }
                }
            }
            ++comp;
        }
        dirty_ = false;
        ++recomputations_;
    }

    std::vector<int> label_;
    std::vector<int> queue_;
    bool dirty_ = true;
    long long recomputations_ = 0;
};

}  // namespace dsp
