// Euler Tour Trees (Henzinger and King) stored in implicit treaps.
// link, cut and connected run in O(log n) expected time.
#pragma once

#include <cassert>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include "graph.h"

namespace dsp {

class EulerTourForest {
public:
    explicit EulerTourForest(int n, uint64_t seed = 0x9E3779B97F4A7C15ULL)
        : n_(n), rng_(seed ? seed : 1) {
        nd_.reserve(static_cast<size_t>(3 * n + 1));
        nd_.push_back(Node());  // node 0 is a null sentinel
        nd_[0].size = 0;
        vnode_.resize(n);
        for (int v = 0; v < n; ++v) vnode_[v] = newNode(v, v, true);
    }

    int numVertices() const { return n_; }

    bool connected(int u, int v) const {
        return u == v || root(vnode_[u]) == root(vnode_[v]);
    }

    bool hasEdge(int u, int v) const { return enode_.count(edgeKey(u, v)) > 0; }

    int treeSize(int v) const { return nd_[root(vnode_[v])].vcnt; }

    int treeId(int v) const { return root(vnode_[v]); }

    // Adds tree edge {u, v}; u and v must be in different trees.
    void link(int u, int v) {
        assert(u != v && !connected(u, v));
        int tu = reroot(u);
        int tv = reroot(v);
        int uv = newNode(u, v, false);
        int vu = newNode(v, u, false);
        // new tour = tour(u) (u->v) tour(v) (v->u)
        int t = merge(merge(tu, uv), merge(tv, vu));
        nd_[t].p = 0;
        enode_[edgeKey(u, v)] = (u < v) ? std::make_pair(uv, vu) : std::make_pair(vu, uv);
    }

    // Removes tree edge {u, v}.
    void cut(int u, int v) {
        auto it = enode_.find(edgeKey(u, v));
        assert(it != enode_.end());
        int e1 = it->second.first, e2 = it->second.second;
        enode_.erase(it);

        int i1 = index(e1), i2 = index(e2);
        if (i1 > i2) { std::swap(e1, e2); std::swap(i1, i2); }
        // tour = A e1 B e2 C  ->  trees B and A+C
        int r = root(e1);
        int left, right;
        split(r, i2, left, right);
        int e2node, C;
        split(right, 1, e2node, C);
        int A, e1B;
        split(left, i1, A, e1B);
        int e1node, B;
        split(e1B, 1, e1node, B);
        int AC = merge(A, C);
        if (AC) nd_[AC].p = 0;
        if (B) nd_[B].p = 0;
        freeNode(e1node);
        freeNode(e2node);
    }

    void setVertexFlag(int v, bool on) { setFlag(vnode_[v], on); }
    bool vertexFlag(int v) const { return nd_[vnode_[v]].flag; }

    // The flag of a tree edge lives on its (min -> max) edge node.
    void setEdgeFlag(int u, int v, bool on) {
        auto it = enode_.find(edgeKey(u, v));
        assert(it != enode_.end());
        setFlag(it->second.first, on);
    }
    bool edgeFlag(int u, int v) const {
        auto it = enode_.find(edgeKey(u, v));
        return it != enode_.end() && nd_[it->second.first].flag;
    }

    // A vertex of v's tree whose flag is set, or -1.
    int findFlaggedVertex(int v) const {
        int x = root(vnode_[v]);
        if (!nd_[x].aggV) return -1;
        while (true) {
            const Node& c = nd_[x];
            if (c.isVertex && c.flag) return c.a;
            x = nd_[c.l].aggV ? c.l : c.r;
        }
    }

    // A tree edge of v's tree whose flag is set, or (-1, -1).
    std::pair<int, int> findFlaggedEdge(int v) const {
        int x = root(vnode_[v]);
        if (!nd_[x].aggE) return {-1, -1};
        while (true) {
            const Node& c = nd_[x];
            if (!c.isVertex && c.flag) return {c.a, c.b};
            x = nd_[c.l].aggE ? c.l : c.r;
        }
    }

    std::vector<int> treeVertices(int v) const {
        std::vector<int> out, stack{root(vnode_[v])};
        while (!stack.empty()) {
            int x = stack.back();
            stack.pop_back();
            if (!x) continue;
            if (nd_[x].isVertex) out.push_back(nd_[x].a);
            stack.push_back(nd_[x].l);
            stack.push_back(nd_[x].r);
        }
        return out;
    }

    // Consistency check used by the tests.
    bool validate() const {
        for (size_t x = 1; x < nd_.size(); ++x) {
            if (nd_[x].dead) continue;
            const Node& c = nd_[x];
            if (c.l && nd_[c.l].p != static_cast<int>(x)) return false;
            if (c.r && nd_[c.r].p != static_cast<int>(x)) return false;
            if (c.size != 1 + nd_[c.l].size + nd_[c.r].size) return false;
            if (c.vcnt != (c.isVertex ? 1 : 0) + nd_[c.l].vcnt + nd_[c.r].vcnt) return false;
            bool av = (c.isVertex && c.flag) || nd_[c.l].aggV || nd_[c.r].aggV;
            bool ae = (!c.isVertex && c.flag) || nd_[c.l].aggE || nd_[c.r].aggE;
            if (av != c.aggV || ae != c.aggE) return false;
            if (c.l && nd_[c.l].prio > c.prio) return false;
            if (c.r && nd_[c.r].prio > c.prio) return false;
        }
        return true;
    }

private:
    struct Node {
        int l = 0, r = 0, p = 0;  // 0 = none
        uint32_t prio = 0;
        int size = 1;
        int vcnt = 0;
        int a = -1, b = -1;  // vertex node: a == b; edge node: a -> b
        bool isVertex = false;
        bool flag = false;
        bool aggV = false;  // OR of vertex flags in subtree
        bool aggE = false;  // OR of edge flags in subtree
        bool dead = false;
    };

    uint32_t nextRand() {  // xorshift64
        rng_ ^= rng_ << 13;
        rng_ ^= rng_ >> 7;
        rng_ ^= rng_ << 17;
        return static_cast<uint32_t>(rng_ >> 32);
    }

    int newNode(int a, int b, bool isVertex) {
        int x;
        if (!free_.empty()) { x = free_.back(); free_.pop_back(); nd_[x] = Node(); }
        else { x = static_cast<int>(nd_.size()); nd_.push_back(Node()); }
        Node& c = nd_[x];
        c.prio = nextRand();
        c.a = a;
        c.b = b;
        c.isVertex = isVertex;
        c.vcnt = isVertex ? 1 : 0;
        return x;
    }

    void freeNode(int x) {
        nd_[x] = Node();
        nd_[x].dead = true;
        free_.push_back(x);
    }

    // Recomputes size and flag aggregates of x from its children.
    void pull(int x) {
        Node& c = nd_[x];
        const Node& L = nd_[c.l];
        const Node& R = nd_[c.r];
        c.size = 1 + L.size + R.size;
        c.vcnt = (c.isVertex ? 1 : 0) + L.vcnt + R.vcnt;
        c.aggV = (c.isVertex && c.flag) || L.aggV || R.aggV;
        c.aggE = (!c.isVertex && c.flag) || L.aggE || R.aggE;
    }

    void setFlag(int x, bool on) {
        nd_[x].flag = on;
        for (int y = x; y; y = nd_[y].p) pull(y);
    }

    int root(int x) const {
        while (nd_[x].p) x = nd_[x].p;
        return x;
    }

    // Position of node x in its tour (0-based).
    int index(int x) const {
        int pos = nd_[nd_[x].l].size;
        while (nd_[x].p) {
            int p = nd_[x].p;
            if (nd_[p].r == x) pos += nd_[nd_[p].l].size + 1;
            x = p;
        }
        return pos;
    }

    // Splits treap t into the first k nodes (L) and the rest (R).
    void split(int t, int k, int& L, int& R) {
        if (!t) { L = R = 0; return; }
        if (nd_[nd_[t].l].size < k) {
            int a, b;
            split(nd_[t].r, k - nd_[nd_[t].l].size - 1, a, b);
            nd_[t].r = a;
            if (a) nd_[a].p = t;
            pull(t);
            L = t;
            R = b;
        } else {
            int a, b;
            split(nd_[t].l, k, a, b);
            nd_[t].l = b;
            if (b) nd_[b].p = t;
            pull(t);
            L = a;
            R = t;
        }
        nd_[L].p = 0;
        nd_[R].p = 0;
    }

    // Concatenates treaps a and b.
    int merge(int a, int b) {
        if (!a) return b;
        if (!b) return a;
        if (nd_[a].prio > nd_[b].prio) {
            int m = merge(nd_[a].r, b);
            nd_[a].r = m;
            nd_[m].p = a;
            pull(a);
            return a;
        } else {
            int m = merge(a, nd_[b].l);
            nd_[b].l = m;
            nd_[m].p = b;
            pull(b);
            return b;
        }
    }

    // Rotates v's tour so that it starts at v; returns the new root.
    int reroot(int v) {
        int x = vnode_[v];
        int r = root(x);
        int k = index(x);
        int A, B;
        split(r, k, A, B);
        int t = merge(B, A);
        nd_[t].p = 0;
        return t;
    }

    int n_;
    uint64_t rng_;
    std::vector<Node> nd_;
    std::vector<int> free_;
    std::vector<int> vnode_;  // vertex -> its node
    std::unordered_map<uint64_t, std::pair<int, int>> enode_;  // edge -> (min->max, max->min) nodes
};

}  // namespace dsp
