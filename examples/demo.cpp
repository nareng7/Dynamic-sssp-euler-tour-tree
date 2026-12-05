// Small example: chain A-B-C-D-E-F (weight 1) plus edge C-E (weight 2), source A.
// Deletes C-D, then inserts A-F (weight 1).
#include <cstdio>
#include <tuple>
#include <vector>

#include "dynamic_sssp.h"

using namespace dsp;

static const char* NAME = "ABCDEF";

static void show(const DynamicSSSP& D) {
    std::printf("   distances from A:  ");
    for (int v = 0; v < 6; ++v) {
        if (D.distance(v) >= INF) std::printf("%c=inf  ", NAME[v]);
        else std::printf("%c=%lld  ", NAME[v], D.distance(v));
    }
    std::printf("\n");
}

static void report(const DynamicSSSP& D) {
    const auto& s = D.lastStats();
    if (s.isInsert) {
        std::printf("   layer 2: %lld vertex(es) improved\n", s.affected);
        return;
    }
    std::printf("   layer 1: replacement spanning-forest edge found? %s\n", s.connReplaced ? "yes" : "no");
    if (!s.spTreeEdge) {
        std::printf("   layer 2: edge was NOT on the shortest-path tree -> nothing to recompute\n");
    } else {
        std::printf("   layer 2: edge WAS on the shortest-path tree -> affected region has %lld vertices%s\n",
                    s.affected, s.cutOff ? " (cut off from A -> all set to inf, no search)" : "");
    }
}

int main() {
    enum { A, B, C, D, E, F };
    DynamicSSSP sp(6, A);
    std::vector<std::tuple<int, int, Weight>> edges = {
        {A, B, 1}, {B, C, 1}, {C, D, 1}, {D, E, 1}, {E, F, 1}, {C, E, 2}};
    sp.build(edges);

    std::printf("Initial graph: chain A-B-C-D-E-F (weight 1 each) + C-E (weight 2), source A\n");
    show(sp);

    std::printf("\n1) DELETE C-D\n");
    sp.deleteEdge(C, D);
    report(sp);
    show(sp);

    std::printf("\n2) DELETE A-B   (disconnects everything from A)\n");
    sp.deleteEdge(A, B);
    report(sp);
    show(sp);

    std::printf("\n3) INSERT A-F with weight 1   (reconnects, new shortcut)\n");
    sp.insertEdge(A, F, 1);
    report(sp);
    show(sp);

    std::printf("\nCheck against a fresh Dijkstra: ");
    DijkstraResult ref = naiveDijkstra(sp.graph(), A);
    std::printf("%s\n", ref.dist == sp.distances() ? "MATCH" : "MISMATCH");
    return 0;
}
