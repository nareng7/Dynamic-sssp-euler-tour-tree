// Tests for the DIMACS loader (tests/data/tiny.gr) and for bad input files.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>

#include "dimacs_loader.h"
#include "naive_dijkstra.h"

using namespace dsp;

#define CHECK(cond, msg) do { if (!(cond)) { std::printf("FAIL: %s\n", msg); std::exit(1); } } while (0)

int main() {
    int n = 0;
    EdgeList E;
    std::string err;
    CHECK(loadDimacs("tests/data/tiny.gr", n, E, err), err.c_str());
    CHECK(n == 6, "expected 6 vertices");
    CHECK(E.size() == 6, "14 arcs should become 6 undirected edges");

    Graph g(n);
    for (auto& [u, v, w] : E) g.insertEdge(u, v, w);
    CHECK(g.weight(2, 4) == 2, "duplicate road C-E must keep the smaller length 2");
    CHECK(g.weight(0, 1) == 1, "road A-B must have length 1");

    // Same graph as the demo -> same distances from A: 0 1 2 3 4 5
    DijkstraResult r = naiveDijkstra(g, 0);
    const Weight expect[6] = {0, 1, 2, 3, 4, 5};
    for (int v = 0; v < 6; ++v) CHECK(r.dist[v] == expect[v], "wrong distance on the tiny road network");

    // bad inputs must be rejected
    const char* bad = "tests/data/_bad_tmp.gr";
    { std::ofstream f(bad); f << "a 1 2 5\n"; }
    CHECK(!loadDimacs(bad, n, E, err), "an 'a' line before the 'p' line must be rejected");
    { std::ofstream f(bad); f << "p sp 3 2\na 1 9 5\n"; }
    CHECK(!loadDimacs(bad, n, E, err), "a vertex out of range must be rejected");
    { std::ofstream f(bad); f << "p sp 3 2\na 1 2 -4\n"; }
    CHECK(!loadDimacs(bad, n, E, err), "a negative length must be rejected");
    std::remove(bad);
    CHECK(!loadDimacs("tests/data/does_not_exist.gr", n, E, err), "a missing file must be rejected");

    std::printf("test_loader: ALL PASSED (tiny road network loaded, duplicates merged, 4 bad files rejected)\n");
    return 0;
}
