// Loader for DIMACS shortest-path files (.gr). The arcs u->v and v->u become
// one undirected edge; duplicate edges keep the smallest weight.
#pragma once

#include <fstream>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "graph.h"

namespace dsp {

using EdgeList = std::vector<std::tuple<int, int, Weight>>;

// Returns false and sets err on failure.
inline bool loadDimacs(const std::string& path, int& n, EdgeList& edges, std::string& err) {
    std::ifstream in(path);
    if (!in) { err = "cannot open file: " + path; return false; }

    n = -1;
    long long arcs = 0, lineNo = 0;
    std::unordered_map<uint64_t, Weight> best;  // smallest weight per edge
    std::string line;
    while (std::getline(in, line)) {
        ++lineNo;
        if (line.empty() || line[0] == 'c') continue;
        std::istringstream ss(line);
        char kind;
        ss >> kind;
        if (kind == 'p') {
            std::string sp;
            long long nn, mm;
            if (!(ss >> sp >> nn >> mm) || nn <= 0) { err = "bad 'p' line " + std::to_string(lineNo); return false; }
            n = static_cast<int>(nn);
            best.reserve(static_cast<size_t>(mm / 2 + 1));
        } else if (kind == 'a') {
            if (n < 0) { err = "'a' line before the 'p' line (line " + std::to_string(lineNo) + ")"; return false; }
            long long u, v, w;
            if (!(ss >> u >> v >> w)) { err = "bad 'a' line " + std::to_string(lineNo); return false; }
            if (u < 1 || u > n || v < 1 || v > n) { err = "vertex out of range on line " + std::to_string(lineNo); return false; }
            if (w < 0) { err = "negative weight on line " + std::to_string(lineNo); return false; }
            ++arcs;
            if (u == v) continue;
            uint64_t key = edgeKey(static_cast<int>(u - 1), static_cast<int>(v - 1));
            auto it = best.find(key);
            if (it == best.end()) best.emplace(key, w);
            else if (w < it->second) it->second = w;
        }
    }
    if (n < 0) { err = "no 'p sp n m' line found"; return false; }
    if (arcs == 0) { err = "no arcs found"; return false; }

    edges.clear();
    edges.reserve(best.size());
    for (const auto& [key, w] : best)
        edges.emplace_back(static_cast<int>(key >> 32), static_cast<int>(key & 0xffffffffu), w);
    return true;
}

}  // namespace dsp
