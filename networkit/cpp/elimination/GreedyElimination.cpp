#include <networkit/elimination/GreedyElimination.hpp>

namespace NetworKit {
GreedyElimination::GreedyElimination(const Graph &G, std::vector<node> terminalNodes,
                                     count numberNodesToEliminate)
    : Elimination(G, std::move(terminalNodes), numberNodesToEliminate), pq(G.upperNodeIdBound()),
      generationCounter(0) {}

void GreedyElimination::collectNodesToEliminate() {
    initialize();
    while (nodesToEliminate.size() < numberNodesToEliminate) {
        ++generationCounter;
        auto [_, u] = pq.extractMin();
        nodesToEliminate.push_back(u);
        eliminate(u);
    }
}

count GreedyElimination::countNonAdjacentPairs(
    const std::unordered_set<node> &set,
    const std::vector<std::unordered_set<node>> &adjacency) const {
    count numNotConnectedPairs = 0;
    for (auto it = set.begin(); it != set.end(); ++it) {
        for (auto jt = std::next(it); jt != set.end(); ++jt) {
            if (!adjacency[*it].contains(*jt)) {
                numNotConnectedPairs++;
            }
        }
    }
    return numNotConnectedPairs;
}
} // namespace NetworKit
