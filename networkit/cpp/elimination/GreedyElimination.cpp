#include <networkit/elimination/GreedyElimination.hpp>

namespace NetworKit {
GreedyElimination::GreedyElimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate) : Elimination(G, std::move(terminalNodes), numberNodesToEliminate), pq(G.upperNodeIdBound()), generationCounter(0),
          priority(G.upperNodeIdBound(), 0) {}

void GreedyElimination::collectNodesToEliminate() {
    initialize();
    while (nodesToEliminate.size() < numberNodesToEliminate) {
        ++generationCounter;
        auto [_, u] = pq.extractMin();
        nodesToEliminate.push_back(u);
        isEliminated[u] = true;
        eliminate(u);
    }
}
} // namespace NetworKit