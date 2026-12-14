#include <networkit/elimination/Elimination.hpp>
#include <cstdint>

namespace NetworKit {

Elimination::Elimination(const Graph &G, std::vector<node> terminalNodes,
                         count numberNodesToEliminate)
    : Algorithm(), G(&G), terminalNodes(std::move(terminalNodes)), isTerminalNode(G.upperNodeIdBound(), false),
      isEliminated(G.upperNodeIdBound(), false),
      numberNodesToEliminate(numberNodesToEliminate), timer() {

    validateInput();
    setMemberIsTerminalNode();
    nodesToEliminate.reserve(numberNodesToEliminate);
}

void Elimination::run() {
    if (hasRun) {
        throw std::runtime_error(
            "Elimination: run() may only be called once; create a new object.");
    }
    timer.start();
    collectNodesToEliminate();
    timer.stop();
    hasRun = true;
}

void Elimination::validateInput() const {
    if (G->isDirected()) {
        throw std::runtime_error("Elimination: Only defined for undirected graphs.");
    }
    if (G->numberOfNodes() <= numberNodesToEliminate) {
        throw std::runtime_error("Elimination: number of nodes to eliminate must be smaller than "
                                 "the number of nodes in the graph.");
    }
    if (numberNodesToEliminate == 0) {
        throw std::runtime_error(
            "Elimination: number of nodes to eliminate must be greater than zero.");
    }
    if (numberNodesToEliminate > G->numberOfNodes() - terminalNodes.size()) {
        throw std::runtime_error("Elimination: number of nodes to eliminate must be smaller than: "
                                 + std::to_string(G->numberOfNodes() - terminalNodes.size()));
    }

    for (node v : terminalNodes) {
        if (!G->hasNode(v)) {
            throw std::runtime_error("Elimination: node does not exist.");
        }
    }
}


void Elimination::setMemberIsTerminalNode() {
    for (node v : terminalNodes) {
        isTerminalNode[v] = true;
    }
}
} // namespace NetworKit
