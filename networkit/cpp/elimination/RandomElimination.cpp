#include <algorithm>
#include <iterator>
#include <stdexcept>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/elimination/RandomElimination.hpp>

namespace NetworKit {

RandomElimination::RandomElimination(const Graph &G, std::vector<node> terminalNodes,
                                     count numberNodesToEliminate)
    : Elimination(G, std::move(terminalNodes), numberNodesToEliminate) {}


void RandomElimination::collectNodesToEliminate() {
    auto candidateNodes = getEliminationCandidates();
    std::shuffle(candidateNodes.begin(), candidateNodes.end(), Aux::Random::getURNG());
    candidateNodes.resize(numberNodesToEliminate);
    nodesToEliminate = std::move(candidateNodes);
}

std::vector<node> RandomElimination::getEliminationCandidates() const {
    assert(numberNodesToEliminate > 0);
    assert(G->numberOfNodes() - terminalNodes.size() >= numberNodesToEliminate);
    std::vector<node> candidateNodes;
    candidateNodes.reserve(G->numberOfNodes() - terminalNodes.size());
    G->forNodes([&](node u) {
        if (!isTerminalNode[u]) {
            candidateNodes.push_back(u);
        }
    });
    return candidateNodes;
}
} // namespace NetworKit
