#include <networkit/elimination/MDElimination.hpp>
#include <utility>

namespace NetworKit {
MDElimination::MDElimination(const Graph &G, std::vector<node> terminalNodes,
                               count numberNodesToEliminate)
    : QuotientGraphElimination(G, std::move(terminalNodes), numberNodesToEliminate), nodeMark(G.upperNodeIdBound(), 0), markStamp(0) {}

int64_t MDElimination::computePriority(node v, node /*eliminated*/) const {
    int64_t neighborCount = directNeighbors[v].size();
    ++markStamp;
    nodeMark[v] = markStamp;
    // All members of neighbored chats of v are counted as neighbors, but each node is counted only once.
    for (node u : chatMemberships[v]) {
        for (node member : chatMembers[u]) {
            conditionalCounterIncrease(neighborCount, member);
        }
    }
    return neighborCount;
}

void MDElimination::conditionalCounterIncrease(int64_t &counter, node neighbor) const {
    if (nodeMark[neighbor] != markStamp) {
        nodeMark[neighbor] = markStamp;
        ++counter;
    }
}
} // namespace NetworKit
