#include <utility>
#include <networkit/elimination/MDElimination.hpp>

namespace NetworKit {
MDElimination::MDElimination(const Graph &G, std::vector<node> terminalNodes,
                             count numberNodesToEliminate)
    : QuotientGraphElimination(G, std::move(terminalNodes), numberNodesToEliminate),
      nodeMark(G.upperNodeIdBound(), 0), markStamp(0) {}

/**
 * Returns the exact degree of v in the filled graph, computed on the quotient graph:
 *
 *   deg(v) = |A_v ∪ ⋃_{c ∈ E_v} L_c \ {v}|
 *
 * Called after the membership update, so E_v already contains the new chat L_elem and A_v is
 * pruned. A_v is disjoint from all L_c (c ∈ E_v), because updateMembership() removes the members
 * of every new chat from A_v and A_v never grows. Therefore |A_v| is added directly, and only the
 * chat members are marked to count nodes in several chats once.
 */
int64_t MDElimination::computePriority(node v, node /*eliminated*/) const {
    int64_t neighborCount = directNeighbors[v].size();
    ++markStamp;
    nodeMark[v] = markStamp;
    // All members of neighbored chats of v are counted as neighbors, but each node is counted only
    // once.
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
