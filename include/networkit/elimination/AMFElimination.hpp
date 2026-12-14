#ifndef NETWORKIT_ELIMINATIOIN_AMF_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATIOIN_AMF_ELIMINATION_HPP_

#include <networkit/elimination/QuotientGraphElimination.hpp>
#include <unordered_map>
#include <utility>
#include <vector>
#include <cstdint>


namespace NetworKit {
class AMFElimination final : public QuotientGraphElimination {

public:

    /**
     * Constructs an AMFElimination object with the given graph, terminal nodes, and number of
     * nodes to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    AMFElimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate);


private:
    std::vector<std::unordered_map<node, count>> sharedMemberships; ///< sharedMemberships[u][v] is the number of chats that chat(u) and chat(v) share
    int64_t fillExcessOfCurrentNode; ///< fill of members in chats, which do not generate fill.

    int64_t initialPriority(node u) const override;
    void beforeMembershipUpdate(node u, node eliminated) override;
    int64_t computePriority(node u, node eliminated) const override;

    int64_t calculateFillExcess(node u) const;
    count calculateDoubleCountedBetweenOldChats(node u) const;
    static count binomial(count n, count k);
};
}

#endif