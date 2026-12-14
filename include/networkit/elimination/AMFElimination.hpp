#ifndef NETWORKIT_ELIMINATION_AMF_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_AMF_ELIMINATION_HPP_

#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>
#include <networkit/elimination/QuotientGraphElimination.hpp>

namespace NetworKit {
/**
 * @ingroup elimination
 * Implements an Approximate Minimum Fill (AMF) elimination algorithm for undirected graphs,
 * based on the quotient graph of QuotientGraphElimination.
 *
 * The initial priority is the exact fill. After eliminating elem, the fill of every member u of
 * the new chat L_elem is estimated from the approximate degree:
 *
 *   fill(u) ≈ C(approxDegree[u], 2) - C(|L_elem|-1, 2) - excess(u)
 *
 * where excess(u) counts the pairs that are already adjacent via u's old chats (see
 * calculateFillExcess()). The estimate is an upper bound on the exact fill.
 */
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
    std::vector<std::unordered_map<node, count>>
        sharedMemberships; ///< sharedMemberships[u][v] is the number of members that chat(u) and
                           ///< chat(v) share
    int64_t fillExcessOfCurrentNode; ///< fill of members in chats, which do not generate fill.

    int64_t initialPriority(node u) const override;
    void beforeMembershipUpdate(node u, node eliminated) override;
    int64_t computePriority(node u, node eliminated) const override;

    int64_t calculateFillExcess(node u) const;
    count calculateDoubleCountedBetweenOldChats(node u) const;
    static count binomial(count n, count k);
};
} // namespace NetworKit

#endif
