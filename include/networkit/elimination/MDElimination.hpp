#ifndef NETWORKIT_ELIMINATION_MD_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_MD_ELIMINATION_HPP_

#include <cstdint>
#include <vector>
#include <networkit/elimination/QuotientGraphElimination.hpp>

namespace NetworKit {

/**
 * @ingroup elimination
 * Implements the Minimum Degree (MD) elimination algorithm for undirected graphs.
 * The algorithm selects nodes to eliminate based on their degree, prioritizing nodes with lower
 * degrees. It maintains a priority queue of nodes and updates their priorities as nodes are
 * eliminated.
 */
class MDElimination final : public QuotientGraphElimination {

public:
    /**
     * Constructs an MDElimination object with the given graph, terminal nodes, and number of nodes
     * to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    MDElimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate);

private:
    mutable std::vector<count>
        nodeMark;            ///< Marks nodes to avoid double counting during degree calculations
    mutable count markStamp; ///< Stamp to track the current generation of node markings for degree
                             ///< calculations

    int64_t initialPriority(node u) const override { return static_cast<int64_t>(approxDegree[u]); }
    int64_t computePriority(node u, node /*eliminated*/) const override;

    void conditionalCounterIncrease(int64_t &counter, node neighbor) const;
};

} // namespace NetworKit

#endif
