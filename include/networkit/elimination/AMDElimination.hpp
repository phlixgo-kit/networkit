#ifndef NETWORKIT_ELIMINATION_AMD_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_AMD_ELIMINATION_HPP_

#include <networkit/elimination/QuotientGraphElimination.hpp>
#include <vector>
#include <cstdint>

namespace NetworKit {

/**
 * @ingroup elimination
 * Implements the Approximate Minimum Degree (AMD) elimination algorithm for undirected graphs.
 * The algorithm selects nodes to eliminate based on their approximate degree, prioritizing nodes with lower
 * approximate degrees. It maintains a priority queue of nodes and updates their priorities as nodes are
 * eliminated.
 */
class AMDElimination final : public QuotientGraphElimination {

public:
    /**
     * Constructs an AMDElimination object with the given graph, terminal nodes, and number of nodes
     * to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    using QuotientGraphElimination::QuotientGraphElimination;


private:
    int64_t initialPriority(node u) const override {
        return approxDegree[u];
    }

    int64_t computePriority(node u, node /*eliminated*/) const override {
        return static_cast<int64_t>(approxDegree[u]);
    }
};

} // namespace NetworKit

#endif
