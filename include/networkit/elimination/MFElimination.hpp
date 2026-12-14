#ifndef NETWORKIT_ELIMINATION_MF_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_MF_ELIMINATION_HPP_

#include <cstdint>
#include <unordered_set>
#include <utility>
#include <vector>
#include <networkit/elimination/GreedyElimination.hpp>

namespace NetworKit {
/**
 * @ingroup elimination
 * Implements the Minimum Fill (MF) elimination algorithm for undirected graphs.
 *
 * In every step, the node with the smallest exact fill is eliminated, i.e. the node elem whose
 * elimination adds the fewest edges: #{ {a,b} ⊆ N(elem) : {a,b} ∉ E }. The algorithm works on the
 * explicitly filled graph: after eliminating elem, N(elem) becomes a clique. The fill values are
 * updated incrementally for the neighbors of elem (updatePriority()) and for the nodes at
 * distance two (updateSecondDegreeNeighborsOfEliminatedNode()).
 */
class MFElimination final : public GreedyElimination {

public:
    /**
     * Constructs a MFElimination object with the given graph, terminal nodes, and number of
     * nodes to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    MFElimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate);

    /**
     * Returns the adjacency list of the graph after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return A vector of unordered sets representing the adjacency list of the graph.
     */
    const std::vector<std::unordered_set<node>> &getAdjacency() const {
        assureFinished();
        return adjacency;
    }

private:
    std::vector<index> nodeMark; ///< Marks nodes to avoid double counting during Fill calculations
    std::vector<std::unordered_set<node>> adjacency; ///< Adjacency list of Graph beeing reduced
    std::unordered_set<node> nodesToUpdatePriority;  ///< Nodes need to update priority
    std::vector<int64_t> priority;                   ///< Priority of each node in the graph

    void initialize() override;
    void buildAdjacency();
    void eliminate(node u) override;
    void updatePriority(node eliminated, node v);
    static std::unordered_set<node> difference(const std::unordered_set<node> &set1,
                                               const std::unordered_set<node> &set2);
    static std::unordered_set<node> intersect(const std::unordered_set<node> &set1,
                                              const std::unordered_set<node> &set2);
    count numberNotConnectedNeighbors(const std::unordered_set<node> &set1,
                                      const std::unordered_set<node> &set2) const;
    void updateSecondDegreeNeighborsOfEliminatedNode(node eliminated);
    void updateAdjacency(node u);
};
} // namespace NetworKit

#endif
