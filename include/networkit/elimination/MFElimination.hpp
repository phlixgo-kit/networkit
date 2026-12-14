#ifndef NETWORKIT_ELIMINATION_MF_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_MF_ELIMINATION_HPP_

#include <networkit/elimination/GreedyElimination.hpp>
#include <unordered_set>
#include <utility>
#include <vector>
#include <cstdint>

namespace NetworKit {
class MFElimination final : public GreedyElimination {

public:
    /**
     * Constructs a MinimumFillElimination object with the given graph, terminal nodes, and number of
     * nodes to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    MFElimination(const Graph &G, std::vector<node> terminalNodes,
                           count numberNodesToEliminate);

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
    std::vector<std::unordered_set<node>> adjacency; ///< Adjaceny list of Graph beeieng reduced
    std::unordered_set<node> nodesToUpdatePriority; ///< Nodes needs to update priority


    void initialize() override;
    void buildAdjacency();
    int64_t initialPriority(node u) const;
    void eliminate(node u) override;
    void updatePriority(node eliminated, node v);
    static std::unordered_set<node> difference(const std::unordered_set<node> &set1, const std::unordered_set<node> &set2);
    static std::unordered_set<node> intersect(const std::unordered_set<node> &set1, const std::unordered_set<node> &set2);
    count numberNotConnectedNeighbors(const std::unordered_set<node> &set1, const std::unordered_set<node> &set2) const;
    count numOldPairsNowConnected(const std::unordered_set<node> &set) const;
    void updateSecondDegreeNeighborsOfEliminatedNode(node eliminated);
    void updateAdjacency(node u);
};
} // namespace NetworKit

#endif