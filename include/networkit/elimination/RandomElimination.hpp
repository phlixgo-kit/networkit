#ifndef NETWORKIT_ELIMINATION_RANDOM_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_RANDOM_ELIMINATION_HPP_

#include <random>
#include <networkit/elimination/Elimination.hpp>

namespace NetworKit {

/**
 * @ingroup elimination
 * Chooses randomly a set of nodes to eliminate from the graph, excluding the terminal nodes.
 */
class RandomElimination final : public Elimination {
public:
    /**
     * Constructs a RandomElimination object with the given graph, terminal nodes, and number of
     * nodes to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes Terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate Number of nodes to eliminate from the graph.
     */
    RandomElimination(const Graph &G, std::vector<node> terminalNodes,
                      count numberNodesToEliminate);


private:
    std::vector<node> getEliminationCandidates() const;
    void collectNodesToEliminate() override;
};

} // namespace NetworKit

#endif
