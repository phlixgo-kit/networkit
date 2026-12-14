#ifndef NETWORKIT_ELIMINATION_GREEDY_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_GREEDY_ELIMINATION_HPP_

#include <cstdint>
#include <vector>
#include <networkit/auxiliary/PrioQueue.hpp>
#include <networkit/elimination/Elimination.hpp>

namespace NetworKit {
/**
 * @ingroup elimination
 * Abstract base class for greedy elimination algorithms.
 *
 * In every step, the non-terminal node with the smallest priority is extracted from a priority
 * queue (ties are broken by the smaller node id) and eliminated. Subclasses define how the queue is
 * filled (initialize()) and how the priorities are updated after eliminating a node elem
 * (eliminate()). Terminal nodes are never inserted into the queue and thus never eliminated.
 */
class GreedyElimination : public Elimination {
public:
    /**
     * Constructs a GreedyElimination object with the given graph, terminal nodes, and number of
     * nodes to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    GreedyElimination(const Graph &G, std::vector<node> terminalNodes,
                      count numberNodesToEliminate);

    /**
     * Returns the content of the priority queue after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return A vector of pairs representing the content of the priority queue.
     */
    std::vector<std::pair<int64_t, node>> getPriorityQueueContent() const {
        assureFinished();
        std::vector<std::pair<int64_t, node>> content;
        pq.forElements([&](int64_t key, node v) { content.emplace_back(key, v); });
        return content;
    }

protected:
    Aux::PrioQueue<int64_t, node>
        pq;                  ///< Priority queue with fill or degree as key and node as value.
    count generationCounter; ///< Counter to track the current generation of node markings for
                             ///< degree calculations.

    count countNonAdjacentPairs(const std::unordered_set<node> &set,
                                const std::vector<std::unordered_set<node>> &adjacency) const;
    virtual void initialize() = 0;
    virtual void eliminate(node u) = 0;

private:
    void collectNodesToEliminate() override final;
};
} // namespace NetworKit

#endif
