#ifndef NETWORKIT_ELIMINATION_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_ELIMINATION_HPP_

#include <vector>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>
#include <stdexcept>
#include <string>

namespace NetworKit {

/**
 * @ingroup elimination
 * Base class for elimination algorithms.
 */
class Elimination : public Algorithm {

public:
    /**
     * Constructs an Elimination object with the given graph, terminal nodes, and number of nodes to
     * eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    Elimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate);

    void run() override final;

    /**
     * Returns the calculated nodes to eliminate after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return Calculated nodes to eliminate.
     */
    const std::vector<node> &getNodesToEliminate() const {
        assureFinished();
        return nodesToEliminate;
    }

    /**
     * Returns the time taken for the decision process of the elimination algorithm in microseconds.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The time taken for the decision process in microseconds.
     */
    uint64_t getRunningTime() const {
        assureFinished();
        return timer.elapsedMicroseconds();
    }

protected:
    const Graph *G;                   ///< Pointer to the input graph.
    std::vector<node> terminalNodes;  ///< Terminal nodes that should not be eliminated.
    std::vector<bool> isTerminalNode; ///< isTerminalNode[v] is true iff node v is a terminal node.
    std::vector<bool> isEliminated;   ///< isEliminated[v] is true iff node v has been eliminated.
    count numberNodesToEliminate;     ///< Number of nodes to eliminate from the graph.
    std::vector<node> nodesToEliminate; ///< Calculated nodes to eliminate
    Aux::Timer timer; ///< Timer measuring the time taken for the decision process of the
                      ///< elimination algorithm.

    virtual void collectNodesToEliminate() = 0;

private:
    void validateInput() const;
    void setMemberIsTerminalNode();
};
} // namespace NetworKit
#endif
