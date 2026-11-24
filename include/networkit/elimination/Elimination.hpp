#ifndef NETWORKIT_ELIMINATION_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_ELIMINATION_HPP_

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/auxiliary/Timer.hpp>
#include <vector>


namespace NetworKit {

class Elimination : public Algorithm {

public:
    Elimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate);

    const std::vector<node>& getNodesToEliminate() const {
        assureFinished();
        return nodesToEliminate;
    }

    const uint64_t getRunningTime() const {
        assureFinished();
        return timer.elapsedMicroseconds();
    }

protected:
    const Graph *G;
    std::vector<node> terminalNodes;
    std::vector<bool> isTerminalNode;
    std::vector<bool> isEliminated;
    count numberNodesToEliminate;
    std::vector<node> nodesToEliminate;
    Aux::Timer timer;

private:
    void validateInput() const;
    void setMemberIsTerminalNode();
};
} // namespace NetworKit
#endif