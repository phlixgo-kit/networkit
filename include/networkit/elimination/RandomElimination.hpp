#ifndef NETWORKIT_ELIMINATION_RANDOM_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_RANDOM_ELIMINATION_HPP_

#include <random>
#include <networkit/elimination/Elimination.hpp>

namespace NetworKit {

class RandomElimination final : public Elimination {
public:
    RandomElimination(const Graph &G, std::vector<node> terminalNodes,
                      count numberNodesToEliminate);

    void run() override;

private:
    std::vector<node> getEliminationCandidates() const;
    void selectRandom(std::vector<node> candidateNodes);
};

} // namespace NetworKit

#endif
