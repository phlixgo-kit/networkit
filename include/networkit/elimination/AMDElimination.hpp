#ifndef NETWORKIT_ELIMINATION_AMD_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_AMD_ELIMINATION_HPP_

#include <networkit/elimination/Elimination.hpp>
#include <networkit/structures/UnionFind.hpp>
#include <networkit/auxiliary/BucketPriorityQueue.hpp>
#include <set>

namespace NetworKit {

class AMDElimination final : public Elimination {
public:
    AMDElimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate);

    void run() override;

private:
    UnionFind uf;
    Aux::BucketPriorityQueue<int64_t, node> pq;
    std::vector<std::set<node>> connectedComponents;
    std::vector<index> nodeToComponent;

    void collectNodesToEliminate();
    void fillPriorityQueue();
    void mergeCommponents(std::queue<node> &neighborComponents, std::set<node> &component, node u);
    void insertChildToParentComponent(node parent, node child);
    void insertNewComponent(node u, node v, std::set<node> &component);
    void updatePriority(node v);
    std::set<node> unionNeighborComponents(node v);
};

} // namespace NetworKit

#endif