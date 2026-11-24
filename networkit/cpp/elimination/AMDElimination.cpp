#include <networkit/elimination/AMDElimination.hpp>

namespace NetworKit {
AMDElimination::AMDElimination(const Graph &G, std::vector<node> terminalNodes,
                               count numberNodesToEliminate)
    : Elimination(G, std::move(terminalNodes), numberNodesToEliminate), uf(G.upperNodeIdBound()),
      pq(G.upperNodeIdBound(), 0, static_cast<int64_t>(G.numberOfEdges())), timer(),
      nodeToComponent(G.upperNodeIdBound(), none),
      connectedComponents(G.numberOfNodes() - this->terminalNodes.size()) {

    connectedComponents.reserve(G.numberOfNodes() - this->terminalNodes.size());
}

void AMDElimination::run() {
    if (hasRun) {
        throw std::runtime_error(
            "AMDElimination: run() may only be called once; create a new object.");
    }
    timer.start();
    collectNodesToEliminate();
    hasRun = true;
    timer.stop();
}

void AMDElimination::collectNodesToEliminate() {
    fillPriorityQueue();
    while (nodesToEliminate.size() < numberNodesToEliminate) {
        auto [_, u] = pq.extractMin();
        nodesToEliminate.push_back(u);
        isEliminated[u] = true;
        std::set<node> component;
        std::queue<node> neighborComponents;
        G->forNeighborsOf(u, [&](node v) {
            if (u == v) {
                return;
            } else if (nodeToComponent[uf.find(v)] == none) {
                component.insert(v);
            } else {
                neighborComponents.push(v);
            }
        });

        if (neighborComponents.empty()) {
            connectedComponents.push_back(component);
            nodeToComponent[u] = connectedComponents.size() - 1;
        } else {
            mergeCommponents(neighborComponents, component, u);
        }

        for (node v : connectedComponents[nodeToComponent[uf.find(u)]]) {
            if (!isTerminalNode[v] && !isEliminated[v]) {
                updatePriority(v);
            }
        }
    }
}

void AMDElimination::fillPriorityQueue() {
    G->forNodes([&](node u) {
        if (!isTerminalNode[u]) {
            count decreaseDegree = G->hasEdge(u, u) ? 1 : 0;
            pq.insert(G->degree(u) - decreaseDegree, u);
        }
    });
}

void AMDElimination::mergeCommponents(std::queue<node> &neighborComponents,
                                      std::set<node> &component, node u) {
    node v = neighborComponents.front();
    neighborComponents.pop();

    while (!neighborComponents.empty()) {
        node k = neighborComponents.front();
        node old_parent_v = uf.find(v);
        node old_parent_k = uf.find(k);
        if (old_parent_v != old_parent_k) {
            uf.merge(uf.find(v), uf.find(k));
            node new_parent = uf.find(v);
            node child = new_parent == old_parent_v ? old_parent_k : old_parent_v;
            insertChildToParentComponent(new_parent, child);
        }
        neighborComponents.pop();
    }
    insertNewComponent(u, v, component);
    connectedComponents[nodeToComponent[uf.find(v)]].erase(u);
}

void AMDElimination::insertChildToParentComponent(node parent, node child) {
    connectedComponents[nodeToComponent[parent]].insert(
        connectedComponents[nodeToComponent[child]].begin(),
        connectedComponents[nodeToComponent[child]].end());

    connectedComponents[nodeToComponent[child]].clear();
}

void AMDElimination::insertNewComponent(node u, node v, std::set<node> &component) {
    node parent = uf.find(v);
    uf.merge(parent, u);
    connectedComponents[nodeToComponent[parent]].insert(component.begin(), component.end());
}

void AMDElimination::updatePriority(node v) {
    std::set<node> unionComponent = unionNeighborComponents(v);
    unionComponent.erase(v);
    pq.changeKey(unionComponent.size(), v);
}

std::set<node> AMDElimination::unionNeighborComponents(node v) const {
    std::set<node> unionSet;
    G->forNeighborsOf(v, [&](node k) {
        index idx = uf.find(k);
        if (nodeToComponent[idx] != none) {
            unionSet.insert(connectedComponents[nodeToComponent[idx]].begin(),
                            connectedComponents[nodeToComponent[idx]].end());
        } else {
            unionSet.insert(k);
        }
    });
    return unionSet;
}
} // namespace NetworKit
