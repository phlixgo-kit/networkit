#include <networkit/elimination/MFElimination.hpp>
#include <iterator>

namespace NetworKit {

MFElimination::MFElimination(const Graph &G, std::vector<node> terminalNodes,
                             count numberNodesToEliminate)
    : GreedyElimination(G, std::move(terminalNodes), numberNodesToEliminate),
      nodeMark(G.upperNodeIdBound(), 0), adjacency(G.upperNodeIdBound()) {}

void MFElimination::initialize() {
    buildAdjacency();
    G->forNodes([&](node u) {
        if (!isTerminalNode[u]) {
            priority[u] = initialPriority(u);
            pq.insert(priority[u], u);
        }
    });
}

void MFElimination::buildAdjacency() {
    G->forNodes([&](node u) {
        auto range = G->neighborRange(u);
        adjacency[u] = std::unordered_set<node>(range.begin(), range.end());
        adjacency[u].erase(u);
    });
}

int64_t MFElimination::initialPriority(node u) const {
    count fill = 0;
    for (auto it = adjacency[u].begin(); it != adjacency[u].end(); ++it) {
        for (auto jt = std::next(it); jt != adjacency[u].end(); ++jt) {
            if (!adjacency[*it].contains(*jt)) {
                ++fill;
            }
        }
    }
    return fill;
}

void MFElimination::eliminate(node u) {
    for (node v : adjacency[u]) {
        if (!isTerminalNode[v]) {
            updatePriority(u, v);
        }
    }
    for (node v : adjacency[u]) {
        nodeMark[v] = generationCounter;
    }
    updateSecondDegreeNeighborsOfEliminatedNode(u);
    updateAdjacency(u);
}

/**
 * Updates the exact fill of a neighbor v of the eliminated node u incrementally.
 *
 * Notation (all sets refer to the graph BEFORE eliminating u):
 *   N(x)  neighbors of x
 *   X  = N(elem) \ N(v) \ {v}   nodes that become new neighbors of v
 *   Y  = N(v) \ N(elem) \ {elem}   old neighbors of v that are not adjacent to u
 *   I  = N(elem) ∩ N(v)         common neighbors of u and v
 *
 * After eliminating u, N(elem) becomes a clique, so N'(v) = (N(v) \ {elem}) ∪ X.
 * The non-adjacent pairs in N'(v) change as follows:
 *   - pairs {u, y}, y ∈ Y, disappear because u leaves N(v)        -> -|Y|
 *     (pairs {u, i}, i ∈ I, were edges and never counted)
 *   - non-adjacent pairs inside I become edges (clique on N(elem))    -> -#{ {i,j} ⊆ I : {i,j} ∉ E }
 *   - pairs {x, y}, x ∈ X, y ∈ Y, are new pairs in N'(v)           -> +#{ (x,y) ∈ X×Y : {x,y} ∉ E }
 *   - pairs inside X ∪ I lie in the clique N(elem)                    -> no fill
 *   - pairs inside Y and pairs {y, i} are unchanged                -> no change
 *
 *   fill'(v) = fill(v) + #{ (x,y) ∈ X×Y : {x,y} ∉ E } - |Y| - #{ {i,j} ⊆ I : {i,j} ∉ E }
 *
 *
 * @param eliminated The node u that is eliminated in this step.
 * @param v A non-terminal neighbor of u whose priority is updated.
 */
void MFElimination::updatePriority(node eliminated, node v) {
    // X: nodes that become new neighbors of v (excluding v itself) 
    std::unordered_set<node> newNeighborWithoutVNeighbors =
        difference(adjacency[eliminated], adjacency[v]);
    newNeighborWithoutVNeighbors.erase(v);

    // Y: old neighbors of v that are not adjacent to the eliminated node (excluding elem itself)
    std::unordered_set<node> vNeighborsWithoutNewNeighbors =
        difference(adjacency[v], adjacency[eliminated]);
    vNeighborsWithoutNewNeighbors.erase(eliminated);

    // I: common neighbors of v and the eliminated node
    std::unordered_set<node> intersection = intersect(adjacency[eliminated], adjacency[v]);

    // +#{(x,y) ∈ X×Y : {x,y} ∉ E}: new non-adjacent pairs in N'(v)
    count newFill =
        numberNotConnectedNeighbors(newNeighborWithoutVNeighbors, vNeighborsWithoutNewNeighbors);

    // -#{{i,j} ⊆ I : {i,j} ∉ E}: non-adjacent pairs in I that become edges of the new clique
    count numNowConnectedPairs = numOldPairsNowConnected(intersection);

    // fill'(v) = fill(v) + newFill - |Y| - numNowConnectedPairs
    count numNodesNotConnectedToEliminatedNode = vNeighborsWithoutNewNeighbors.size();
    priority[v] =
        priority[v] + newFill - numNodesNotConnectedToEliminatedNode - numNowConnectedPairs;
    pq.changeKey(priority[v], v);
}

std::unordered_set<node> MFElimination::difference(const std::unordered_set<node> &set1,
                                                   const std::unordered_set<node> &set2) {
    std::unordered_set<node> result;
    for (const node v : set1) {
        if (!set2.contains(v)) {
            result.insert(v);
        }
    }
    return result;
}

std::unordered_set<node> MFElimination::intersect(const std::unordered_set<node> &set1,
                                                  const std::unordered_set<node> &set2) {
    const std::unordered_set<node> &big = set1.size() > set2.size() ? set1 : set2;
    const std::unordered_set<node> &small = set1.size() <= set2.size() ? set1 : set2;
    std::unordered_set<node> result;
    for (const node v : small) {
        if (big.contains(v)) {
            result.insert(v);
        }
    }
    return result;
}

count MFElimination::numberNotConnectedNeighbors(const std::unordered_set<node> &set1,
                                                 const std::unordered_set<node> &set2) const {
    count numNotConnectedPairs = 0;
    for (node u : set1) {
        for (node v : set2) {
            if (!adjacency[u].contains(v)) {
                numNotConnectedPairs++;
            }
        }
    }
    return numNotConnectedPairs;
}

count MFElimination::numOldPairsNowConnected(const std::unordered_set<node> &set) const {
    count numNotConnectedPairs = 0;
    for (auto it = set.begin(); it != set.end(); ++it) {
        for (auto jt = std::next(it); jt != set.end(); ++jt) {
            if (!adjacency[*it].contains(*jt)) {
                numNotConnectedPairs++;
            }
        }
    }
    return numNotConnectedPairs;
}

/**
 * Updates the exact fill of all second-degree neighbors of the eliminated node u.
 *
 * Let w be a node with w ≠ u and w ∉ N(elem) (all sets refer to the graph BEFORE eliminating u).
 * Since w is not adjacent to u, its neighborhood does not change: N'(w) = N(w).
 * Only the pairs inside N(w) can change, namely when the elimination adds a fill edge between
 * two of w's neighbors. Every fill edge {a,b} with a,b ∈ N(elem) and {a,b} ∉ E was counted as a
 * non-adjacent pair in N(w) if a,b ∈ N(w), and now becomes an edge:
 *
 *   fill'(w) = fill(w) - #{ {a,b} ⊆ N(elem) ∩ N(w) : {a,b} ∉ E }
 *
 * Nodes in N(elem) are excluded here because updatePriority() already handles them exactly
 * (their neighborhood changes as well). u itself is eliminated and terminals are not in the
 * priority queue.
 *
 * Preconditions:
 *   - all nodes in N(elem) are marked with nodeMark[.] == generationCounter
 *
 * @param eliminated The node u that is eliminated in this step.
 */
void MFElimination::updateSecondDegreeNeighborsOfEliminatedNode(node eliminated) {
    // Collect affected nodes first so that each priority queue entry is updated only once,
    // even if the node lies on several new fill edges.
    nodesToUpdatePriority.clear();

    // Enumerate all pairs {a,b} ⊆ N(u).
    for (auto it = adjacency[eliminated].begin(); it != adjacency[eliminated].end(); ++it) {
        for (auto jt = std::next(it); jt != adjacency[eliminated].end(); ++jt) {
            // Iterate over the smaller neighborhood when searching for common neighbors.
            node small = adjacency[*it].size() < adjacency[*jt].size() ? *it : *jt;
            node big = adjacency[*it].size() >= adjacency[*jt].size() ? *it : *jt;

            // Only a missing edge {a,b} becomes a new fill edge; existing edges change nothing.
            if (!adjacency[small].contains(big)) {
                // Every common neighbor u of a and b had {a,b} as a non-adjacent pair in N(u).
                for (node u : adjacency[small]) {
                    // u ≠ elem, u ∉ N(elem) (handled by updatePriority), u adjacent to b,
                    // and u must be in the priority queue (non-terminal).
                    if (u != eliminated && nodeMark[u] != generationCounter
                        && adjacency[u].contains(big) && !isTerminalNode[u]) {
                        priority[u]--;
                        nodesToUpdatePriority.insert(u);
                    }
                }
            }
        }
    }
    // Apply the accumulated decrements to the priority queue (one changeKey per node).
    for (node u : nodesToUpdatePriority) {
        pq.changeKey(priority[u], u);
    }
}

void MFElimination::updateAdjacency(node eliminated) {
    // Remove the eliminated node from the neighborhoods of its neighbors.
    for (node v : adjacency[eliminated]) {
        adjacency[v].erase(eliminated);
    }

    // Connect all pairs {a,b} ⊆ N(u). Edges are stored in both directions (undirected graph).
    for (auto it = adjacency[eliminated].begin(); it != adjacency[eliminated].end(); ++it) {
        for (auto jt = std::next(it); jt != adjacency[eliminated].end(); ++jt) {
            adjacency[*it].insert(*jt);
            adjacency[*jt].insert(*it);
        }
    }
    // The eliminated node has no neighbors anymore.
    std::unordered_set<node>().swap(adjacency[eliminated]);
}
} // namespace NetworKit
