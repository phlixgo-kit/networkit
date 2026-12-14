#ifndef NETWORKIT_ELIMINATION_QUOTIENT_GRAPH_ELIMINATION_HPP_
#define NETWORKIT_ELIMINATION_QUOTIENT_GRAPH_ELIMINATION_HPP_

#include <cstdint>
#include <unordered_set>
#include <vector>
#include <networkit/elimination/GreedyElimination.hpp>

namespace NetworKit {

/**
 * @ingroup elimination
 * Abstract base class for greedy elimination algorithms that work on a quotient graph instead of
 * the explicitly filled graph (cf. Amestoy, Davis, Duff, 1996).
 *
 * Eliminated nodes are not removed with their fill edges. Instead, each eliminated node elem forms
 * a chat (element) whose members L_elem are the remaining nodes that would form a clique. For every
 * remaining node u, the class maintains
 *   - directNeighbors: original neighbors not reachable via a chat (A_u),
 *   - chatMemberships: the chats u belongs to (E_u),
 *   - chatMembers:     the members of each chat (L_elem),
 * so the neighborhood of u in the filled graph is A_u ∪ ⋃_{c ∈ E_u} L_c \ {u}.
 * Chats of the eliminated node are merged into the new chat, and chats whose members are a subset
 * of the new chat are absorbed. In addition, an upper bound on the degree of each node
 * (approxDegree) is updated after every elimination.
 *
 * Subclasses only define the priority: initialPriority() for the start and computePriority() for
 * every member of the new chat. The hook beforeMembershipUpdate() is called while u's old chats
 * are still unchanged.
 */
class QuotientGraphElimination : public GreedyElimination {

public:
    /**
     * Constructs a QuotientGraphElimination object with the given graph, terminal nodes, and number
     * of nodes to eliminate.
     *
     * @param G The input graph.
     * @param terminalNodes A vector of terminal nodes that should not be eliminated.
     * @param numberNodesToEliminate The number of nodes to eliminate from the graph.
     */
    QuotientGraphElimination(const Graph &G, std::vector<node> terminalNodes,
                             count numberNodesToEliminate);

    /**
     * Returns the direct neighbors of each node in the graph after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return A vector of unordered sets representing the direct neighbors of each node.
     */
    const std::vector<std::unordered_set<node>> &getDirectNeighbors() const {
        assureFinished();
        return directNeighbors;
    }

    /**
     * Returns the chat memberships of each node in the graph after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return A vector of unordered sets representing the chat memberships of each node.
     */
    const std::vector<std::unordered_set<node>> &getChatMemberships() const {
        assureFinished();
        return chatMemberships;
    }

    /**
     * Returns the chat members of each node in the graph after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return A vector of unordered sets representing the chat members of each node.
     */
    const std::vector<std::unordered_set<node>> &getChatMembers() const {
        assureFinished();
        return chatMembers;
    }

    /**
     * Returns the approximate degrees of each node in the graph after the algorithm has been run.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return A vector of counts representing the approximate degrees of each node.
     */
    const std::vector<count> &getApproxDegrees() const {
        assureFinished();
        return approxDegree;
    }

protected:
    std::vector<std::unordered_set<node>>
        directNeighbors; ///< Direct neighbors of each node in the graph
    std::vector<std::unordered_set<node>>
        chatMemberships; ///< Chat memberships of each node in the graph
    std::vector<std::unordered_set<node>>
        chatMembers;                          ///< Chat members of an eliminated node in the graph
    std::vector<count> visited;               ///< Visited nodes during the elimination process
    std::vector<count> numberDiffChatMembers; ///< w(c) = |L_c \ L_elem|
    std::vector<count> approxDegree;          ///< Approximate degree of each node in the graph

private:
    void initialize() override final;
    void eliminate(node u) override final;
    void buildNewChat(node eliminated);
    void updateApproxPriority(node eliminated);
    void calculateChatCount(node eliminated);
    void removeAbsorbedChats(node u);
    count sumOfChatMembers(node u) const;
    void updateMembership(node eliminated, node u);
    void calculateApproxDegree(count chatMembersCount, count numChatMembersExpectSelf, node u);

    virtual void beforeMembershipUpdate(node /*u*/, node /*eliminated*/) {}

    virtual int64_t computePriority(node u, node eliminated) const = 0;

    virtual int64_t initialPriority(node u) const = 0;
};
} // namespace NetworKit

#endif
