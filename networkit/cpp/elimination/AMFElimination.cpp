#include <networkit/elimination/AMFElimination.hpp>
#include <algorithm>
#include <iterator>

namespace NetworKit {

AMFElimination::AMFElimination(const Graph &G, std::vector<node> terminalNodes,
                               count numberNodesToEliminate)
    : QuotientGraphElimination(G, std::move(terminalNodes), numberNodesToEliminate), sharedMemberships(G.upperNodeIdBound()), fillExcessOfCurrentNode(0) {}


/**
 * Returns the exact initial fill of u: the number of pairs (a, b) ∈ N(u) × N(u) with a < b and {a, b} ∉ E.
 */
int64_t AMFElimination::initialPriority(node u) const {
    count fill = 0;
    const auto &nbrs = directNeighbors[u];
    for (auto it = nbrs.begin(); it != nbrs.end(); ++it)
        for (auto jt = std::next(it); jt != nbrs.end(); ++jt)
            if (!directNeighbors[*it].contains(*jt))
                ++fill;
    return fill;
}

/**
 * Computes the fill that C(approxDegree[u], 2) overcounts because pairs inside u's old chats
 * are already adjacent; computePriority() subtracts it later. Afterwards s(c, p) is incremented
 * for every old chat c of u. Must run before the membership update, since both steps need the
 * old chats of u without the new chat p.
 */
void AMFElimination::beforeMembershipUpdate(node u, node eliminated) {
    fillExcessOfCurrentNode = calculateFillExcess(u);
    for (node v : chatMemberships[u]) {
        ++sharedMemberships[std::min(v, eliminated)][std::max(v, eliminated)];
    }
}

/**
 * Computes the pairs in N(u) that are already adjacent via u's old chats (without the new chat p):
 *
 *   excess(u) = Σ_c [ C(|L_c|-1, 2) - C(|L_c ∩ L_p|-1, 2) ] - Σ_{c<c'} C(|L_c ∩ L_c'|-1, 2)
 * 
 * Pairs inside L_elem are excluded because computePriority() already subtracts C(|L_elem|-1, 2).
 */
int64_t AMFElimination::calculateFillExcess(node u) const {
    int64_t fillExcess = 0;
    for (node v : chatMemberships[u]) {
        // pairs inside L_c without u (all adjacent)
        count fillExcessInChats = binomial(chatMembers[v].size() - 1, 2);
        // pairs inside L_c ∩ L_elem without u, already covered by the new chat
        count doubleCounted = binomial(chatMembers[v].size() - numberDiffChatMembers[v] - 1, 2);
        fillExcess += static_cast<int64_t>(fillExcessInChats - doubleCounted);
    }
    // pairs in the overlap of two old chats were counted in both chats; remove the duplicate
    fillExcess -= static_cast<int64_t>(calculateDoubleCountedBetweenOldChats(u));
    return fillExcess;
}

/**
 * Returns the number of pairs that lie in the overlap of two old chats of u (without u itself):
 *
 *   Σ_{c<c' ∈ E_u} C(|L_c ∩ L_c'| - 1, 2)
 *
 * The overlap sizes are read from sharedMemberships (key: smaller chat id, then larger chat id).
 * A missing entry means the chats share no members.
 */
count AMFElimination::calculateDoubleCountedBetweenOldChats(node u) const {
    count result = 0;
    for (auto it = chatMemberships[u].begin(); it != chatMemberships[u].end(); ++it) {
        for (auto jt = std::next(it); jt != chatMemberships[u].end(); ++jt) {
            auto small = *it < *jt ? *it : *jt;
            auto big = *it >= *jt ? *it : *jt;
            auto found = sharedMemberships[small].find(big);
            if (found != sharedMemberships[small].end() && found->second > 1)
                result += binomial(found->second - 1, 2);
        }
    }
    return result;
}

int64_t AMFElimination::computePriority(node u, node eliminated) const {
    const count newChatExceptSelf = chatMembers[eliminated].size() - 1;
    return static_cast<int64_t>(binomial(approxDegree[u], 2)) - static_cast<int64_t>(binomial(newChatExceptSelf, 2))
                                - fillExcessOfCurrentNode;
}

count AMFElimination::binomial(count n, count m) {
    if (m > n)
        return 0;
    if (m == 0 || m == n)
        return 1;

    if (m > n - m)
        m = n - m;

    count result = 1;

    for (count i = 1; i <= m; ++i) {
        result = result * (n - m + i) / i;
    }
    return result;
}

} // namespace NetworKit
