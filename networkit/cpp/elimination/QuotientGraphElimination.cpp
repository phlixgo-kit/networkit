#include <networkit/elimination/QuotientGraphElimination.hpp>
#include <algorithm>

namespace NetworKit {

QuotientGraphElimination::QuotientGraphElimination(const Graph &G, std::vector<node> terminalNodes, count numberNodesToEliminate)
    : GreedyElimination(G, std::move(terminalNodes), numberNodesToEliminate),
        directNeighbors(G.upperNodeIdBound()),
        chatMemberships(G.upperNodeIdBound()),
        chatMembers(G.upperNodeIdBound()),
        visited(G.upperNodeIdBound(), 0),
        numberDiffChatMembers(G.upperNodeIdBound(), 0),
        approxDegree(G.upperNodeIdBound(), 0) {}

void QuotientGraphElimination::initialize() {
    G->forNodes([&](node u) {
        auto range = G->neighborRange(u);
        directNeighbors[u] = std::unordered_set<node>(range.begin(), range.end());
        directNeighbors[u].erase(u);
        approxDegree[u] = directNeighbors[u].size();
    });
    G->forNodes([&](node u) {
        if (!isTerminalNode[u]) {
            priority[u] = initialPriority(u);
            pq.insert(priority[u], u);
        }
    });
}

void QuotientGraphElimination::eliminate(node u) {
    buildNewChat(u);
    updateApproxPriority(u);
}

void QuotientGraphElimination::buildNewChat(node eliminated) {
    std::unordered_set<node> newChat = std::move(directNeighbors[eliminated]);
    for (node u : chatMemberships[eliminated]) {
        for (node v : chatMembers[u]) {
            if (v != eliminated) {
                chatMemberships[v].erase(u);
            }
        }
        newChat.merge(chatMembers[u]);
        std::unordered_set<node>().swap(chatMembers[u]);
    }
    newChat.erase(eliminated);
    std::unordered_set<node>().swap(chatMemberships[eliminated]);
    std::unordered_set<node>().swap(directNeighbors[eliminated]);

    for (node u : newChat) {
        directNeighbors[u].erase(eliminated);
    }

    chatMembers[eliminated] = std::move(newChat);
}

void QuotientGraphElimination::updateApproxPriority(node eliminated) {
    calculateChatCount(eliminated);
    const count numChatMembersExpectSelf = chatMembers[eliminated].size() - 1;

    for (node u : chatMembers[eliminated]) {
        removeAbsorbedChats(u);

        const count chatMembersCount = sumOfChatMembers(u);
        beforeMembershipUpdate(u, eliminated);
        updateMembership(eliminated, u);

        calculateApproxDegree(chatMembersCount, numChatMembersExpectSelf, u);

        if (!isTerminalNode[u]) {
            priority[u] = computePriority(u, eliminated);
            pq.changeKey(priority[u], u);
        }
    }
}

void QuotientGraphElimination::calculateApproxDegree(count chatMembersCount, count numChatMembersExpectSelf, node u) {
    const count firstUpperBound = G->numberOfNodes() - nodesToEliminate.size() - 1;
    const count secondUpperBound = approxDegree[u] + numChatMembersExpectSelf;
    const count thirdUpperBound =
        directNeighbors[u].size() + numChatMembersExpectSelf + chatMembersCount;
    approxDegree[u] = std::min({firstUpperBound, secondUpperBound, thirdUpperBound});
}

void QuotientGraphElimination::calculateChatCount(node eliminated) {
    for (node u : chatMembers[eliminated]) {
        for (node v : chatMemberships[u]) {
            if (visited[v] != generationCounter) {
                visited[v] = generationCounter;
                numberDiffChatMembers[v] = chatMembers[v].size();
            }
            numberDiffChatMembers[v]--;
        }
    }
}

void QuotientGraphElimination::removeAbsorbedChats(node u) {
    std::unordered_set<node> eliminateMembership;
    for (node v : chatMemberships[u]) {
        if (numberDiffChatMembers[v] == 0) {
            std::unordered_set<node>().swap(chatMembers[v]);
            eliminateMembership.insert(v);
        }
    }
    for (node v : eliminateMembership)
        chatMemberships[u].erase(v);
}

count QuotientGraphElimination::sumOfChatMembers(node u) const {
    count sum = 0;
    for (node v : chatMemberships[u]) {
        sum += numberDiffChatMembers[v];
    }
    return sum;
}

void QuotientGraphElimination::updateMembership(node eliminated, node u) {
    const auto &newChat = chatMembers[eliminated];
    if (directNeighbors[u].size() <= newChat.size()) {
        for (auto it = directNeighbors[u].begin(); it != directNeighbors[u].end();) {
            if (newChat.contains(*it))
                it = directNeighbors[u].erase(it);
            else
                ++it;
        }
    } else {
        for (node v : newChat)
            directNeighbors[u].erase(v);
    }
    chatMemberships[u].insert(eliminated);
}

} // namespace NetworKit