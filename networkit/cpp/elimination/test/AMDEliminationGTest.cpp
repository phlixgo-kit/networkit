#include <cstdint>
#include <unordered_set>
#include <utility>
#include <vector>
#include <gtest/gtest.h>
#include <networkit/elimination/AMDElimination.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

class AMDEliminationGTest : public testing::Test {
protected:
    void SetUp() override {
        const std::vector<std::pair<node, node>> edges = {
            {0, 2},  {0, 5},  {0, 7},  {0, 8},  {0, 12}, {1, 3},  {1, 6},  {1, 7},
            {1, 8},  {1, 9},  {1, 10}, {1, 11}, {3, 4},  {3, 6},  {3, 8},  {3, 10},
            {3, 12}, {3, 13}, {4, 8},  {4, 9},  {4, 10}, {5, 7},  {5, 8},  {5, 11},
            {5, 12}, {6, 7},  {6, 8},  {6, 10}, {6, 12}, {8, 10}, {9, 12}, {10, 11}};
        for (auto [u, v] : edges)
            G.addEdge(u, v);
    }

    Graph G = Graph(14);
    const std::vector<node> terminals = {2, 3, 4, 9};
    const count numberNodesToEliminate = 5;

    const std::vector<node> expectedOrder = {13, 11, 7, 12, 10};

    const std::vector<std::unordered_set<node>> expectedDirectNeighbors = {
        {2, 8}, {9}, {0}, {}, {9}, {}, {}, {}, {0}, {1, 4}, {}, {}, {}, {}};

    const std::vector<std::unordered_set<node>> expectedChatMemberships = {
        {7, 12}, {7, 10}, {},   {10, 12}, {10}, {7, 10, 12}, {7, 10, 12},
        {},      {10},    {12}, {},       {},   {},          {}};

    const std::vector<std::unordered_set<node>> expectedChatMembers = {
        {}, {}, {}, {}, {}, {}, {}, {0, 1, 5, 6}, {}, {}, {1, 3, 4, 5, 6, 8}, {}, {0, 3, 5, 6, 9},
        {}};

    const std::vector<std::pair<int64_t, node>> expectedQueue = {
        {6, 8}, {7, 0}, {7, 1}, {8, 5}, {8, 6}};
};

TEST_F(AMDEliminationGTest, testCorrectOrder) {
    AMDElimination amd(G, terminals, numberNodesToEliminate);
    amd.run();
    EXPECT_EQ(amd.getNodesToEliminate(), expectedOrder)
        << "AMD elimination did not produce the expected order of eliminated nodes.";
}

TEST_F(AMDEliminationGTest, testCorrectDirectNeighbors) {
    AMDElimination amd(G, terminals, numberNodesToEliminate);
    amd.run();
    EXPECT_EQ(amd.getDirectNeighbors(), expectedDirectNeighbors)
        << "Direct neighbors do not match expected values.";
}

TEST_F(AMDEliminationGTest, testCorrectChatMemberships) {
    AMDElimination amd(G, terminals, numberNodesToEliminate);
    amd.run();
    EXPECT_EQ(amd.getChatMemberships(), expectedChatMemberships)
        << "Chat memberships do not match expected values.";
}

TEST_F(AMDEliminationGTest, testCorrectChatMembers) {
    AMDElimination amd(G, terminals, numberNodesToEliminate);
    amd.run();
    EXPECT_EQ(amd.getChatMembers(), expectedChatMembers)
        << "Chat members do not match expected values.";
}

TEST_F(AMDEliminationGTest, testCorrectPriorityQueue) {
    AMDElimination amd(G, terminals, numberNodesToEliminate);
    amd.run();
    EXPECT_EQ(amd.getPriorityQueueContent(), expectedQueue)
        << "Priority queue content does not match expected content.";
}

TEST_F(AMDEliminationGTest, testIgnoreSelfLoops) {
    for (node u : {2, 7, 11, 12}) {
        G.addEdge(u, u);
    }
    AMDElimination amd(G, terminals, numberNodesToEliminate);
    amd.run();
    EXPECT_EQ(amd.getNodesToEliminate(), expectedOrder)
        << "Self-loops must not influence the elimination order.";
    EXPECT_EQ(amd.getPriorityQueueContent(), expectedQueue)
        << "Self-loops must not be counted in the approximate degree.";
    EXPECT_EQ(amd.getDirectNeighbors(), expectedDirectNeighbors)
        << "Self-loops must not appear in the direct neighbors.";
}
} // namespace NetworKit
