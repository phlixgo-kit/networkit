#include <vector>
#include <gtest/gtest.h>
#include <networkit/elimination/MDElimination.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {
class MDEliminationGTest : public testing::Test {
protected:
    void SetUp() override {
        const std::vector<std::pair<node, node>> edges = {
            {0, 1},   {0, 4},   {0, 13},  {0, 14},  {1, 3},   {1, 5},  {1, 8},  {1, 9},  {1, 16},
            {2, 4},   {2, 7},   {3, 10},  {3, 13},  {4, 5},   {4, 8},  {4, 11}, {4, 16}, {5, 9},
            {5, 15},  {6, 9},   {6, 10},  {6, 11},  {7, 11},  {8, 10}, {8, 15}, {9, 11}, {9, 13},
            {10, 11}, {10, 13}, {10, 16}, {11, 15}, {12, 16}, {13, 15}};
        for (auto [u, v] : edges)
            G.addEdge(u, v);
    }
    Graph G = Graph(17);
    const std::vector<node> terminals = {3, 5, 6, 7, 12};
    const count numberNodesToEliminate = 7;
    const std::vector<node> expectedOrder = {14, 2, 0, 8, 16, 9, 15};

    const std::vector<std::unordered_set<node>> expectedDirectNeighbors = {
        {}, {3}, {}, {1, 10, 13}, {}, {}, {10}, {11}, {}, {}, {3, 6}, {7}, {}, {3}, {}, {}, {}};

    const std::vector<std::unordered_set<node>> expectedChatMemberships = {
        {}, {9, 15, 16}, {},      {},   {2, 15, 16}, {9, 15}, {9}, {2}, {},
        {}, {15, 16},    {9, 15}, {16}, {9, 15},     {},      {},  {}};

    const std::vector<std::unordered_set<node>> expectedChatMembers = {{},
                                                                       {},
                                                                       {4, 7},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {1, 5, 6, 11, 13},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {1, 4, 5, 10, 11, 13},
                                                                       {1, 4, 10, 12}};

    const std::vector<std::pair<int64_t, node>> expectedQueue = {
        {7, 4}, {7, 11}, {7, 13}, {8, 1}, {8, 10}};
};

TEST_F(MDEliminationGTest, testCorrectOrder) {
    MDElimination md(G, terminals, numberNodesToEliminate);
    md.run();
    EXPECT_EQ(md.getNodesToEliminate(), expectedOrder)
        << "MD elimination did not produce the expected order of eliminated nodes.";
}

TEST_F(MDEliminationGTest, testIgnoreSelfLoops) {
    for (node u : {4, 8, 12, 14}) {
        G.addEdge(u, u);
    }
    MDElimination md(G, terminals, numberNodesToEliminate);
    md.run();
    EXPECT_EQ(md.getNodesToEliminate(), expectedOrder)
        << "MD elimination did not produce the expected order of eliminated nodes when self-loops "
           "are present.";
}

TEST_F(MDEliminationGTest, testCorrectDirectNeighbors) {
    MDElimination md(G, terminals, numberNodesToEliminate);
    md.run();
    EXPECT_EQ(md.getDirectNeighbors(), expectedDirectNeighbors)
        << "Direct neighbors do not match expected values.";
}

TEST_F(MDEliminationGTest, testCorrectChatMemberships) {
    MDElimination md(G, terminals, numberNodesToEliminate);
    md.run();
    EXPECT_EQ(md.getChatMemberships(), expectedChatMemberships)
        << "Chat memberships do not match expected values.";
}

TEST_F(MDEliminationGTest, testCorrectChatMembers) {
    MDElimination md(G, terminals, numberNodesToEliminate);
    md.run();
    EXPECT_EQ(md.getChatMembers(), expectedChatMembers)
        << "Chat members do not match expected values.";
}

TEST_F(MDEliminationGTest, testCorrectPriorityQueue) {
    MDElimination md(G, terminals, numberNodesToEliminate);
    md.run();
    EXPECT_EQ(md.getPriorityQueueContent(), expectedQueue)
        << "Priority queue content does not match expected content.";
}
} // namespace NetworKit
