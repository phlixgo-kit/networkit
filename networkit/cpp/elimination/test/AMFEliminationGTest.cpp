#include <cstdint>
#include <unordered_set>
#include <utility>
#include <vector>
#include <gtest/gtest.h>
#include <networkit/elimination/AMFElimination.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

class AMFEliminationGTest : public testing::Test {
protected:
    void SetUp() override {
        const std::vector<std::pair<node, node>> edges = {
            {0, 8},  {0, 15}, {1, 3},   {1, 13},  {1, 15},  {2, 6},  {2, 9},  {2, 12}, {2, 15},
            {3, 5},  {3, 10}, {3, 11},  {3, 15},  {5, 6},   {5, 8},  {5, 9},  {5, 12}, {5, 14},
            {5, 16}, {6, 8},  {6, 14},  {8, 10},  {8, 12},  {8, 13}, {8, 14}, {8, 16}, {9, 10},
            {9, 13}, {9, 15}, {10, 11}, {10, 12}, {13, 14}, {15, 16}};
        G.removeNode(7);
        for (auto [u, v] : edges)
            G.addEdge(u, v);
    }

    Graph G = Graph(17);
    const std::vector<node> terminals = {1, 4, 11, 14, 15};
    const count numberNodesToEliminate = 6;

    const std::vector<node> expectedOrder = {0, 16, 6, 12, 13, 3};

    const std::vector<std::unordered_set<node>> expectedDirectNeighbors = {
        {}, {}, {9, 15}, {}, {}, {9}, {}, {}, {}, {2, 5, 10, 15}, {9}, {}, {}, {}, {}, {2, 9}, {}};

    const std::vector<std::unordered_set<node>> expectedChatMemberships = {
        {},   {3, 13}, {6, 12}, {}, {}, {3, 6, 12, 16}, {},      {}, {6, 12, 13, 16},
        {13}, {3, 12}, {3},     {}, {}, {6, 13},        {3, 16}, {}};

    const std::vector<std::unordered_set<node>> expectedChatMembers = {{},
                                                                       {},
                                                                       {},
                                                                       {1, 5, 10, 11, 15},
                                                                       {},
                                                                       {},
                                                                       {2, 5, 8, 14},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {},
                                                                       {2, 5, 8, 10},
                                                                       {1, 8, 9, 14},
                                                                       {},
                                                                       {},
                                                                       {5, 8, 15}};

    const std::vector<std::pair<int64_t, node>> expectedQueue = {
        {10, 2}, {12, 10}, {18, 9}, {24, 5}, {27, 8}};
};

TEST_F(AMFEliminationGTest, testCorrectOrder) {
    AMFElimination amf(G, terminals, numberNodesToEliminate);
    amf.run();
    EXPECT_EQ(amf.getNodesToEliminate(), expectedOrder)
        << "AMF elimination did not produce the expected order of eliminated nodes.";
}

TEST_F(AMFEliminationGTest, testCorrectDirectNeighbors) {
    AMFElimination amf(G, terminals, numberNodesToEliminate);
    amf.run();
    EXPECT_EQ(amf.getDirectNeighbors(), expectedDirectNeighbors)
        << "Direct neighbors do not match expected values.";
}

TEST_F(AMFEliminationGTest, testCorrectChatMemberships) {
    AMFElimination amf(G, terminals, numberNodesToEliminate);
    amf.run();
    EXPECT_EQ(amf.getChatMemberships(), expectedChatMemberships)
        << "Chat memberships do not match expected values.";
}

TEST_F(AMFEliminationGTest, testCorrectChatMembers) {
    AMFElimination amf(G, terminals, numberNodesToEliminate);
    amf.run();
    EXPECT_EQ(amf.getChatMembers(), expectedChatMembers)
        << "Chat members do not match expected values.";
}

TEST_F(AMFEliminationGTest, testCorrectPriorityQueue) {
    AMFElimination amf(G, terminals, numberNodesToEliminate);
    amf.run();
    EXPECT_EQ(amf.getPriorityQueueContent(), expectedQueue)
        << "Priority queue content does not match expected content.";
}
} // namespace NetworKit
