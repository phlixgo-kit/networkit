#include <cstdint>
#include <unordered_set>
#include <utility>
#include <vector>
#include <gtest/gtest.h>
#include <networkit/elimination/MFElimination.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {
class MFEliminationGTest : public testing::Test {
protected:
    void SetUp() override {
        const std::vector<std::pair<node, node>> edges = {
            {0, 1}, {1, 2},  {1, 6}, {1, 8}, {1, 9}, {2, 3}, {2, 5},  {2, 7}, {3, 8}, {4, 6},
            {4, 8}, {4, 10}, {5, 6}, {5, 7}, {5, 9}, {7, 9}, {7, 10}, {8, 9}, {8, 10}};
        for (auto [u, v] : edges)
            G.addEdge(u, v);
    }
    Graph G = Graph(11);
    const std::vector<node> terminals = {8, 10};
    const std::vector<node> expectedOrder = {0, 3, 4, 1, 5};
    const std::vector<std::pair<int64_t, node>> expectedQueue = {{1, 2}, {1, 9}, {2, 7}, {3, 6}};
    const std::vector<std::unordered_set<node>> expectedAdjacency = {{},
                                                                     {},
                                                                     {6, 7, 8, 9},
                                                                     {},
                                                                     {},
                                                                     {},
                                                                     {2, 7, 8, 9, 10},
                                                                     {2, 6, 9, 10},
                                                                     {2, 6, 9, 10},
                                                                     {2, 6, 7, 8},
                                                                     {6, 7, 8}};
};

TEST_F(MFEliminationGTest, testCorrectEliminationOrder) {
    MFElimination mf(G, terminals, 5);
    mf.run();
    EXPECT_EQ(mf.getNodesToEliminate(), expectedOrder)
        << "MF elimination did not produce the expected order of eliminated nodes.";
}

TEST_F(MFEliminationGTest, testCorrectPriorityQueue) {
    MFElimination mf(G, terminals, 5);
    mf.run();
    EXPECT_EQ(mf.getPriorityQueueContent(), expectedQueue)
        << "Priority queue content does not match expected content.";
}

TEST_F(MFEliminationGTest, testCorrectAdjacency) {
    MFElimination mf(G, terminals, 5);
    mf.run();
    auto adjacency = mf.getAdjacency();
    ASSERT_EQ(adjacency.size(), expectedAdjacency.size())
        << "Adjacency size does not match expected size.";
    for (node u = 0; u < adjacency.size(); ++u) {
        EXPECT_EQ(adjacency[u], expectedAdjacency[u])
            << "Adjacency for node " << u << " does not match expected adjacency.";
    }
}

TEST_F(MFEliminationGTest, testFillIncreaseChangesNextChoice) {
    // Before step 3: node 6 is second best with fill 3.
    MFElimination mf2(G, terminals, 2);
    mf2.run();
    EXPECT_EQ(mf2.getPriorityQueueContent(),
              (std::vector<std::pair<int64_t, node>>{
                  {2, 4}, {3, 6}, {4, 1}, {4, 2}, {4, 5}, {4, 7}, {4, 9}}));

    // After eliminating 4: node 6 gained neighbors 8 and 10, its fill rose to 4,
    // so node 1 (fill 3) is now the minimum.
    MFElimination mf3(G, terminals, 3);
    mf3.run();
    EXPECT_EQ(mf3.getPriorityQueueContent(), (std::vector<std::pair<int64_t, node>>{
                                                 {3, 1}, {4, 2}, {4, 5}, {4, 6}, {4, 7}, {4, 9}}));
}
} // namespace NetworKit
