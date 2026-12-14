#include "TestGraphs.hpp"
#include <algorithm>
#include <numeric>
#include <vector>
#include <gtest/gtest.h>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/elimination/RandomElimination.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

class EliminationGTest : public testing::Test {
protected:
    void SetUp() override {
        Aux::Random::setSeed(42, false);
    }
};

TEST_F(EliminationGTest, testFalseInput) {
    Graph G = TestGraphs::weightedLoopyGraph(100, 0.2, 0.05);
    std::vector<node> terminalNodes(G.upperNodeIdBound());
    std::iota(terminalNodes.begin(), terminalNodes.end(), 0);
    std::shuffle(terminalNodes.begin(), terminalNodes.end(), Aux::Random::getURNG());
    terminalNodes.resize(10);

    EXPECT_THROW(
        RandomElimination rm(G, terminalNodes, G.numberOfNodes() - terminalNodes.size() + 1),
        std::runtime_error);
    EXPECT_THROW(RandomElimination rm(G, terminalNodes, 0), std::runtime_error);
    EXPECT_THROW(RandomElimination rm(G, terminalNodes, G.numberOfNodes()), std::runtime_error);
    EXPECT_THROW(RandomElimination rm(G, {G.upperNodeIdBound() + 1}, 1), std::runtime_error);
    G = Graph(10, true, true, false);
    EXPECT_THROW(RandomElimination rm(G, {1}, 1), std::runtime_error);
}
} // namespace NetworKit