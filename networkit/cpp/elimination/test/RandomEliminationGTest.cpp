#include "TestGraphs.hpp"
#include <algorithm>
#include <numeric>
#include <vector>
#include <gtest/gtest.h>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/elimination/RandomElimination.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

class RandomEliminationGTest : public testing::Test {
protected:
    void SetUp() override {
        Aux::Random::setSeed(42, false);
        G = TestGraphs::weightedLoopyGraph(100, 0.2, 0.05);
        terminalNodes.resize(G.upperNodeIdBound());
        std::iota(terminalNodes.begin(), terminalNodes.end(), 0);
        std::shuffle(terminalNodes.begin(), terminalNodes.end(), Aux::Random::getURNG());
        terminalNodes.resize(10);
    }
    Graph G;
    std::vector<node> terminalNodes; 
};


TEST_F(RandomEliminationGTest, testRandomEliminationEliminateAll) {
    RandomElimination re(G, terminalNodes, G.numberOfNodes() - terminalNodes.size());
    re.run();
    std::vector<node> eliminatedNodes = re.getNodesToEliminate();
    EXPECT_EQ(eliminatedNodes.size(), G.numberOfNodes() - terminalNodes.size());
    for (node u : eliminatedNodes) {
        EXPECT_FALSE(std::find(terminalNodes.begin(), terminalNodes.end(), u)
                     != terminalNodes.end())
            << "Eliminated node " << u << " is a terminal node.";
    }
}

TEST_F(RandomEliminationGTest, testRandomEliminiationDifferentSeeds) {
    RandomElimination re(G, terminalNodes, 10);
    re.run();
    Aux::Random::setSeed(43, false);
    RandomElimination re2(G, terminalNodes, 10);
    re2.run();

    EXPECT_EQ(re.getNodesToEliminate().size(), re2.getNodesToEliminate().size())
        << "Random elimination with different seeds should produce the same number of eliminated "
           "nodes.";
    EXPECT_EQ(re.getNodesToEliminate().size(), 10)
        << "Random elimination should eliminate exactly 10 nodes.";
    EXPECT_NE(re.getNodesToEliminate(), re2.getNodesToEliminate())
        << "Random elimination with different seeds should produce different results.";
}
} // namespace NetworKit