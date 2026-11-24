#include "TestGraphs.hpp"
#include <algorithm>
#include <numeric>
#include <vector>
#include <gtest/gtest.h>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/elimination/AMDElimination.hpp>
#include <networkit/elimination/Elimination.hpp>
#include <networkit/elimination/RandomElimination.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

class EliminationGTest : public testing::Test {};

TEST_F(EliminationGTest, testFalseInput) {
    Aux::Random::setSeed(42, false);
    Graph G = TestGraphs::weightedLoopyGraph(100, 0.2, 0.05);
    std::vector<node> terminalNodes(G.upperNodeIdBound());
    std::iota(terminalNodes.begin(), terminalNodes.end(), 0);
    std::shuffle(terminalNodes.begin(), terminalNodes.end(), Aux::Random::getURNG());
    terminalNodes.resize(10);

    ASSERT_THROW(
        RandomElimination re(G, terminalNodes, G.numberOfNodes() - terminalNodes.size() + 1),
        std::runtime_error);
    ASSERT_THROW(RandomElimination re(G, terminalNodes, 0), std::runtime_error);
    ASSERT_THROW(RandomElimination re(G, terminalNodes, G.numberOfNodes()), std::runtime_error);
    ASSERT_THROW(RandomElimination re(G, {G.upperNodeIdBound() + 1}, 1), std::runtime_error);
    G = Graph(10, true, true, false);
    ASSERT_THROW(RandomElimination re(G, {1}, 1), std::runtime_error);
}

TEST_F(EliminationGTest, testRandomEliminationEliminateAll) {
    Aux::Random::setSeed(42, false);
    Graph G = TestGraphs::weightedLoopyGraph(100, 0.2, 0.05);
    std::vector<node> terminalNodes(G.upperNodeIdBound());
    std::iota(terminalNodes.begin(), terminalNodes.end(), 0);
    std::shuffle(terminalNodes.begin(), terminalNodes.end(), Aux::Random::getURNG());
    terminalNodes.resize(10);

    RandomElimination re(G, terminalNodes, G.numberOfNodes() - terminalNodes.size());
    re.run();
    std::vector<node> eliminatedNodes = re.getNodesToEliminate();
    ASSERT_EQ(eliminatedNodes.size(), G.numberOfNodes() - terminalNodes.size());
    for (node u : eliminatedNodes) {
        ASSERT_FALSE(std::find(terminalNodes.begin(), terminalNodes.end(), u)
                     != terminalNodes.end())
            << "Eliminated node " << u << " is a terminal node.";
    }

    ASSERT_TRUE(re.getRunningTime() >= 0) << "Running time should be non-negative.";
}

TEST_F(EliminationGTest, testRandomEliminiationDifferentSeeds) {
    Aux::Random::setSeed(42, false);
    Graph G = TestGraphs::weightedLoopyGraph(100, 0.2, 0.05);
    std::vector<node> terminalNodes(G.upperNodeIdBound());
    std::iota(terminalNodes.begin(), terminalNodes.end(), 0);
    std::shuffle(terminalNodes.begin(), terminalNodes.end(), Aux::Random::getURNG());
    terminalNodes.resize(10);

    RandomElimination re(G, terminalNodes, 10);
    re.run();
    Aux::Random::setSeed(43, false);
    RandomElimination re2(G, terminalNodes, 10);
    re2.run();

    ASSERT_EQ(re.getNodesToEliminate().size(), re2.getNodesToEliminate().size())
        << "Random elimination with different seeds should produce the same number of eliminated "
           "nodes.";
    ASSERT_TRUE(re.getNodesToEliminate().size() == 10)
        << "Random elimination should eliminate exactly 10 nodes.";
    ASSERT_NE(re.getNodesToEliminate(), re2.getNodesToEliminate())
        << "Random elimination with different seeds should produce different results.";
}

namespace {

Graph amdTestGraph() {
    Graph G(20);
    const std::vector<std::pair<node, node>> edges = {
        {0, 5},   {0, 10},  {0, 12},  {0, 13},  {0, 15},  {0, 17},  {1, 2},   {1, 5},   {1, 10},
        {1, 11},  {1, 17},  {2, 3},   {2, 7},   {2, 11},  {2, 13},  {2, 16},  {2, 19},  {3, 5},
        {3, 10},  {3, 11},  {3, 14},  {4, 16},  {4, 18},  {5, 6},   {5, 9},   {6, 13},  {6, 15},
        {7, 14},  {8, 10},  {8, 14},  {8, 16},  {8, 17},  {10, 16}, {10, 17}, {11, 12}, {11, 15},
        {11, 16}, {11, 17}, {12, 14}, {12, 15}, {13, 14}, {13, 16}, {14, 17}, {15, 17}};
    for (auto [u, v] : edges)
        G.addEdge(u, v);
    return G;
}

const std::vector<node> amdTerminals = {3, 8, 9, 10, 11, 13, 16, 19};
const std::vector<node> amdExpectedOrder = {18, 4, 7, 6, 12, 1, 15, 0, 17, 14, 5, 2};

} // namespace

TEST_F(EliminationGTest, testAMDEliminationCorrectOrder) {
    Graph G = amdTestGraph();
    AMDElimination amd(G, amdTerminals, 12);
    amd.run();
    EXPECT_EQ(amd.getNodesToEliminate(), amdExpectedOrder)
        << "AMD elimination did not produce the expected order of eliminated nodes.";
}

TEST_F(EliminationGTest, testAMDEliminationIgnoreSelfLoops) {
    Graph G = amdTestGraph();
    for (node u : {0, 4, 12, 18}) {
        G.addEdge(u, u);
    }
    AMDElimination amd(G, amdTerminals, 12);
    amd.run();
    EXPECT_EQ(amd.getNodesToEliminate(), amdExpectedOrder)
        << "AMD elimination did not produce the expected order of eliminated nodes when self-loops "
           "are present.";
}
} // namespace NetworKit
