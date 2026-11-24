#ifndef NETWORKIT_ELIMINATION_TEST_TESTGRAPHS_HPP_
#define NETWORKIT_ELIMINATION_TEST_TESTGRAPHS_HPP_

#include <random>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>

namespace NetworKit::TestGraphs {
    
inline Graph weightedLoopyGraph(count n, double edgeProbability, double selfLoopFraction) {
    Graph G = ErdosRenyiGenerator(n, edgeProbability).generate();
    G = ConnectedComponents::extractLargestConnectedComponent(G, true);
    GraphTools::randomizeWeights(G, std::uniform_real_distribution<edgeweight>(1.0, 10.0));

    count numSelfLoops = (count)(G.numberOfNodes() * selfLoopFraction);
    for (node u : GraphTools::randomNodes(G, numSelfLoops)) {
        G.addEdge(u, u, Aux::Random::real(1.0, 10.0));
    }
    return G;
}
} // namespace NetworKit::TestGraphs

#endif
