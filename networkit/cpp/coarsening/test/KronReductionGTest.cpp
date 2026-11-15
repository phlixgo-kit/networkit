#include <functional>
#include <queue>
#include <Eigen/Dense>
#include <gtest/gtest.h>
#include <networkit/coarsening/KronReduction.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/auxiliary/Random.hpp>

namespace NetworKit {

class KronReductionGTest : public testing::Test {
protected:
    METISGraphReader reader;
    std::vector<double> eliminationFractions = {0.1, 0.3, 0.5, 0.7, 0.9};
};

Eigen::MatrixXd createLaplacian(const Graph &G) {
    const count N = G.upperNodeIdBound();
    Eigen::MatrixXd L = Eigen::MatrixXd::Zero(N, N);
    G.forEdges([&](node u, node v, edgeweight w) {
        if ( u != v) {
            L(u, v) -= w;
            L(v, u) -= w;
            L(u, u) += w;
            L(v, v) += w;
        } else {
            L(u, u) += w;
        }
    });
    return L;
}


void reduceNodebyNode(Graph &G, std::vector<node> nodesToEliminate) {
    using Entry = std::pair<count, node>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> pq_lowestDegree;
    for (node u : nodesToEliminate) {
        pq_lowestDegree.push({G.degree(u), u});
    }
    std::vector<bool> handledNeighbors(G.upperNodeIdBound(), false);

    while (!pq_lowestDegree.empty()) {
        auto [_, u] = pq_lowestDegree.top();
        pq_lowestDegree.pop();
        std::fill(handledNeighbors.begin(), handledNeighbors.end(), false);
        double denominator = G.weightedDegree(u);
        G.forNeighborsOf(u, [&](node v, edgeweight w) {
            handledNeighbors[v] = true;
            G.forNeighborsOf(u, [&](node l, edgeweight k) {
                if (!handledNeighbors[l]) {
                    double uv_edgeweight = (w * k) / denominator;
                    if (v == u) {
                        G.increaseWeight(l, l, uv_edgeweight);
                    } else if (l == u) {
                        G.increaseWeight(v, v, uv_edgeweight);
                    } else {
                        G.increaseWeight(v, l, uv_edgeweight);
                    }
                }
            });
        });
        G.removeNode(u);
    }
}

void validateReducedGraphNodes(const Graph &expected, const Graph &computed) {
    ASSERT_EQ(expected.numberOfNodes(), computed.numberOfNodes());

    expected.forNodes([&](node u) {
        ASSERT_TRUE(computed.hasNode(u)) << "Node " << u << " is missing in the reduced graph";
    });
}

void validateReducedGraphEdges(const Graph &expected, const Graph &computed, double tol) {
    ASSERT_EQ(expected.numberOfEdges(), computed.numberOfEdges());

    expected.forEdges([&](node u, node v, edgeweight ew) {
        EXPECT_TRUE(computed.hasEdge(u, v)) << "Edge (" << u << ", " << v << ") is missing";
        EXPECT_NEAR(computed.weight(u, v), ew, tol)
            << "Incorrect weight for edge (" << u << ", " << v << ")";
    });
}

void expectLaplacianMatches(const GraphLaplacian &computed, const Eigen::MatrixXd &expected,
                            const Graph &G, double tol) {
    const Eigen::MatrixXd Q(computed.Q);
    G.forNodes([&](node u) {
        G.forNodes([&](node v) {
            EXPECT_NEAR(Q(computed.nodeToRow[u], computed.nodeToRow[v]), expected(u, v), tol)
                << "Laplace-Eintrag (" << u << ", " << v << ")";
        });
    });
}

void validateNodeRowMappingGred(const GraphLaplacian &L, const Graph &G,
                                const std::vector<bool> &eliminateNodes) {
    count eliminationCounter = 0;
    G.forNodes([&](node u) {
        if (L.nodeToRow[u] != u - eliminationCounter) {
            ASSERT_TRUE(u > L.nodeToRow[u]);
            for (int i = L.nodeToRow[u] + eliminationCounter; i < u; ++i) {
                ASSERT_TRUE(eliminateNodes[i]);
                eliminationCounter++;
            }
        }
        ASSERT_TRUE(u == L.rowToNode[L.nodeToRow[u]])
            << "Row to  mapping is incorrect for node " << u;
    });
}

void validateNodeRowMappingOrig(const GraphLaplacian &L, const Graph &G, count numberRemainingNodes,
                                const std::vector<bool> &eliminateNodes) {
    index idx_remaining_nodes = 0;
    index idx_eliminated_nodes = numberRemainingNodes;
    G.forNodes([&](node u) {
        if (eliminateNodes[u]) {
            ASSERT_EQ(L.nodeToRow[u], idx_eliminated_nodes);
            ASSERT_EQ(L.rowToNode[idx_eliminated_nodes], u);
            idx_eliminated_nodes++;
        } else {
            ASSERT_EQ(L.nodeToRow[u], idx_remaining_nodes);
            ASSERT_EQ(L.rowToNode[idx_remaining_nodes], u);
            idx_remaining_nodes++;
        }
    });
}

void validateSymmetricLaplacian(const GraphLaplacian &L, double tol) {
    ASSERT_EQ(L.Q.rows(), L.Q.cols());
    const SpMat X = L.Q - SpMat(L.Q.transpose());

    double maxDiff = 0.0;
    for (Eigen::Index k = 0; k < X.outerSize(); ++k) {
        for (SpMat::InnerIterator it(X, k); it; ++it) {
            maxDiff = std::max(maxDiff, std::abs(it.value()));
        }
    }
    EXPECT_LE(maxDiff, tol) << "Laplacian is not symmetric. Max difference: " << maxDiff;
}

void validateRowSum(const GraphLaplacian &L, const Graph &G, double tol, bool hasSelfLoops) {
    const Eigen::VectorXd x = L.Q * Eigen::VectorXd::Ones(L.Q.rows());
    for (Eigen::Index k = 0; k < x.size(); ++k) {
        if (hasSelfLoops && G.hasEdge(L.rowToNode[k], L.rowToNode[k])) {
            EXPECT_GT(x(k), 0.0) << "Row sum must be postive, because of a self-loop for row " << k
                                   << ". Row sum: " << x(k);
        } else {
            EXPECT_NEAR(x(k), 0.0, tol) << "Row sum is not zero for row " << k
                                        << ". Row sum: " << x(k);
        }
    }
}

void validateExistingPath(const Graph &G, const Graph &Gred, std::vector<bool> &eliminateNodes) {
    std::vector<bool> visited(G.upperNodeIdBound(), false);
    Gred.forEdges([&](node u, node v) {
        std::fill(visited.begin(), visited.end(), false);
        std::queue<node> q;
        q.push(u);
        visited[u] = true;

        while (!q.empty()) {
            node current = q.front();
            q.pop();

            G.forNeighborsOf(current, [&](node neighbor) {
                if (visited[neighbor]) {
                    return;
                }
                if (neighbor == v) {
                    visited[neighbor] = true;
                    return;
                }
                if (eliminateNodes[neighbor]) {
                    visited[neighbor] = true;
                    q.push(neighbor);
                }
            });
        }
        if (!visited[v]) {
            FAIL() << "No path exists between nodes " << u << " and " << v
                   << " in the reduced graph.";
        }
    });
}

void validateSamePotentials(const GraphLaplacian &Qred, const GraphLaplacian &Q, double tol) {
    Eigen::VectorXd b = Eigen::VectorXd::Zero(Q.Q.rows() - 1);
    Eigen::VectorXd b_red = Eigen::VectorXd::Zero(Qred.Q.rows() - 1);
    for (count i = 0; i < Qred.Q.rows() - 1; ++i) {
        b(i) = Aux::Random::real(-1.0, 1.0);
        b_red(i) = b(i);
    }
    Solver solver;
    solver.compute(Q.Q.bottomRightCorner(Q.Q.rows() - 1, Q.Q.cols() - 1));
    Eigen::VectorXd x = solver.solve(b);
    solver.compute(Qred.Q.bottomRightCorner(Qred.Q.rows() - 1, Qred.Q.cols() - 1));
    Eigen::VectorXd x_red = solver.solve(b_red);
    for (count i = 0; i < Qred.Q.rows() - 1; ++i) {
        EXPECT_NEAR(x(i), x_red(i), tol)
            << "Potentials do not match for node " << Q.rowToNode[i + 1] << ". x: " << x(i)
            << ", x_red: " << x_red(i);
    }
}

void validate(const Graph &G, std::vector<node> nodesToEliminate, double tol = 1e-11) {
    KronReduction kr(G, nodesToEliminate);
    kr.run();
    const Graph &GredComputed = kr.getReducedGraph();

    Graph expectedGred = GraphTools::toWeighted(G);
    reduceNodebyNode(expectedGred, nodesToEliminate);

    ASSERT_NO_FATAL_FAILURE(validateReducedGraphNodes(expectedGred, GredComputed));
    ASSERT_NO_FATAL_FAILURE(validateReducedGraphEdges(expectedGred, GredComputed, tol));

    GraphLaplacian reducedLaplacian(kr.getReducedGraphLaplacian());
    GraphLaplacian originalLaplacian(kr.getOriginalGraphLaplacian());

    ASSERT_NO_FATAL_FAILURE(validateSamePotentials(reducedLaplacian, originalLaplacian, tol));
    ASSERT_NO_FATAL_FAILURE(validateSymmetricLaplacian(originalLaplacian, tol));
    ASSERT_NO_FATAL_FAILURE(validateSymmetricLaplacian(reducedLaplacian, tol));
    ASSERT_NO_FATAL_FAILURE(validateRowSum(originalLaplacian, G, tol, G.numberOfSelfLoops() > 0));
    ASSERT_NO_FATAL_FAILURE(validateRowSum(reducedLaplacian, GredComputed, tol, GredComputed.numberOfSelfLoops() > 0));

    ASSERT_NO_FATAL_FAILURE(expectLaplacianMatches(originalLaplacian, createLaplacian(G), G, tol));

    ASSERT_NO_FATAL_FAILURE(
        expectLaplacianMatches(reducedLaplacian, createLaplacian(expectedGred), expectedGred, tol));

    std::vector<bool> eliminateNodes(G.upperNodeIdBound(), false);
    for (node u : nodesToEliminate) {
        eliminateNodes[u] = true;
    }
    ASSERT_NO_FATAL_FAILURE(validateExistingPath(G, GredComputed, eliminateNodes));

    ASSERT_NO_FATAL_FAILURE(validateNodeRowMappingOrig(
        originalLaplacian, G, G.numberOfNodes() - nodesToEliminate.size(), eliminateNodes));
    validateNodeRowMappingGred(reducedLaplacian, expectedGred, eliminateNodes);
}

size_t numberNodesToEliminate(const Graph &G, double fraction) {
    return std::max(1, (int)(G.numberOfNodes() * fraction));
}

Graph generateWeightedLoopyGraph(count n, double edgeProbability, double selfLoopFraction) {
    Graph G = ErdosRenyiGenerator(n, edgeProbability).generate();
    G = ConnectedComponents::extractLargestConnectedComponent(G, true);
    GraphTools::randomizeWeights(G, std::uniform_real_distribution<edgeweight>(1.0, 10.0));

    count numSelfLoops = (count)(G.numberOfNodes() * selfLoopFraction);
    for (node u : GraphTools::randomNodes(G, numSelfLoops)) {
        G.addEdge(u, u, Aux::Random::real(1.0, 10.0));
    }
    return G;
}

TEST_F(KronReductionGTest, testTinyGraph) {
    Aux::Random::setSeed(42, false);
    const Graph G = reader.read("input/tiny_01.graph");
    for (double fraction : eliminationFractions) {
        validate(G, GraphTools::randomNodes(G, numberNodesToEliminate(G, fraction)));
    }
}

TEST_F(KronReductionGTest, testWeightedGraph) {
    Aux::Random::setSeed(42, false);
    const Graph G = reader.read("input/lesmis.graph");
    for (double fraction : eliminationFractions) {
        validate(G, GraphTools::randomNodes(G, numberNodesToEliminate(G, fraction)));
    }
}

TEST_F(KronReductionGTest, testLoopyGraph) {
    Aux::Random::setSeed(42, false);
    for (count numNodes : {50, 100, 250}) {
        for (double edgeProbability : {0.1, 0.2, 0.5}) {
            for (double selfLoopFraction : {0.1, 0.5, 0.9}) {
                for (double fraction : eliminationFractions) {
                    Graph G = generateWeightedLoopyGraph(numNodes, edgeProbability,
                                                         selfLoopFraction);
                    validate(G, GraphTools::randomNodes(G, numberNodesToEliminate(G, fraction)));
                }
            }
        }
    }
    
}
} // namespace NetworKit
