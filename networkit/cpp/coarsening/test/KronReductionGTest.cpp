#include <functional>
#include <queue>
#include "../../elimination/test/TestGraphs.hpp"
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <gtest/gtest.h>
#include <networkit/auxiliary/Random.hpp>
#include <networkit/coarsening/KronReduction.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/generators/ClusteredRandomGraphGenerator.hpp>
#include <networkit/generators/ErdosRenyiGenerator.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/io/METISGraphReader.hpp>

namespace NetworKit {

class KronReductionGTest : public testing::Test {

protected:
    METISGraphReader reader;
    std::vector<double> eliminationFractions = {0.1, 0.3, 0.5, 0.7, 0.9};
    const double tol = 1e-10;

    count numberNodesToEliminate(const Graph &G, double fraction) const;
    void validateKronReduction(const Graph &G, const std::vector<node> &nodesToEliminate) const;
    Eigen::MatrixXd createLaplacian(const Graph &G) const;
    void reduceNodebyNode(Graph &G, const std::vector<node> &nodesToEliminate) const;
    void validateReducedGraphNodes(const Graph &expected, const Graph &computed) const;
    void validateReducedGraphEdges(const Graph &expected, const Graph &computed) const;
    void validateLaplacianMatches(const GraphLaplacian &computed, const Eigen::MatrixXd &expected,
                                  const Graph &G) const;
    void validateNodeRowMappingGred(const GraphLaplacian &L, const Graph &G,
                                    const std::vector<bool> &eliminateNodes) const;
    void validateNodeRowMappingOrig(const GraphLaplacian &L, const Graph &G,
                                    count numberRemainingNodes,
                                    const std::vector<bool> &eliminateNodes) const;
    void validateSymmetricLaplacian(const GraphLaplacian &L) const;
    void validateRowSum(const GraphLaplacian &L, const Graph &G) const;
    void validateExistingPath(const Graph &G, const Graph &Gred,
                              const std::vector<bool> &eliminateNodes) const;
    void validateSamePotentials(const GraphLaplacian &Qred, const GraphLaplacian &Q,
                                bool hasSelfLoops) const;
    void validateEffectiveResistancesPreserved(const GraphLaplacian &Q, const GraphLaplacian &Qred,
                                               const Graph &originalGraph,
                                               const Graph &reducedGraph) const;
    Eigen::MatrixXd calculatePseudoInverse(const SpMat &Q, const Graph &G) const;
    Eigen::MatrixXd calculatePseudoInverseEigenValueDecomposition(const SpMat &Q) const;
};

TEST_F(KronReductionGTest, testTinyGraph) {
    Aux::Random::setSeed(42, false);
    const Graph G = reader.read("input/tiny_01.graph");
    for (double fraction : eliminationFractions) {
        validateKronReduction(G, GraphTools::randomNodes(G, numberNodesToEliminate(G, fraction)));
    }
}

TEST_F(KronReductionGTest, testWeightedGraph) {
    Aux::Random::setSeed(42, false);
    const Graph G = reader.read("input/lesmis.graph");
    for (double fraction : eliminationFractions) {
        validateKronReduction(G, GraphTools::randomNodes(G, numberNodesToEliminate(G, fraction)));
    }
}

TEST_F(KronReductionGTest, testWeightedLoopyGraph) {
    Aux::Random::setSeed(42, false);
    for (count numNodes : {50, 100, 250}) {
        for (double fraction : eliminationFractions) {
            const Graph G = TestGraphs::weightedLoopyGraph(numNodes, 0.2, 0.1);
            validateKronReduction(G,
                                  GraphTools::randomNodes(G, numberNodesToEliminate(G, fraction)));
        }
    }
}

TEST_F(KronReductionGTest, testFillInAndEdgeMetricsSmallGraph) {
    Graph G = Graph(10);
    G.addEdge(0, 1);
    G.addEdge(0, 7);
    G.addEdge(1, 2);
    G.addEdge(1, 9);
    G.addEdge(2, 3);
    G.addEdge(2, 2);
    G.addEdge(3, 4);
    G.addEdge(3, 7);
    G.addEdge(3, 8);
    G.addEdge(4, 5);
    G.addEdge(5, 6);
    G.addEdge(5, 9);
    G.addEdge(6, 8);
    G.addEdge(7, 8);
    G.addEdge(9, 9);

    KronReduction kr(G, {7, 8, 9});
    kr.run();

    EXPECT_EQ(kr.getFillIn(), 6) << "Fill-in is not correct, expected 6, got " << kr.getFillIn();
    EXPECT_DOUBLE_EQ(kr.getEdgeRatio(), 13.0 / 15.0)
        << "Edge ratio is not correct, expected 13/15, got " << kr.getEdgeRatio();
    EXPECT_EQ(kr.getEdgeDifference(), -2)
        << "Edge difference is not correct, expected -2, got " << kr.getEdgeDifference();
}

TEST_F(KronReductionGTest, testInvalidInput) {
    Graph G(1, true, true, false);
    EXPECT_THROW(KronReduction kr(G, {0}), std::runtime_error);
    G = Graph(4, true, false, false);
    EXPECT_THROW(KronReduction kr(G, {0, 1, 2, 3}), std::runtime_error);
    EXPECT_THROW(KronReduction kr(G, {0, 0}), std::runtime_error);
    EXPECT_THROW(KronReduction kr(G, {}), std::runtime_error);
    EXPECT_THROW(KronReduction kr(G, {4}), std::runtime_error);
}

TEST_F(KronReductionGTest, testGraphWithIsolatedComponents) {
    Aux::Random::setSeed(42, false);
    ClusteredRandomGraphGenerator generator(100, 4, 0.3, 0.0);
    Graph G = generator.generate();
    ConnectedComponents cc(G);
    cc.run();
    validateKronReduction(G, cc.getComponents()[0]);
}

count KronReductionGTest::numberNodesToEliminate(const Graph &G, double fraction) const {
    return std::max(static_cast<count>(1), static_cast<count>(G.numberOfNodes() * fraction));
}

void KronReductionGTest::validateKronReduction(const Graph &G,
                                               const std::vector<node> &nodesToEliminate) const {
    KronReduction kr(G, nodesToEliminate);
    kr.run();
    const Graph &computedGred = kr.getReducedGraph();
    const GraphLaplacian &reducedLaplacian = kr.getReducedGraphLaplacian();
    const GraphLaplacian &originalLaplacian = kr.getOriginalGraphLaplacian();

    Graph expectedGred = GraphTools::toWeighted(G);
    reduceNodebyNode(expectedGred, nodesToEliminate);

    std::vector<bool> eliminateNodes(G.upperNodeIdBound(), false);
    for (node u : nodesToEliminate) {
        eliminateNodes[u] = true;
    }
    const count numberRemainingNodes = G.numberOfNodes() - nodesToEliminate.size();

    Eigen::MatrixXd expectedLaplacian = createLaplacian(G);
    Eigen::MatrixXd reducedExpectedLaplacian = createLaplacian(expectedGred);

    {
        SCOPED_TRACE("computed reduced Graph vs. expected reduced Graph");
        EXPECT_NO_FATAL_FAILURE(validateReducedGraphNodes(expectedGred, computedGred));
        EXPECT_NO_FATAL_FAILURE(validateReducedGraphEdges(expectedGred, computedGred));
        EXPECT_NO_FATAL_FAILURE(validateExistingPath(G, computedGred, eliminateNodes));
    }

    {
        SCOPED_TRACE("computed Laplacian vs. expected Laplacian");
        EXPECT_NO_FATAL_FAILURE(validateLaplacianMatches(originalLaplacian, createLaplacian(G), G));
        EXPECT_NO_FATAL_FAILURE(
            validateLaplacianMatches(reducedLaplacian, reducedExpectedLaplacian, expectedGred));
        EXPECT_NO_FATAL_FAILURE(
            validateNodeRowMappingOrig(originalLaplacian, G, numberRemainingNodes, eliminateNodes));
        EXPECT_NO_FATAL_FAILURE(
            validateNodeRowMappingGred(reducedLaplacian, expectedGred, eliminateNodes));
    }

    {
        SCOPED_TRACE("Laplacian invariants");
        EXPECT_NO_FATAL_FAILURE(validateSymmetricLaplacian(originalLaplacian));
        EXPECT_NO_FATAL_FAILURE(validateSymmetricLaplacian(reducedLaplacian));
        EXPECT_NO_FATAL_FAILURE(validateRowSum(originalLaplacian, G));
        EXPECT_NO_FATAL_FAILURE(validateRowSum(reducedLaplacian, computedGred));
    }

    {
        SCOPED_TRACE("Effective resistances");
        // EXPECT_NO_FATAL_FAILURE(validateSamePotentials(reducedLaplacian, originalLaplacian,
        //                                                computedGred.numberOfSelfLoops() > 0));
        EXPECT_NO_FATAL_FAILURE(validateEffectiveResistancesPreserved(
            originalLaplacian, reducedLaplacian, G, computedGred));
    }
}

void KronReductionGTest::reduceNodebyNode(Graph &G,
                                          const std::vector<node> &nodesToEliminate) const {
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

Eigen::MatrixXd KronReductionGTest::createLaplacian(const Graph &G) const {
    const count N = G.upperNodeIdBound();
    Eigen::MatrixXd L = Eigen::MatrixXd::Zero(N, N);
    G.forEdges([&](node u, node v, edgeweight w) {
        if (u != v) {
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

void KronReductionGTest::validateReducedGraphNodes(const Graph &expected,
                                                   const Graph &computed) const {
    EXPECT_EQ(expected.numberOfNodes(), computed.numberOfNodes());

    expected.forNodes([&](node u) {
        EXPECT_TRUE(computed.hasNode(u)) << "Node " << u << " is missing in the reduced graph";
    });
}

void KronReductionGTest::validateReducedGraphEdges(const Graph &expected,
                                                   const Graph &computed) const {
    EXPECT_EQ(expected.numberOfEdges(), computed.numberOfEdges());

    expected.forEdges([&](node u, node v, edgeweight ew) {
        EXPECT_TRUE(computed.hasEdge(u, v)) << "Edge (" << u << ", " << v << ") is missing";
        EXPECT_NEAR(computed.weight(u, v), ew, tol)
            << "Incorrect weight for edge (" << u << ", " << v << ")";
    });
}

void KronReductionGTest::validateExistingPath(const Graph &G, const Graph &Gred,
                                              const std::vector<bool> &eliminateNodes) const {
    std::vector<bool> visited(G.upperNodeIdBound(), false);
    Gred.forEdges([&](node u, node v) {
        std::fill(visited.begin(), visited.end(), false);
        std::queue<node> q;
        q.push(u);
        visited[u] = true;

        while (!q.empty() && !visited[v]) {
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
        EXPECT_TRUE(visited[v]) << "No path exists between nodes " << u << " and " << v
                                << " in the original graph.";
    });
}

void KronReductionGTest::validateLaplacianMatches(const GraphLaplacian &computed,
                                                  const Eigen::MatrixXd &expected,
                                                  const Graph &G) const {
    const Eigen::MatrixXd Q(computed.Q);
    G.forNodes([&](node u) {
        G.forNodes([&](node v) {
            EXPECT_NEAR(Q(computed.nodeToRow[u], computed.nodeToRow[v]), expected(u, v), tol)
                << "Laplace entry (" << u << ", " << v << ")";
        });
    });
}

void KronReductionGTest::validateNodeRowMappingOrig(const GraphLaplacian &L, const Graph &G,
                                                    count numberRemainingNodes,
                                                    const std::vector<bool> &eliminateNodes) const {
    index idx_remaining_nodes = 0;
    index idx_eliminated_nodes = numberRemainingNodes;
    G.forNodes([&](node u) {
        if (eliminateNodes[u]) {
            EXPECT_EQ(L.nodeToRow[u], idx_eliminated_nodes);
            EXPECT_EQ(L.rowToNode[idx_eliminated_nodes], u);
            idx_eliminated_nodes++;
        } else {
            EXPECT_EQ(L.nodeToRow[u], idx_remaining_nodes);
            EXPECT_EQ(L.rowToNode[idx_remaining_nodes], u);
            idx_remaining_nodes++;
        }
    });
}

void KronReductionGTest::validateNodeRowMappingGred(const GraphLaplacian &L, const Graph &Gred,
                                                    const std::vector<bool> &eliminateNodes) const {
    count eliminationCounter = 0;
    Gred.forNodes([&](node u) {
        if (L.nodeToRow[u] != u - eliminationCounter) {
            EXPECT_TRUE(u > L.nodeToRow[u]);
            for (int i = L.nodeToRow[u] + eliminationCounter; i < u; ++i) {
                EXPECT_TRUE(eliminateNodes[i]);
                eliminationCounter++;
            }
        }
        EXPECT_TRUE(u == L.rowToNode[L.nodeToRow[u]])
            << "Row to  mapping is incorrect for node " << u;
    });
}

void KronReductionGTest::validateSymmetricLaplacian(const GraphLaplacian &L) const {
    EXPECT_EQ(L.Q.rows(), L.Q.cols());
    const SpMat X = L.Q - SpMat(L.Q.transpose());

    double maxDiff = 0.0;
    for (Eigen::Index k = 0; k < X.outerSize(); ++k) {
        for (SpMat::InnerIterator it(X, k); it; ++it) {
            maxDiff = std::max(maxDiff, std::abs(it.value()));
        }
    }
    EXPECT_LE(maxDiff, tol) << "Laplacian is not symmetric. Max difference: " << maxDiff;
}

void KronReductionGTest::validateRowSum(const GraphLaplacian &L, const Graph &G) const {
    const Eigen::VectorXd x = L.Q * Eigen::VectorXd::Ones(L.Q.rows());
    for (Eigen::Index k = 0; k < x.size(); ++k) {
        if (G.hasEdge(L.rowToNode[k], L.rowToNode[k])) {
            EXPECT_GT(x(k), 0.0) << "Row sum must be positive, because of a self-loop for row " << k
                                 << ". Row sum: " << x(k);
        } else {
            EXPECT_NEAR(x(k), 0.0, tol)
                << "Row sum is not zero for row " << k << ". Row sum: " << x(k);
        }
    }
}

void KronReductionGTest::validateEffectiveResistancesPreserved(const GraphLaplacian &Q,
                                                               const GraphLaplacian &Qred,
                                                               const Graph &originalGraph,
                                                               const Graph &reducedGraph) const {
    Eigen::MatrixXd pseudoInverseQ = calculatePseudoInverse(Q.Q, originalGraph);
    Eigen::MatrixXd pseudoInverseQred = calculatePseudoInverse(Qred.Q, reducedGraph);
    ConnectedComponents cc(originalGraph);
    cc.run();

    auto resistance = [](const Eigen::MatrixXd &pseudoInverse, index u, index v) {
        return pseudoInverse(u, u) + pseudoInverse(v, v) - 2 * pseudoInverse(u, v);
    };

    reducedGraph.forNodePairs([&](node u, node v) {
        if (cc.componentOfNode(u) != cc.componentOfNode(v)) {
            return;
        }

        double effectiveResistanceQ = resistance(pseudoInverseQ, Q.nodeToRow[u], Q.nodeToRow[v]);
        double effectiveResistanceQred =
            resistance(pseudoInverseQred, Qred.nodeToRow[u], Qred.nodeToRow[v]);

        EXPECT_NEAR(effectiveResistanceQ, effectiveResistanceQred, tol * effectiveResistanceQ)
            << "Effective resistance does not match for nodes " << u << " and " << v
            << ". Effective resistance in original graph: " << effectiveResistanceQ
            << ", effective resistance in reduced graph: " << effectiveResistanceQred;
    });
}

Eigen::MatrixXd KronReductionGTest::calculatePseudoInverse(const SpMat &Q, const Graph &G) const {
    Eigen::FullPivLU<Eigen::MatrixXd> lu(Q);
    lu.setThreshold(tol);
    if (lu.isInvertible()) {
        return lu.inverse();
    } else {
        ConnectedComponents cc(G);
        cc.run();
        count numComponents = cc.numberOfComponents();
        if (numComponents == 1) {
            Eigen::MatrixXd ones = Eigen::MatrixXd::Ones(Q.rows(), Q.cols());
            return (Eigen::MatrixXd(Q) + (1.0 / Q.rows()) * ones).inverse()
                   - (1.0 / Q.rows()) * ones;
        } else {
            return calculatePseudoInverseEigenValueDecomposition(Q);
        }
    }
}

Eigen::MatrixXd
KronReductionGTest::calculatePseudoInverseEigenValueDecomposition(const SpMat &Q) const {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigenSolver((Eigen::MatrixXd(Q)));
    Eigen::VectorXd eigenvalues = eigenSolver.eigenvalues();
    Eigen::MatrixXd eigenvectors = eigenSolver.eigenvectors();

    const double cutoff = tol * eigenvalues.cwiseAbs().maxCoeff();
    Eigen::VectorXd filteredEigenValues =
        eigenvalues.unaryExpr([&](double val) { return std::abs(val) > cutoff ? 1.0 / val : 0.0; });

    return eigenvectors * filteredEigenValues.asDiagonal() * eigenvectors.transpose();
}
} // namespace NetworKit

/*
void KronReductionGTest::validateSamePotentials(const GraphLaplacian &Qred, const GraphLaplacian &Q,
                                                bool hasSelfLoops) const {
    size_t y = hasSelfLoops ? 0 : 1; // If there are no self-loops, we need to remove one row and
                                     // column from the Laplacian to make it singular and solvable

    Eigen::VectorXd b = Eigen::VectorXd::Zero(Q.Q.rows() - y);
    Eigen::VectorXd b_red = Eigen::VectorXd::Zero(Qred.Q.rows() - y);

    for (count i = 0; i < Qred.Q.rows() - y; ++i) {
        b(i) = Aux::Random::real(-1.0, 1.0);
        b_red(i) = b(i);
    }

    Solver solver;
    solver.compute(Q.Q.bottomRightCorner(Q.Q.rows() - y, Q.Q.cols() - y));
    Eigen::VectorXd x = solver.solve(b);

    solver.compute(Qred.Q.bottomRightCorner(Qred.Q.rows() - y, Qred.Q.cols() - y));
    Eigen::VectorXd x_red = solver.solve(b_red);

    for (count i = 0; i < Qred.Q.rows() - y; ++i) {
        EXPECT_NEAR(x(i), x_red(i), tol)
            << "Potentials do not match for node " << Q.rowToNode[i + 1] << ". x: " << x(i)
            << ", x_red: " << x_red(i);
    }
}
*/
