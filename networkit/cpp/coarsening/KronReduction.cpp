#include <stdexcept>
#include <networkit/coarsening/KronReduction.hpp>

namespace NetworKit {
KronReduction::KronReduction(const Graph &G, std::vector<node> nodesToEliminate)
    : Algorithm(), originalGraph(&G), originalGraphLaplacian(G),
      nodesToEliminate(std::move(nodesToEliminate)),
      numberRemainingNodes(G.numberOfNodes() - this->nodesToEliminate.size()) {

    validateInput();
    setMemberEliminateNodes();
}

void KronReduction::validateInput() const {
    if (originalGraph->isDirected())
        throw std::runtime_error("KronReduction: Only defined for undirected graphs.");
    if (originalGraph->numberOfNodes() <= nodesToEliminate.size())
        throw std::runtime_error("KronReduction: number of nodes to eliminate must be smaller than "
                                 "the number of nodes in the graph.");
    if (nodesToEliminate.size() == 0)
        throw std::runtime_error(
            "KronReduction: number of nodes to eliminate must be greater than zero.");
}

void KronReduction::setMemberEliminateNodes() {
    eliminateNodes.resize(originalGraph->upperNodeIdBound(), false);
    for (node v : nodesToEliminate) {
        if (!originalGraph->hasNode(v)) {
            throw std::runtime_error("KronReduction: node does not exist.");
        }
        if (eliminateNodes[v]) {
            throw std::runtime_error("KronReduction: duplicate node.");
        }
        eliminateNodes[v] = true;
    }
}

void KronReduction::run() {
    if (hasRun)
        throw std::runtime_error(
            "KronReduction: run() may only be called once; create a new object.");
    graphToLaplacian();
    calculateReducedLaplacian();
    matrixToGraph();
    hasRun = true;
}

void KronReduction::graphToLaplacian() {
    graphToLaplacianTimer.start();

    nodeToRowMapping();

    std::vector<Eigen::Triplet<double>> tripletList;
    setTripletList(tripletList);
    originalGraphLaplacian.Q.setFromTriplets(tripletList.begin(), tripletList.end());

    graphToLaplacianTimer.stop();
}

void KronReduction::nodeToRowMapping() {
    index rowRemaining = 0;
    index rowEliminated = numberRemainingNodes;

    // Nodes that remain in the reduced graph are mapped to the first rows of the Laplacian matrix,
    // while nodes that are eliminated are mapped to the last rows of the Laplacian matrix.
    originalGraph->forNodes([&](node v) {
        index &row = eliminateNodes[v] ? rowEliminated : rowRemaining;
        originalGraphLaplacian.nodeToRow[v] = row;
        originalGraphLaplacian.rowToNode[row] = v;
        row++;
    });
}

void KronReduction::setTripletList(std::vector<Eigen::Triplet<double>> &tripletList) const {
    tripletList.reserve(originalGraph->numberOfNodes() + 2 * originalGraph->numberOfEdges());

    originalGraph->forNodes([&](node u) {
        storeDiagonal(tripletList, u);
        storeOffDiagonal(tripletList, u);
    });
}

void KronReduction::storeDiagonal(std::vector<Eigen::Triplet<double>> &tripletList, node u) const {
    tripletList.emplace_back(originalGraphLaplacian.nodeToRow[u],
                             originalGraphLaplacian.nodeToRow[u], originalGraph->weightedDegree(u));
}

void KronReduction::storeOffDiagonal(std::vector<Eigen::Triplet<double>> &tripletList,
                                     node u) const {
    originalGraph->forNeighborsOf(u, [&](node v, edgeweight w) {
        if (u != v) {
            tripletList.emplace_back(originalGraphLaplacian.nodeToRow[u],
                                     originalGraphLaplacian.nodeToRow[v], -w);
        }
    });
}

void KronReduction::calculateReducedLaplacian() {
    calculateReducedLaplacianTimer.start();

    const auto &Q = originalGraphLaplacian.Q;
    auto Q_aa = Q.topLeftCorner(numberRemainingNodes, numberRemainingNodes);
    auto Q_ba = Q.bottomLeftCorner(nodesToEliminate.size(), numberRemainingNodes);
    auto Q_bb = Q.bottomRightCorner(nodesToEliminate.size(), nodesToEliminate.size());

    SpMat isolatedComponentShift =
        calculateIsolatedComponentShift(); // Add a shift to the diagonal of Q_bb to handle isolated
                                           // eliminated components to prevent singularity of Q_bb
    Solver solver;
    solver.compute(Q_bb + isolatedComponentShift);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("KronReduction: Q_bb is singular");
    }

    SpMat X = solver.solve(Q_ba);
    SpMat Q_abX = Q_ba.transpose() * X;
    reducedGraphLaplacian.Q = Q_aa - Q_abX;

    setNodeRowMappingQred();

    calculateReducedLaplacianTimer.stop();

    storeMemoryUsage(Q_abX, X, solver);
}

SpMat KronReduction::calculateIsolatedComponentShift() const {
    ConnectedComponents cc(*originalGraph);
    cc.run();
    SpMat isolatedComponentShift = SpMat(nodesToEliminate.size(), nodesToEliminate.size());
    std::vector<node> nodesToDelete;
    if (cc.numberOfComponents() == 1) {
        return isolatedComponentShift;
    } else {
        nodesToDelete = getNodesInDeletedComponents(cc);
    }
    for (node u : nodesToDelete) {
        index idx = gobalToLocalIndex(u);
        isolatedComponentShift.coeffRef(idx, idx) = 1;
    }
    return isolatedComponentShift;
}

std::vector<node> KronReduction::getNodesInDeletedComponents(ConnectedComponents &cc) const {
    std::vector<node> nodes;
    for (const auto &component : cc.getComponents()) {
        bool eliminateComponent = true;
        for (node u : component) {
            if (!eliminateNodes[u]) {
                eliminateComponent = false;
                break;
            }
        }
        if (eliminateComponent) {
            nodes.insert(nodes.end(), component.begin(), component.end());
        }
    }
    return nodes;
}

index KronReduction::gobalToLocalIndex(node u) const {
    assert(originalGraphLaplacian.nodeToRow[u] >= numberRemainingNodes);
    return originalGraphLaplacian.nodeToRow[u] - numberRemainingNodes;
}

void KronReduction::setNodeRowMappingQred() {
    reducedGraphLaplacian.rowToNode.assign(originalGraphLaplacian.rowToNode.begin(),
                                           originalGraphLaplacian.rowToNode.begin()
                                               + numberRemainingNodes);
    reducedGraphLaplacian.nodeToRow = originalGraphLaplacian.nodeToRow;
    for (node v : nodesToEliminate) {
        reducedGraphLaplacian.nodeToRow[v] = none;
    }
}

void KronReduction::storeMemoryUsage(const SpMat &Q_abX, const SpMat &X, const Solver &solver) {
    // memory usage of the original graph Laplacian with node-row mapping
    memoryUsage.laplacianBytes = sparseBytes(originalGraphLaplacian.Q);
    memoryUsage.nodeToRowBytes = originalGraphLaplacian.nodeToRow.capacity() * sizeof(index);
    memoryUsage.rowToNodeBytes = originalGraphLaplacian.rowToNode.capacity() * sizeof(node);

    // memory usage of the Cholesky factorization
    memoryUsage.choleskyFactorBytes = sparseBytes(solver.matrixL().nestedExpression());
    memoryUsage.choleskyDiagonalBytes = solver.vectorD().size() * sizeof(SpMat::Scalar);
    memoryUsage.permutationBytes = (solver.permutationP().size() + solver.permutationPinv().size())
                                   * sizeof(SpMat::StorageIndex);
    memoryUsage.eliminationTreeBytes = 2 * solver.cols() * sizeof(SpMat::StorageIndex);

    // memory usage of intermediate results during the Schur complement computation
    memoryUsage.solvedBlockBytes = sparseBytes(X);
    memoryUsage.schurCorrectionBytes = sparseBytes(Q_abX);

    // memory usage of the reduced graph Laplacian with node-row mapping
    memoryUsage.reducedLaplacianBytes = sparseBytes(reducedGraphLaplacian.Q);
    memoryUsage.reducedNodeToRowBytes = reducedGraphLaplacian.nodeToRow.capacity() * sizeof(index);
    memoryUsage.reducedRowToNodeBytes = reducedGraphLaplacian.rowToNode.capacity() * sizeof(node);
}

std::size_t KronReduction::sparseBytes(const SpMat &mat) {
    using idx = SpMat::StorageIndex;
    return mat.nonZeros() * (sizeof(SpMat::Scalar) + sizeof(idx))
           + (mat.outerSize() + 1) * sizeof(idx);
}

void KronReduction::matrixToGraph() {
    matrixToGraphTimer.start();

    reducedGraph = Graph(originalGraph->upperNodeIdBound(), true, false, false);
    eliminateNodesFromGraph();
    addEdgeToReducedGraph();

    matrixToGraphTimer.stop();
}

void KronReduction::eliminateNodesFromGraph() {
    for (count i = 0; i < originalGraph->upperNodeIdBound(); ++i) {
        if (!originalGraph->hasNode(i) || eliminateNodes[i]) {
            reducedGraph.removeNode(i);
        }
    }
}

void KronReduction::addEdgeToReducedGraph() {
    const Eigen::VectorXd rowSums =
        reducedGraphLaplacian.Q * Eigen::VectorXd::Ones(reducedGraphLaplacian.Q.cols());
    for (Eigen::Index k = 0; k < reducedGraphLaplacian.Q.outerSize(); ++k) {
        for (SpMat::InnerIterator it(reducedGraphLaplacian.Q, k); it; ++it) {
            Eigen::Index i = it.row();
            Eigen::Index j = it.col();
            if (i == j && rowSums(i) > selfLoopTolerance * it.value()) {
                reducedGraph.addEdge(reducedGraphLaplacian.rowToNode[i],
                                     reducedGraphLaplacian.rowToNode[i], rowSums(i), false);
            } else if (i > j) {
                reducedGraph.addEdge(reducedGraphLaplacian.rowToNode[i],
                                     reducedGraphLaplacian.rowToNode[j], -it.value(), false);
            }
        }
    }
}

count KronReduction::getFillIn() const {
    assureFinished();
    count originalEdges = 0;
    originalGraph->forEdges([&](node u, node v) {
        if (!eliminateNodes[u] && !eliminateNodes[v]) {
            originalEdges++;
        }
    });
    return reducedGraph.numberOfEdges() - originalEdges;
}

double KronReduction::getEdgeRatio() const {
    assureFinished();
    return static_cast<double>(reducedGraph.numberOfEdges()) / originalGraph->numberOfEdges();
}

int64_t KronReduction::getEdgeDifference() const {
    assureFinished();
    return static_cast<int64_t>(reducedGraph.numberOfEdges())
           - static_cast<int64_t>(originalGraph->numberOfEdges());
}

double KronReduction::getTotalRunTime() const {
    assureFinished();
    return (graphToLaplacianTimer.elapsedNanoseconds()
            + calculateReducedLaplacianTimer.elapsedNanoseconds()
            + matrixToGraphTimer.elapsedNanoseconds())
           / 1e9;
}

double KronReduction::getGraphToLaplacianTime() const {
    assureFinished();
    return graphToLaplacianTimer.elapsedNanoseconds() / 1e9;
}

double KronReduction::getCalculateReducedLaplacianTime() const {
    assureFinished();
    return calculateReducedLaplacianTimer.elapsedNanoseconds() / 1e9;
}

double KronReduction::getMatrixToGraphTime() const {
    assureFinished();
    return matrixToGraphTimer.elapsedNanoseconds() / 1e9;
}

const GraphLaplacian &KronReduction::getReducedGraphLaplacian() const {
    assureFinished();
    return reducedGraphLaplacian;
}

const GraphLaplacian &KronReduction::getOriginalGraphLaplacian() const {
    assureFinished();
    return originalGraphLaplacian;
}

const Graph &KronReduction::getReducedGraph() const {
    assureFinished();
    return reducedGraph;
}

const MemoryUsage &KronReduction::getMemoryUsage() const {
    assureFinished();
    return memoryUsage;
}

std::size_t KronReduction::getPeakMemoryUsage() const {
    assureFinished();
    return memoryUsage.laplacianBytes + memoryUsage.nodeToRowBytes + memoryUsage.rowToNodeBytes
           + memoryUsage.choleskyFactorBytes + memoryUsage.choleskyDiagonalBytes
           + memoryUsage.permutationBytes + memoryUsage.eliminationTreeBytes
           + memoryUsage.solvedBlockBytes + memoryUsage.schurCorrectionBytes
           + memoryUsage.reducedLaplacianBytes + memoryUsage.reducedNodeToRowBytes
           + memoryUsage.reducedRowToNodeBytes;
}

double KronReduction::getReducedToOriginalLaplacianMemoryRatio() const {
    assureFinished();
    return static_cast<double>(memoryUsage.reducedLaplacianBytes) / memoryUsage.laplacianBytes;
}

} // namespace NetworKit
