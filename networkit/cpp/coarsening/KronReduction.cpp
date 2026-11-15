#include <stdexcept>
#include <vector>
#include <Eigen/SparseCholesky>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/coarsening/KronReduction.hpp>

namespace NetworKit {
KronReduction::KronReduction(const Graph &G, std::vector<node> nodesToEliminate)
    : Algorithm(), originalGraph(&G), originalGraphLaplacian(G),
      nodesToEliminate(std::move(nodesToEliminate)),
      numberRemainingNodes(G.numberOfNodes() - this->nodesToEliminate.size()) {
    validateInput();
    eliminateNodes.resize(originalGraph->upperNodeIdBound(), false);
}

void KronReduction::validateInput() {
    if (originalGraph->isDirected())
        throw std::runtime_error("KronReduction: Only defined for undirected graphs.");
    if (originalGraph->numberOfNodes() <= nodesToEliminate.size())
        throw std::runtime_error("KronReduction: number of nodes to eliminate must be smaller than "
                                 "the number of nodes in the graph.");
    if (nodesToEliminate.size() == 0)
        throw std::runtime_error(
            "KronReduction: number of nodes to eliminate must be greater than zero.");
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
    setMemberEliminateNodes();

    index rowRemaining = 0;
    index rowEliminated = numberRemainingNodes;

    originalGraph->forNodes([&](node v) {
        index &row = eliminateNodes[v] ? rowEliminated : rowRemaining;
        originalGraphLaplacian.nodeToRow[v] = row;
        originalGraphLaplacian.rowToNode[row] = v;
        row++;
    });
}

void KronReduction::setMemberEliminateNodes() {
    for (node v : this->nodesToEliminate) {
        if (!originalGraph->hasNode(v)) {
            throw std::runtime_error("KronReduction: node does not exist.");
        }
        if (eliminateNodes[v]) {
            throw std::runtime_error("KronReduction: duplicate node.");
        }
        eliminateNodes[v] = true;
    }
}

void KronReduction::setTripletList(std::vector<Eigen::Triplet<double>> &tripletList) {
    tripletList.reserve(originalGraph->numberOfNodes() + 2 * originalGraph->numberOfEdges());

    originalGraph->forNodes([&](node u) {
        storeDiagonal(tripletList, u);
        storeOffDiagonal(tripletList, u);
    });
}

void KronReduction::storeDiagonal(std::vector<Eigen::Triplet<double>> &tripletList, node u) {
    tripletList.emplace_back(originalGraphLaplacian.nodeToRow[u],
                             originalGraphLaplacian.nodeToRow[u], originalGraph->weightedDegree(u));
}

void KronReduction::storeOffDiagonal(std::vector<Eigen::Triplet<double>> &tripletList, node u) {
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

    Solver solver;
    solver.compute(Q_bb);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("KronReduction: Q_bb is singular");
    }

    SpMat X = solver.solve(Q_ba);
    SpMat Q_abX = Q_ba.transpose() * X;
    reducedGraphLaplacian.Q = Q_aa - Q_abX;

    setNodeRowMapping();

    calculateReducedLaplacianTimer.stop();

    storeMemoryUsage(Q_abX, X, solver);
}

void KronReduction::setNodeRowMapping() {
    reducedGraphLaplacian.rowToNode.assign(originalGraphLaplacian.rowToNode.begin(),
                                           originalGraphLaplacian.rowToNode.begin()
                                               + numberRemainingNodes);
    reducedGraphLaplacian.nodeToRow = originalGraphLaplacian.nodeToRow;
    for (node v : nodesToEliminate) {
        reducedGraphLaplacian.nodeToRow[v] = none;
    }
}

void KronReduction::storeMemoryUsage(const SpMat &Q_abX, const SpMat &X, const Solver &solver) {
    memoryUsage.Q_bytes = sparseBytes(originalGraphLaplacian.Q);
    memoryUsage.Qreduced_bytes = sparseBytes(reducedGraphLaplacian.Q);
    memoryUsage.X_bytes = sparseBytes(X);
    memoryUsage.Q_abX_bytes = sparseBytes(Q_abX);
    memoryUsage.L_bytes = sparseBytes(solver.matrixL().nestedExpression());
    memoryUsage.D_bytes = nodesToEliminate.size() * sizeof(SpMat::Scalar);
    memoryUsage.permutation_bytes = (solver.permutationP().size() + solver.permutationPinv().size())
                                    * sizeof(SpMat::StorageIndex);
    memoryUsage.eliminationTree_bytes = 2 * solver.cols() * sizeof(SpMat::StorageIndex);
    memoryUsage.node_to_row_bytes = originalGraphLaplacian.nodeToRow.capacity() * sizeof(index);
    memoryUsage.g_row_to_node_bytes = originalGraphLaplacian.rowToNode.capacity() * sizeof(node);
    memoryUsage.gred_row_to_node_bytes = reducedGraphLaplacian.rowToNode.capacity() * sizeof(node);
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
    for (Eigen::Index k = 0; k < reducedGraphLaplacian.Q.outerSize(); ++k) {
        for (SpMat::InnerIterator it(reducedGraphLaplacian.Q, k); it; ++it) {
            Eigen::Index i = it.row();
            Eigen::Index j = it.col();
            if (i == j && !approxZero(reducedGraphLaplacian.Q, i)) {
                reducedGraph.addEdge(reducedGraphLaplacian.rowToNode[i],
                                     reducedGraphLaplacian.rowToNode[i], reducedGraphLaplacian.Q.row(i).sum(), false);
            }
            if (i > j) {
                reducedGraph.addEdge(reducedGraphLaplacian.rowToNode[i],
                                     reducedGraphLaplacian.rowToNode[j], -it.value(), false);
            }
        }
    }
}

bool KronReduction::approxZero(SpMat &L, index row) {
    return std::abs(L.row(row).sum()) < 1e-12;
}

count KronReduction::getFillIn() const {
    assureFinished();
    count originalEdges = 0;
    originalGraph->forEdges([&](node u, node v) {
        if (u != v && !eliminateNodes[u] && !eliminateNodes[v]) {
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

double KronReduction::getWholeRunTime() const {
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
    return memoryUsage.Q_bytes + memoryUsage.L_bytes + memoryUsage.D_bytes
           + memoryUsage.permutation_bytes + memoryUsage.X_bytes + memoryUsage.Q_abX_bytes
           + memoryUsage.eliminationTree_bytes;
}

double KronReduction::getMemoryRatio() const {
    assureFinished();
    return static_cast<double>(getPeakMemoryUsage()) / memoryUsage.Q_bytes;
}

double KronReduction::getMemoryRatioQ_Qreduced() const {
    assureFinished();
    return static_cast<double>(memoryUsage.Qreduced_bytes) / memoryUsage.Q_bytes;
}

} // namespace NetworKit
