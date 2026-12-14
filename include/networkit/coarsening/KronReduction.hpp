#ifndef NETWORKIT_COARSENING_KRON_REDUCTION_HPP_
#define NETWORKIT_COARSENING_KRON_REDUCTION_HPP_

#include <cstdint>
#include <vector>
#include <Eigen/SparseCholesky>
#include <networkit/auxiliary/Timer.hpp>
#include <networkit/base/Algorithm.hpp>
#include <networkit/components/ConnectedComponents.hpp>
#include <networkit/graph/Graph.hpp>

namespace NetworKit {

using SpMat = Eigen::SparseMatrix<double>;
using Solver = Eigen::SimplicialLDLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>>;

/**
 * Laplacian matrix of a graph together with the mapping between node ids and
 * matrix rows.
 */
struct GraphLaplacian {
    SpMat Q;                      ///< Laplacian matrix
    std::vector<index> nodeToRow; ///< Mapping from node ids to matrix rows
    std::vector<node> rowToNode;  ///< Mapping from matrix rows to node ids

    GraphLaplacian() = default;

    explicit GraphLaplacian(const Graph &G) : Q(G.numberOfNodes(), G.numberOfNodes()) {
        nodeToRow.resize(G.upperNodeIdBound(), none);
        rowToNode.resize(G.numberOfNodes(), none);
    }
};

struct MemoryUsage {
    // memory usage of the original graph Laplacian
    std::size_t laplacianBytes = 0;
    std::size_t nodeToRowBytes = 0;
    std::size_t rowToNodeBytes = 0;

    // memory usage of the Cholesky factorization
    std::size_t choleskyFactorBytes = 0;
    std::size_t choleskyDiagonalBytes = 0;
    std::size_t permutationBytes = 0;
    std::size_t eliminationTreeBytes = 0;

    // memory usage of intermediate results during the Schur complement computation
    std::size_t solvedBlockBytes = 0;
    std::size_t schurCorrectionBytes = 0;

    // memory usage of the reduced graph Laplacian
    std::size_t reducedLaplacianBytes = 0;
    std::size_t reducedRowToNodeBytes = 0;
    std::size_t reducedNodeToRowBytes = 0;
};

/**
 * @ingroup coarsening
 * Computes the Kron reduction (Schur complement of the graph Laplacian) of an
 * undirected weighted graph (including self-loops). The reduced graph preserves all effective
 * resistances between the remaining nodes.
 */
class KronReduction final : public Algorithm {

public:
    /**
     * Creates a new KronReduction object for the given graph and the nodes to eliminate.
     *
     * @param G The input graph.
     * @param nodesToEliminate The nodes to eliminate from the graph.
     *
     * @throws std::runtime_error If the input graph is directed, if the number of nodes to
     * eliminate is greater than or equal to the number of nodes in the graph, the number of
     * nodes to eliminate is zero, a node to eliminate does not exist in the graph, or if there are
     * duplicate nodes to eliminate.
     */
    KronReduction(const Graph &G, std::vector<node> nodesToEliminate);

    /**
     * Computes the reduced graph and its Laplacian-Matrix and the Laplacian of the original Graph.
     *
     * @throws std::runtime_error  If called more than once, or if the Laplacian block
     *                             of the eliminated nodes is singular.
     */
    void run() override;

    /**
     * Returns the number of fill-in edges in the reduced graph compared to the original graph.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The number of fill-in edges.
     */
    count getFillIn() const;

    /**
     * Returns the ratio of the number of edges in the reduced graph to the number of edges in the
     * original graph.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The ratio of the number of edges.
     */
    double getEdgeRatio() const;

    /**
     * Returns the difference in the number of edges between the reduced graph and the original
     * graph.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The difference in the number of edges.
     */
    int64_t getEdgeDifference() const;

    /**
     * Returns the time taken for the entire Kron reduction process, including graph to Laplacian
     * conversion, reduced Laplacian calculation, and matrix to graph conversion.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The total time taken for the Kron reduction process in seconds.
     */
    double getTotalRunTime() const;

    /**
     * Returns the time taken for the graph to Laplacian conversion.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The time taken for the graph to Laplacian conversion in seconds.
     */
    double getGraphToLaplacianTime() const;

    /**
     * Returns the time taken for the reduced Laplacian calculation.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The time taken for the reduced Laplacian calculation in seconds.
     */
    double getCalculateReducedLaplacianTime() const;

    /**
     * Returns the time taken for the matrix to graph conversion.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The time taken for the matrix to graph conversion in seconds.
     */
    double getMatrixToGraphTime() const;

    /**
     * Returns the reduced graph Laplacian after the Kron reduction has been performed.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The reduced graph Laplacian.
     */
    const GraphLaplacian &getReducedGraphLaplacian() const;

    /**
     * Returns the original graph Laplacian.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The original graph Laplacian.
     */
    const GraphLaplacian &getOriginalGraphLaplacian() const;

    /**
     * Returns the reduced graph.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The reduced graph.
     */
    const Graph &getReducedGraph() const;

    /**
     * Returns the memory usage of the Kron reduction process, including the original graph
     * Laplacian, Cholesky factorization, intermediate results, and reduced graph Laplacian.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The memory usage of the Kron reduction process.
     */
    const MemoryUsage &getMemoryUsage() const;

    /**
     * Returns the peak memory usage of the Kron reduction process, including the original graph
     * Laplacian, Cholesky factorization, intermediate results, and reduced graph Laplacian.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return The peak memory usage of the Kron reduction process.
     */
    std::size_t getPeakMemoryUsage() const;

    /**
     * Returns the ratio of the memory usage of the reduced graph Laplacian to the memory usage of
     * the original graph Laplacian.
     *
     * @throws std::runtime_error If the algorithm has not been run yet.
     *
     * @return Memory ratio reduced graph Laplacian to original graph Laplacian.
     */
    double getReducedToOriginalLaplacianMemoryRatio() const;

private:
    void validateInput() const;
    void setMemberEliminateNodes();
    void graphToLaplacian();
    void nodeToRowMapping();
    void setTripletList(std::vector<Eigen::Triplet<double>> &tripletList) const;
    void storeDiagonal(std::vector<Eigen::Triplet<double>> &tripletList, node u) const;
    void storeOffDiagonal(std::vector<Eigen::Triplet<double>> &tripletList, node u) const;
    void calculateReducedLaplacian();
    SpMat calculateIsolatedComponentShift() const;
    std::vector<node> getNodesInDeletedComponents(ConnectedComponents &cc) const;
    index gobalToLocalIndex(node u) const;
    void setNodeRowMappingQred();
    void storeMemoryUsage(const SpMat &Q_abX, const SpMat &X, const Solver &solver);
    void matrixToGraph();
    void eliminateNodesFromGraph();
    void addEdgeToReducedGraph();

    static std::size_t sparseBytes(const SpMat &mat);

    static constexpr double selfLoopTolerance =
        1e-12; ///< Relative tolerance below which a row sum is treated as zero (no self-loop)
    const Graph *originalGraph;            ///< Pointer to the original graph.
    Graph reducedGraph;                    ///< The reduced graph after the Kron reduction.
    GraphLaplacian originalGraphLaplacian; ///< The Laplacian of the original graph.
    GraphLaplacian reducedGraphLaplacian;  ///< The Laplacian of the reduced graph.

    std::vector<node> nodesToEliminate; ///< Nodes to eliminate, as passed by the user.
    std::vector<bool> eliminateNodes;   ///< eliminateNodes[v] is true iff node v is eliminated.
    count numberRemainingNodes;         ///< Number of nodes remaining in the reduced graph.

    Aux::Timer graphToLaplacianTimer; ///< Time for converting the original graph to its Laplacian.
    Aux::Timer calculateReducedLaplacianTimer; ///< Time for computing the Schur complement.
    Aux::Timer matrixToGraphTimer; ///< Time for converting the reduced Laplacian back to a graph.
    MemoryUsage memoryUsage; ///< Memory usage of the individual data structures (see MemoryUsage).
};
} // namespace NetworKit
#endif
