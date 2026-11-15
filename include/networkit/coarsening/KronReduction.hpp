#ifndef NETWORKIT_COARSENING_KRON_REDUCTION_HPP_
#define NETWORKIT_COARSENING_KRON_REDUCTION_HPP_

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/Graph.hpp>
#include <networkit/auxiliary/Timer.hpp>
    #include <Eigen/SparseCholesky>
#include <vector>


namespace NetworKit {
using SpMat = Eigen::SparseMatrix<double>;
using Solver = Eigen::SimplicialLDLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>>;

struct GraphLaplacian {
    SpMat Q;
    std::vector<index> nodeToRow;
    std::vector<node> rowToNode;

    GraphLaplacian() = default;

    GraphLaplacian(const Graph &G) : Q(G.numberOfNodes(), G.numberOfNodes()) {
        nodeToRow.resize(G.upperNodeIdBound(), none);
        rowToNode.resize(G.numberOfNodes(), none);
    }
};

struct MemoryUsage {
    std::size_t Q_bytes = 0;
    std::size_t Qreduced_bytes = 0;
    std::size_t L_bytes = 0;
    std::size_t D_bytes = 0;
    std::size_t permutation_bytes = 0;
    std::size_t X_bytes = 0;
    std::size_t Q_abX_bytes = 0;
    std::size_t node_to_row_bytes = 0;
    std::size_t g_row_to_node_bytes = 0;
    std::size_t gred_row_to_node_bytes = 0;
    std::size_t eliminationTree_bytes = 0;
};

class KronReduction final : public Algorithm {


public:

    KronReduction(const Graph &G, std::vector<node> nodesToEliminate);

    void run() override;

    count getFillIn() const;

    double getEdgeRatio() const;

    int64_t getEdgeDifference() const;

    double getWholeRunTime() const;

    double getGraphToLaplacianTime() const;

    double getCalculateReducedLaplacianTime() const;

    double getMatrixToGraphTime() const;

    const GraphLaplacian &getReducedGraphLaplacian() const;

    const GraphLaplacian &getOriginalGraphLaplacian() const;

    const Graph &getReducedGraph() const;

    const MemoryUsage& getMemoryUsage() const;
    std::size_t getPeakMemoryUsage() const;
    double getMemoryRatio() const;
    double getMemoryRatioQ_Qreduced() const;


private:
    void validateInput();
    void graphToLaplacian();
    void nodeToRowMapping();
    void setMemberEliminateNodes();
    void setTripletList(std::vector<Eigen::Triplet<double>>& tripletList);
    void storeDiagonal(std::vector<Eigen::Triplet<double>>& tripletList, node u);
    void storeOffDiagonal(std::vector<Eigen::Triplet<double>>& tripletList, node u);
    void calculateReducedLaplacian();
    void setNodeRowMapping();
    void storeMemoryUsage(const SpMat& Q_abX, const SpMat& X, const Solver& solver);
    void matrixToGraph();
    void eliminateNodesFromGraph();
    void addEdgeToReducedGraph();
    bool approxZero(SpMat &L, index row);

    static std::size_t sparseBytes(const SpMat& mat);

    const Graph *originalGraph;
    Graph reducedGraph;
    GraphLaplacian originalGraphLaplacian;
    GraphLaplacian reducedGraphLaplacian;

    std::vector<node> nodesToEliminate;
    std::vector<bool> eliminateNodes;
    count numberRemainingNodes;

    Aux::Timer graphToLaplacianTimer;
    Aux::Timer calculateReducedLaplacianTimer;
    Aux::Timer matrixToGraphTimer;
    MemoryUsage memoryUsage;
};
}
#endif