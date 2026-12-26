#pragma once

#include <Eigen/Dense>

namespace direct_solver {

enum class Method {
    GaussianElimination,
    LU,
    SquareRoot
};

struct SolveResult {
    Eigen::VectorXd solution;
    // For SquareRoot, U is L transposed and P is empty.
    Eigen::MatrixXd L;
    Eigen::MatrixXd U;
    Eigen::MatrixXd P;
};

using LUResult = SolveResult;

LUResult LUDecomposition(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b
);

SolveResult Solve(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    Method method = Method::GaussianElimination
);

}
