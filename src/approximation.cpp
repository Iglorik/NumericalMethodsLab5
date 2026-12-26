#include "approximation.hpp"

#include "direct_solver.hpp"

#include <cmath>
#include <stdexcept>

approximation::LeastSquaresResult approximation::FitPolynomialLeastSquares(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    int degree
) {
    if (nodes.size() < 2 || nodes.size() != values.size() ||
        !nodes.allFinite() || !values.allFinite()) {
        throw std::invalid_argument("Invalid least-squares data");
    }
    if (degree < 0 || degree >= nodes.size()) {
        throw std::invalid_argument("Invalid approximation degree");
    }

    double a = nodes.minCoeff();
    double b = nodes.maxCoeff();
    if (a == b) {
        throw std::invalid_argument("Least-squares nodes must span an interval");
    }

    double scale = 2.0 / (b - a);
    double shift = -1.0 - scale * a;
    Eigen::MatrixXd A(nodes.size(), degree + 1);
    for (Eigen::Index i = 0; i < nodes.size(); ++i) {
        double t = scale * nodes(i) + shift;
        A(i, 0) = 1.0;
        for (int k = 1; k <= degree; ++k) {
            A(i, k) = t * A(i, k - 1);
        }
    }

    Eigen::MatrixXd normal_matrix = A.transpose() * A;
    Eigen::VectorXd normal_rhs = A.transpose() * values;
    Eigen::VectorXd scaled_coefficients = direct_solver::Solve(
        normal_matrix, normal_rhs, direct_solver::Method::SquareRoot
    ).solution;

    // Expand the polynomial in x by substituting t = scale * x + shift.
    LeastSquaresResult result;
    result.coefficients = Eigen::VectorXd::Zero(degree + 1);
    for (int k = degree; k >= 0; --k) {
        for (int j = degree - k; j > 0; --j) {
            result.coefficients(j) = scale * result.coefficients(j - 1) +
                                     shift * result.coefficients(j);
        }
        result.coefficients(0) = scaled_coefficients(k) + shift * result.coefficients(0);
    }

    Eigen::VectorXd residual = A * scaled_coefficients - values;
    result.sum_squared_error = residual.squaredNorm();
    result.rmse = std::sqrt(result.sum_squared_error / nodes.size());
    result.max_abs_error = residual.cwiseAbs().maxCoeff();
    return result;
}
