#pragma once

#include <Eigen/Core>

namespace approximation {

struct LeastSquaresResult {
    // coefficients(k) is the coefficient of x^k.
    Eigen::VectorXd coefficients;
    double sum_squared_error;
    double rmse;
    double max_abs_error;
};

LeastSquaresResult FitPolynomialLeastSquares(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    int degree
);

}
