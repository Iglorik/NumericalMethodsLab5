#pragma once

#include "direct_solver.hpp"

#include <Eigen/Core>
#include <utility>
#include <vector>

namespace interpolation
{

std::vector<double> FindRealDenominatorZeros(
    const Eigen::VectorXd& coefficients,
    int numerator_degree,
    double a,
    double b
);

direct_solver::SolveResult SolveRationalCoefficients(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    int numerator_degree,
    direct_solver::Method method
);

std::vector<std::pair<double, double>> RationalInterpolationInLine(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    int numerator_degree,
    direct_solver::Method method = direct_solver::Method::GaussianElimination
);

};
