#include "interpolation.hpp"


#include "direct_solver.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <stdexcept>

direct_solver::SolveResult interpolation::SolveRationalCoefficients(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    int numerator_degree,
    direct_solver::Method method
) {

    int N = static_cast<int>(nodes.size());
    if (nodes.size() != values.size() || nodes.size() == 0) {
        throw std::invalid_argument("Invalid interpolation data");
    }

    if (numerator_degree < 0 || numerator_degree >= N) {
        throw std::invalid_argument("Invalid numerator degree");
    }

    Eigen::VectorXd b(N);
    Eigen::MatrixXd A(N, N);

    for (int i = 0; i < N; ++i) {
        b(i) = values(i);
        for (int j = 0; j < N; ++j) {
            if (j <= numerator_degree) {
                A(i, j) = std::pow(nodes(i), j);
            } else {
                A(i, j) = -values(i) * std::pow(nodes(i), j - numerator_degree);
            }
        }
    }

    return direct_solver::Solve(A, b, method);
}

std::vector<double> interpolation::FindRealDenominatorZeros(
    const Eigen::VectorXd& coefficients,
    int numerator_degree,
    double a,
    double b
) {
    if (numerator_degree < 0 || numerator_degree >= coefficients.size()) {
        throw std::invalid_argument("Invalid numerator degree");
    }
    Eigen::Index degree = coefficients.size() - numerator_degree - 1;
    while (degree > 0 && coefficients(numerator_degree + degree) == 0.0) {
        --degree;
    }
    if (degree == 0) {
        return {};
    }

    Eigen::MatrixXd companion = Eigen::MatrixXd::Zero(degree, degree);
    double leading = coefficients(numerator_degree + degree);
    companion(0, degree - 1) = -1.0 / leading;
    for (Eigen::Index i = 1; i < degree; ++i) {
        companion(i, i - 1) = 1.0;
        companion(i, degree - 1) = -coefficients(numerator_degree + i) / leading;
    }

    Eigen::EigenSolver<Eigen::MatrixXd> solver(companion, false);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("Cannot compute rational denominator roots");
    }

    std::vector<double> zeros;
    for (const auto& root : solver.eigenvalues()) {
        if (std::abs(root.imag()) <= 1e-10 && a <= root.real() && root.real() <= b) {
            zeros.push_back(root.real());
        }
    }
    std::sort(zeros.begin(), zeros.end());
    return zeros;
}

double RationalInterpolation(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    double x,
    int numerator_degree,
    direct_solver::Method method
) {
    Eigen::VectorXd c = interpolation::SolveRationalCoefficients(
        nodes, values, numerator_degree, method
    ).solution;

    double polynomial_numerator = 0.0;
    double polynomial_denumerator = 1.0;

    for (Eigen::Index i = 0; i < c.size(); ++i) {
        if (i <= numerator_degree) {
            polynomial_numerator += c(i) * std::pow(x, i);
        } else {
            polynomial_denumerator
                += c(i) * std::pow(x, i - numerator_degree);
        }
    }

    return polynomial_numerator / polynomial_denumerator;
}

std::vector<std::pair<double, double>> interpolation::RationalInterpolationInLine(
    const Eigen::VectorXd& nodes,
    const Eigen::VectorXd& values,
    int numerator_degree,
    direct_solver::Method method
) {
    int N = static_cast<int>(nodes.size());

    if (nodes.size() != values.size() || nodes.size() < 2) {
        throw std::invalid_argument("Invalid interpolation data");
    }

    if (numerator_degree < 0 || numerator_degree >= N) {
        throw std::invalid_argument("Invalid numerator degree");
    }

    constexpr int kPoints = 100000;
    std::vector<std::pair<double, double>> table(kPoints);

    double a = nodes.minCoeff();
    double b = nodes.maxCoeff();
    double h = (b - a) / (kPoints - 1);

    for (int i = 0; i < kPoints; ++i) {
        double x = a + i * h;
        table[i].first = x;
        table[i].second = RationalInterpolation(
            nodes, values, x, numerator_degree, method
        );
    }

    return table;
}
