#include <iostream>

#include "approximation.hpp"
#include "direct_solver.hpp"
#include "interpolation.hpp"
#include "io.hpp"


#include <algorithm>
#include <cmath>
#include <string>
#include <vector>


int main() {

    Eigen::VectorXd nodes(6);
    nodes << -0.3, -0.06, 0.18,
             0.42, 0.66, 0.9;

    Eigen::VectorXd values(6);
    values << 9.5877, 2.3573, 0.96132,
              0.23783, -0.57656, -6.6876;

//Rational interpolation
    int numerator_degree_0 = 0;
    int numerator_degree_1 = 1;
    int numerator_degree_2 = 2;

    std::vector<std::pair<double, double>> table_0
        = interpolation::RationalInterpolationInLine(
            nodes, values, numerator_degree_0
    );

    std::vector<std::pair<double, double>> table_1
        = interpolation::RationalInterpolationInLine(
            nodes, values, numerator_degree_1
    );

    std::vector<std::pair<double, double>> table_2
        = interpolation::RationalInterpolationInLine(
            nodes, values, numerator_degree_2
    );

    const std::filesystem::path data_dir = LAB5_DATA_DIR;
    std::filesystem::create_directories(data_dir);

    std::vector<std::pair<double, double>> node_table(nodes.size());
    for (int i = 0; i < static_cast<int>(nodes.size()); ++i) {
        node_table[i] = {nodes(i), values(i)};
    }
    
    InterpolationPointsToFile(data_dir / "rational_nodes.txt", node_table);

    InterpolationPointsToFile(data_dir / "rational_0_values.txt", table_0);
    InterpolationPointsToFile(data_dir / "rational_1_values.txt", table_1);
    InterpolationPointsToFile(data_dir / "rational_2_values.txt", table_2);

    std::vector<std::pair<double, double>> gauss_poles;
    std::vector<std::pair<double, double>> lu_poles;
    for (int degree : {numerator_degree_0, numerator_degree_1, numerator_degree_2}) {
        direct_solver::SolveResult gauss_result = interpolation::SolveRationalCoefficients(
            nodes, values, degree, direct_solver::Method::GaussianElimination
        );
        direct_solver::SolveResult lu_result = interpolation::SolveRationalCoefficients(
            nodes, values, degree, direct_solver::Method::LU
        );
        for (double x : interpolation::FindRealDenominatorZeros(
                 gauss_result.solution, degree, nodes.minCoeff(), nodes.maxCoeff())) {
            gauss_poles.emplace_back(degree, x);
        }
        for (double x : interpolation::FindRealDenominatorZeros(
                 lu_result.solution, degree, nodes.minCoeff(), nodes.maxCoeff())) {
            lu_poles.emplace_back(degree, x);
        }
        const Eigen::IOFormat matrix_format(10);
        std::cout << "Rational interpolation LU, numerator degree " << degree << "\n"
                  << "L\n" << lu_result.L.format(matrix_format) << "\n"
                  << "U\n" << lu_result.U.format(matrix_format) << "\n\n";

        std::vector<std::pair<double, double>> table_lu
            = interpolation::RationalInterpolationInLine(
                nodes, values, degree, direct_solver::Method::LU
        );
        std::string filename = "rational_lu_" + std::to_string(degree) + "_values.txt";
        InterpolationPointsToFile(data_dir / filename, table_lu);
    }
    InterpolationPointsToFile(data_dir / "rational_poles.txt", gauss_poles, "degree x");
    InterpolationPointsToFile(data_dir / "rational_lu_poles.txt", lu_poles, "degree x");

//Least squares
    constexpr int kNodeCount = 20;
    constexpr int kMaxDegree = 12;
    double a = 0.0;
    double b = 1.5;
    double pi = std::acos(-1.0);
    auto lab1_function = [pi](double x) {
        return x * x * std::cos(pi * x);
    };

    Eigen::VectorXd approximation_nodes = Eigen::VectorXd::LinSpaced(kNodeCount, a, b);
    Eigen::VectorXd approximation_values(kNodeCount);
    std::vector<std::pair<double, double>> approximation_table(kNodeCount);
    for (int i = 0; i < kNodeCount; ++i) {
        double x = approximation_nodes(i);
        approximation_values(i) = lab1_function(x);
        approximation_table[i] = {x, approximation_values(i)};
    }
    InterpolationPointsToFile(data_dir / "least_squares_nodes.txt", approximation_table);

    constexpr int kPlotPointCount = 1000;
    Eigen::VectorXd plot_nodes = Eigen::VectorXd::LinSpaced(kPlotPointCount, a, b);
    std::vector<std::pair<double, double>> function_table(kPlotPointCount);
    for (int i = 0; i < kPlotPointCount; ++i) {
        double x = plot_nodes(i);
        function_table[i] = {x, lab1_function(x)};
    }
    InterpolationPointsToFile(data_dir / "least_squares_function.txt", function_table);

    std::vector<approximation::LeastSquaresResult> approximations;
    for (int degree = 1; degree <= kMaxDegree; ++degree) {
        approximations.push_back(approximation::FitPolynomialLeastSquares(
            approximation_nodes, approximation_values, degree
        ));

        const Eigen::VectorXd& coefficients = approximations.back().coefficients;
        std::vector<std::pair<double, double>> table(kPlotPointCount);
        for (int i = 0; i < kPlotPointCount; ++i) {
            double x = plot_nodes(i);
            double y = coefficients(degree);
            for (int k = degree - 1; k >= 0; --k) {
                y = y * x + coefficients(k);
            }
            table[i] = {x, y};
        }
        std::string filename = "least_squares_" + std::to_string(degree) + "_values.txt";
        InterpolationPointsToFile(data_dir / filename, table);
    }
    LeastSquaresResultsToFile(data_dir / "least_squares.txt", approximations);
    auto best = std::min_element(approximations.begin(), approximations.end(),
        [](const auto& first, const auto& second) {
            return first.sum_squared_error < second.sum_squared_error;
        }
    );
    Eigen::Index best_degree = best->coefficients.size() - 1;
    LeastSquaresErrorsToFile(data_dir / "least_squares_errors.txt", approximations, best_degree);
    std::cout << "Best polynomial degree: " << best_degree << "\n"
              << "Sum of squared errors: " << best->sum_squared_error << "\n";

    return 0;
}





