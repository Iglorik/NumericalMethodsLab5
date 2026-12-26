#include "io.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <stdexcept>

void InterpolationPointsToFile(
    const std::filesystem::path& path,
    const std::vector<std::pair<double, double>>& points,
    std::string_view columns
) {
    std::ofstream fout(path);
    if (!fout) {
        throw std::runtime_error("Cannot open " + path.string());
    }

    fout << columns << "\n";
    fout << std::setprecision(17);

    for (const auto& point : points) {
        fout << point.first << " " << point.second << "\n";
    }

    fout.close();
    if (!fout) {
        throw std::runtime_error("Cannot write " + path.string());
    }
}

void LeastSquaresResultsToFile(
    const std::filesystem::path& path,
    const std::vector<approximation::LeastSquaresResult>& results
) {
    std::ofstream fout(path);
    if (!fout) {
        throw std::runtime_error("Cannot open " + path.string());
    }

    Eigen::Index coefficient_count = 0;
    for (const auto& result : results) {
        coefficient_count = std::max(coefficient_count, result.coefficients.size());
    }

    fout << std::setprecision(17);
    fout << "degree rmse max_abs_error";
    for (Eigen::Index k = 0; k < coefficient_count; ++k) {
        fout << " c" << k;
    }
    fout << "\n";

    for (const auto& result : results) {
        const Eigen::Index count = result.coefficients.size();
        fout << count - 1 << " " << result.rmse << " " << result.max_abs_error;
        for (Eigen::Index k = 0; k < count; ++k) {
            fout << " " << result.coefficients(k);
        }
        for (Eigen::Index k = count; k < coefficient_count; ++k) {
            fout << " 0";
        }
        fout << "\n";
    }

    fout.close();
    if (!fout) {
        throw std::runtime_error("Cannot write " + path.string());
    }
}

void LeastSquaresErrorsToFile(
    const std::filesystem::path& path,
    const std::vector<approximation::LeastSquaresResult>& results,
    Eigen::Index best_degree
) {
    std::ofstream fout(path);
    if (!fout) {
        throw std::runtime_error("Cannot open " + path.string());
    }

    fout << "degree sum_squared_error is_best\n";
    fout << std::setprecision(17);
    for (const auto& result : results) {
        Eigen::Index degree = result.coefficients.size() - 1;
        fout << degree << " " << result.sum_squared_error
             << " " << (degree == best_degree) << "\n";
    }

    fout.close();
    if (!fout) {
        throw std::runtime_error("Cannot write " + path.string());
    }
}

