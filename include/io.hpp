#pragma once

#include "approximation.hpp"

#include <filesystem>
#include <string_view>
#include <utility>
#include <vector>

void InterpolationPointsToFile(
    const std::filesystem::path& path,
    const std::vector<std::pair<double, double>>& points,
    std::string_view columns = "x y"
);

void LeastSquaresResultsToFile(
    const std::filesystem::path& path,
    const std::vector<approximation::LeastSquaresResult>& results
);

void LeastSquaresErrorsToFile(
    const std::filesystem::path& path,
    const std::vector<approximation::LeastSquaresResult>& results,
    Eigen::Index best_degree
);

