#include "direct_solver.hpp"

#include <stdexcept>
#include <utility>

Eigen::VectorXd GaussianElimination(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b
) {
    int N = static_cast<int>(A.rows());
    Eigen::MatrixXd A_temp = A;
    Eigen::VectorXd b_temp = b;
    for (int k = 0; k < N; ++k) {
        double max_abs_element = std::abs(A_temp(k, k));
        int idx_row_max_el = k;
        for (int i = k + 1; i < N; ++i) {
            if (std::abs(A_temp(i, k)) > max_abs_element) {
                max_abs_element = std::abs(A_temp(i, k));
                idx_row_max_el = i;
            }
        }

        if (max_abs_element == 0.0) {
            throw std::runtime_error("Gaussian elimination encountered a zero pivot");
        }

        if (idx_row_max_el != k) {
            A_temp.row(k).swap(A_temp.row(idx_row_max_el));
            std::swap(b_temp(k), b_temp(idx_row_max_el));
        }

        double pivot = A_temp(k, k);
        b_temp(k) /= pivot;
        for (int j = k; j < N; ++j) {
            A_temp(k, j) /= pivot; 
        }

        for (int i = k + 1; i < N; ++i) {
            double factor = A_temp(i, k);
            b_temp(i) -= factor * b_temp(k);
            for (int j = k; j < N; ++j) {
                A_temp(i, j) -= factor * A_temp(k, j);
            }
        }
    }

    for (int k = N - 1; k >= 0; --k) {
        for (int i = k - 1; i >= 0; --i) {
            double factor = A_temp(i, k);
            A_temp(i, k) = 0;
            b_temp(i) -= factor * b_temp(k);
        }
    }

    return b_temp;
}

direct_solver::LUResult direct_solver::LUDecomposition(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b
) {
    int N = static_cast<int>(A.rows());

    if (A.rows() != A.cols() || A.rows() != b.size()) {
        throw std::invalid_argument("Invalid matrix dimensions");
    }

    Eigen::MatrixXd A_temp = A;
    Eigen::MatrixXd L = Eigen::MatrixXd::Identity(N, N);
    Eigen::MatrixXd U = Eigen::MatrixXd::Zero(N, N);
    Eigen::VectorXd b_temp = b;
    Eigen::MatrixXd P = Eigen::MatrixXd::Identity(N, N);

    for (int k = 0; k < N; ++k) {

        double max_abs_element = std::abs(A_temp(k, k));
        int idx_row_max_el = k;

        for (int i = k + 1; i < N; ++i) {
            if (std::abs(A_temp(i, k)) > max_abs_element) {
                max_abs_element = std::abs(A_temp(i, k));
                idx_row_max_el = i;
            }
        }

        if (max_abs_element == 0.0) {
            throw std::runtime_error("LU decomposition encountered a zero pivot");
        }


        if (idx_row_max_el != k) {
            A_temp.row(k).swap(A_temp.row(idx_row_max_el));
            std::swap(b_temp(k), b_temp(idx_row_max_el));

            P.row(k).swap(P.row(idx_row_max_el));

            for (int j = 0; j < k; ++j) {
                std::swap(L(k, j), L(idx_row_max_el, j));
            }
        }

        for (int j = k; j < N; ++j) {
            U(k, j) = A_temp(k, j);
        }

        for (int i = k + 1; i < N; ++i) {
            L(i, k) = A_temp(i, k) / U(k, k);

            for (int j = k; j < N; ++j) {
                A_temp(i, j) -= L(i, k) * U(k, j);
            }
        }
    }

    Eigen::VectorXd y(N);

    for (int i = 0; i < N; ++i) {
        double sum = 0.0;

        for (int j = 0; j < i; ++j) {
            sum += L(i, j) * y(j);
        }

        y(i) = b_temp(i) - sum;
    }

    Eigen::VectorXd x(N);

    for (int i = N - 1; i >= 0; --i) {
        double sum = 0.0;

        for (int j = i + 1; j < N; ++j) {
            sum += U(i, j) * x(j);
        }

        x(i) = (y(i) - sum) / U(i, i);
    }

    return {std::move(x), std::move(L), std::move(U), std::move(P)};
}

direct_solver::SolveResult SquareRoot(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b
) {
    int N = static_cast<int>(A.rows());

    if (A.rows() != A.cols() || A.rows() != b.size()) {
        throw std::invalid_argument("Invalid matrix dimensions");
    }

    Eigen::MatrixXd L = Eigen::MatrixXd::Zero(N, N);

    if (!A.isApprox(A.transpose())) {
        throw std::invalid_argument("Matrix must be symmetric");
    }

    for (int k = 0; k < N; ++k) {

        double sum = 0.0;

        for (int s = 0; s < k; ++s) {
            sum += L(k, s) * L(k, s);
        }

        double diagonal = A(k, k) - sum;

        if (diagonal <= 0.0) {
            throw std::runtime_error(
                "Matrix is not positive definite"
            );
        }

        L(k, k) = std::sqrt(diagonal);

        for (int i = k + 1; i < N; ++i) {

            sum = 0.0;

            for (int s = 0; s < k; ++s) {
                sum += L(i, s) * L(k, s);
            }

            L(i, k) = (A(i, k) - sum) / L(k, k);
        }
    }

    Eigen::VectorXd y(N);

    for (int i = 0; i < N; ++i) {

        double sum = 0.0;

        for (int j = 0; j < i; ++j) {
            sum += L(i, j) * y(j);
        }

        y(i) = (b(i) - sum) / L(i, i);
    }

    Eigen::VectorXd x(N);

    for (int i = N - 1; i >= 0; --i) {

        double sum = 0.0;

        for (int j = i + 1; j < N; ++j) {
            sum += L(j, i) * x(j);
        }

        x(i) = (y(i) - sum) / L(i, i);
    }

    Eigen::MatrixXd U = L.transpose();
    return {std::move(x), std::move(L), std::move(U), {}};
}

direct_solver::SolveResult direct_solver::Solve(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    Method method
) {
    if (A.rows() != A.cols() || b.size() != A.rows()) {
        throw std::invalid_argument("Expected a square matrix and a matching RHS");
    }

    if (method == Method::GaussianElimination) {
        return {GaussianElimination(A, b), {}, {}, {}};
    } else if (method == Method::LU) {
        return LUDecomposition(A, b);
    } else if (method == Method::SquareRoot) {
        return SquareRoot(A, b);
    }

    throw std::logic_error("Direct solver is not implemented");
}
