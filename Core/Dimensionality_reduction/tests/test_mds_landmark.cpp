// Test landmark MDS (Nystrom) on synthetic Euclidean points.
//
// Strategy:
//   1. Sample n points in R^3.
//   2. Take the first L as landmarks, the rest as non-landmarks.
//   3. Run landmark_mds with k=3 and check that pairwise squared distances
//      between *all* pairs match the original distances (exact for Euclidean
//      data when k >= intrinsic dim, up to numerical noise).
//   4. Sanity-check the landmark block matches a plain classical_mds run
//      on the L x L landmark matrix.

#include <SBL/GT/Multi_dimensional_scaling.hpp>
#include <SBL/GT/Multi_dimensional_scaling_traits.hpp>

#include <Eigen/Dense>
#include <iostream>
#include <random>
#include <cmath>

int main()
{
    using namespace SBL::GT;

    std::mt19937 rng(7);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const int n = 40;
    const int L = 10;
    const int d = 3;

    Eigen::MatrixXd X(n, d);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < d; ++j) X(i, j) = U(rng);

    Euclidean_distance_traits traits(X);
    Eigen::MatrixXd D2_full = build_squared_distance_matrix(traits);

    Eigen::MatrixXd D2_LL = D2_full.topLeftCorner(L, L);
    Eigen::MatrixXd D2_LN = D2_full.topRightCorner(L, n - L);

    auto res = landmark_mds<double>(D2_LL, D2_LN, 3);
    if (res.embedding.rows() != n || res.embedding.cols() != 3) {
        std::cerr << "FAIL: embedding shape (got "
                  << res.embedding.rows() << "x" << res.embedding.cols() << ")\n";
        return -1;
    }

    // --- All pairwise squared distances reconstructed (exact, Euclidean in R^3) ---
    double max_err = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double d2 = (res.embedding.row(i) - res.embedding.row(j)).squaredNorm();
            max_err = std::max(max_err, std::abs(d2 - D2_full(i, j)));
        }
    }
    if (max_err > 1e-7) {
        std::cerr << "FAIL: pairwise distance reconstruction err=" << max_err << "\n";
        return -1;
    }
    std::cout << "PASS: landmark MDS reconstructs all pairwise distances (max_err="
              << max_err << ")\n";

    // --- Landmark sub-embedding matches classical MDS on landmarks ---
    auto res_cl = classical_mds<double>(D2_LL, 3);
    // Compare via reconstructed pairwise distances (avoids sign/rotation ambiguity).
    double lm_err = 0.0;
    for (int i = 0; i < L; ++i) {
        for (int j = i + 1; j < L; ++j) {
            double d2_lm  = (res.embedding.row(i) - res.embedding.row(j)).squaredNorm();
            double d2_cl  = (res_cl.embedding.row(i) - res_cl.embedding.row(j)).squaredNorm();
            lm_err = std::max(lm_err, std::abs(d2_lm - d2_cl));
        }
    }
    if (lm_err > 1e-9) {
        std::cerr << "FAIL: landmark block disagrees with classical MDS (err=" << lm_err << ")\n";
        return -1;
    }
    std::cout << "PASS: landmark block matches classical MDS (err=" << lm_err << ")\n";

    // --- Spectrum equals that of classical MDS on landmarks ---
    for (int i = 0; i < 3; ++i) {
        if (std::abs(res.singular_values(i) - res_cl.singular_values(i)) > 1e-9) {
            std::cerr << "FAIL: spectrum mismatch at i=" << i << "\n"; return -1;
        }
        if (std::abs(res.eigenvalues(i) - res_cl.eigenvalues(i)) > 1e-9) {
            std::cerr << "FAIL: signed eigenvalue mismatch at i=" << i << "\n"; return -1;
        }
    }
    std::cout << "PASS: spectrum and signed eigenvalues consistent\n";

    // --- Edge case: M=0 (only landmarks) ---
    Eigen::MatrixXd D2_LN_empty(L, 0);
    auto res_only_lm = landmark_mds<double>(D2_LL, D2_LN_empty, 3);
    if (res_only_lm.embedding.rows() != L) {
        std::cerr << "FAIL: empty-M case wrong shape\n"; return -1;
    }
    std::cout << "PASS: empty non-landmark block handled\n";

    std::cout << "ALL PASS: test_mds_landmark\n";
    return 0;
}
