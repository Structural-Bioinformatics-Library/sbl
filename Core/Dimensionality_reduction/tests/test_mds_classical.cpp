// Test classical MDS on synthetic Euclidean points.
//
// We embed n points uniformly in R^3, compute pairwise squared distances, run
// classical MDS at k=3, and check that the recovered embedding reproduces the
// pairwise distances exactly (up to numerical noise) — classical MDS is exact
// for Euclidean distances.

#include <SBL/GT/Multi_dimensional_scaling.hpp>
#include <SBL/GT/Multi_dimensional_scaling_traits.hpp>

#include <Eigen/Dense>
#include <algorithm>
#include <iostream>
#include <random>
#include <cmath>

int main()
{
    using namespace SBL::GT;

    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const int n = 30;
    const int d = 3;

    Eigen::MatrixXd X(n, d);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < d; ++j) X(i, j) = U(rng);

    Euclidean_distance_traits traits(X);
    Eigen::MatrixXd D2 = build_squared_distance_matrix(traits);

    // --- k=3 should perfectly reconstruct pairwise distances ---
    auto res3 = classical_mds<double>(D2, 3);
    if (res3.embedding.rows() != n || res3.embedding.cols() != 3) {
        std::cerr << "FAIL: embedding shape\n"; return -1;
    }
    double max_err = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double d2 = (res3.embedding.row(i) - res3.embedding.row(j)).squaredNorm();
            max_err = std::max(max_err, std::abs(d2 - D2(i, j)));
        }
    }
    if (max_err > 1e-9) {
        std::cerr << "FAIL: pairwise distance recovery err=" << max_err << "\n"; return -1;
    }
    std::cout << "PASS: classical MDS k=3 recovers Euclidean distances (max_err=" << max_err << ")\n";

    // --- Signed eigenvalues are preserved; singular values clamp negatives. ---
    double negative_mass = 0.0;
    for (int i = 0; i < res3.eigenvalues.size(); ++i) {
        if (res3.eigenvalues(i) < 0.0) negative_mass += -res3.eigenvalues(i);
        double expected_sigma_sq = std::max(res3.eigenvalues(i), 0.0);
        double got_sigma_sq = res3.singular_values(i) * res3.singular_values(i);
        if (std::abs(got_sigma_sq - expected_sigma_sq) > 1e-8) {
            std::cerr << "FAIL: sigma^2/eigenvalue mismatch at i=" << i << "\n"; return -1;
        }
    }
    if (negative_mass > 1e-8) {
        std::cerr << "FAIL: Euclidean data should have negligible negative eigenvalue mass, got "
                  << negative_mass << "\n"; return -1;
    }
    std::cout << "PASS: signed eigenvalues match clamped singular spectrum\n";

    // --- For data truly in R^3 the 4th singular value must be ~0 ---
    if (res3.singular_values.size() < 4) {
        std::cerr << "FAIL: spectrum too short\n"; return -1;
    }
    if (res3.singular_values(3) > 1e-7) {
        std::cerr << "FAIL: sigma_4 should be ~0, got " << res3.singular_values(3) << "\n"; return -1;
    }
    std::cout << "PASS: spectrum has rank 3 (sigma_4=" << res3.singular_values(3) << ")\n";

    // --- k=2 should give the best rank-2 approximation; sigma_1, sigma_2 unchanged ---
    auto res2 = classical_mds<double>(D2, 2);
    for (int i = 0; i < 2; ++i) {
        if (std::abs(res2.singular_values(i) - res3.singular_values(i)) > 1e-9) {
            std::cerr << "FAIL: sigma_" << i << " mismatch between k=2 and k=3 runs\n"; return -1;
        }
    }
    std::cout << "PASS: top singular values consistent across k\n";

    // --- Invariance: classical MDS on a rotated/translated copy yields same spectrum ---
    Eigen::Matrix3d R;
    {
        double a = 0.7;
        R << std::cos(a), -std::sin(a), 0,
             std::sin(a),  std::cos(a), 0,
             0, 0, 1;
    }
    Eigen::MatrixXd X2 = (X * R.transpose()).rowwise() + Eigen::RowVector3d(5.0, -2.0, 1.0);
    Euclidean_distance_traits traits2(X2);
    Eigen::MatrixXd D2b = build_squared_distance_matrix(traits2);
    auto res3b = classical_mds<double>(D2b, 3);
    for (int i = 0; i < 3; ++i) {
        if (std::abs(res3.singular_values(i) - res3b.singular_values(i)) > 1e-8) {
            std::cerr << "FAIL: singular value " << i << " not invariant under isometry\n"; return -1;
        }
    }
    std::cout << "PASS: spectrum invariant under translation+rotation\n";

    // --- Non-Euclidean distances retain negative eigenvalues for diagnostics. ---
    Eigen::MatrixXd D2_bad(3, 3);
    D2_bad << 0.0, 1.0, 1.0,
              1.0, 0.0, 9.0,
              1.0, 9.0, 0.0;
    auto bad = classical_mds<double>(D2_bad, 2);
    if (bad.eigenvalues.minCoeff() >= -1e-8) {
        std::cerr << "FAIL: non-Euclidean distances should preserve a negative eigenvalue\n"; return -1;
    }
    if (bad.singular_values(bad.singular_values.size() - 1) != 0.0) {
        std::cerr << "FAIL: negative eigenvalue should be clamped in singular values\n"; return -1;
    }
    std::cout << "PASS: negative eigenvalues retained for diagnostics\n";

    auto positive = classical_mds<double>(D2, 2, true);
    if (positive.embedding.cols() != 3 ||
        !positive.embedding.leftCols(2).isApprox(res2.embedding, 1e-12) ||
        !positive.eigenvalues.isApprox(res2.eigenvalues, 1e-12)) {
        std::cerr << "FAIL: positive export must preserve axes and exclude numerical zero\n";
        return -1;
    }
    auto bad_positive = classical_mds<double>(D2_bad, 2, true);
    if (bad_positive.embedding.cols() != 1 ||
        !bad_positive.embedding.col(0).isApprox(bad.embedding.col(0), 1e-12)) {
        std::cerr << "FAIL: positive export must exclude negative eigenvalues\n";
        return -1;
    }
    std::cout << "ALL PASS: test_mds_classical\n";
    return 0;
}
