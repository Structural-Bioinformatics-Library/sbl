// Test the T_MDS<DistTraits> domain object.
//
// 1) Classical mode: embedding is exact for Euclidean inputs and
//    `singular_values()` and `eigenvalues()` match `compute_2d()`.
// 2) Landmark mode: labels/is_landmark are reordered with landmarks first;
//    the 2D embedding has L+M rows and 2 columns.

#include <SBL/GT/MDS.hpp>
#include <SBL/GT/Multi_dimensional_scaling_traits.hpp>

#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {

bool check(bool cond, const char* msg)
{
    if (!cond) std::cerr << "FAIL: " << msg << "\n";
    return cond;
}

} // namespace

int main()
{
    using namespace SBL::GT;

    std::mt19937 rng(98765);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const int n = 20;
    const int d = 3;

    Eigen::MatrixXd X(n, d);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < d; ++j) X(i, j) = U(rng);

    Euclidean_distance_traits traits(X);

    std::vector<std::string> labels;
    for (int i = 0; i < n; ++i) labels.push_back("p" + std::to_string(i));

    bool ok = true;

    // --- Classical mode --------------------------------------------------
    {
        auto mds = T_MDS<Euclidean_distance_traits>::from_traits(traits, labels);
        ok &= check(mds.is_ready(), "classical: is_ready");
        ok &= check(mds.size() == n, "classical: size");
        ok &= check(!mds.has_landmarks(), "classical: no landmarks");
        ok &= check(mds.is_landmark().empty(), "classical: empty is_landmark");

        auto res2 = mds.compute_2d();
        auto res3 = mds.compute_3d();
        ok &= check(res2.embedding.rows() == n && res2.embedding.cols() == 2,
                    "classical: res2 shape");
        ok &= check(res3.embedding.rows() == n && res3.embedding.cols() == 3,
                    "classical: res3 shape");

        // Reconstruct distances from the 3D embedding — Euclidean MDS is exact.
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double dij_true = (X.row(i) - X.row(j)).norm();
                double dij_emb  = (res3.embedding.row(i) - res3.embedding.row(j)).norm();
                if (std::abs(dij_true - dij_emb) > 1e-8) {
                    std::cerr << "FAIL: classical: distance mismatch i=" << i
                              << " j=" << j << "\n";
                    ok = false;
                }
            }

        // singular_values() must agree with compute_2d().singular_values.
        Eigen::VectorXd sv = mds.singular_values();
        ok &= check((sv - res2.singular_values).norm() < 1e-12,
                    "classical: singular_values consistency");

        Eigen::VectorXd ev = mds.eigenvalues();
        ok &= check((ev - res2.eigenvalues).norm() < 1e-12,
                "classical: eigenvalues consistency");
    }

    // --- Landmark mode ---------------------------------------------------
    {
        // Pick a non-contiguous set of landmarks to exercise reordering.
        std::vector<int> landmark_indices = {5, 1, 10, 17};
        const int L = static_cast<int>(landmark_indices.size());

        auto mds = T_MDS<Euclidean_distance_traits>::from_traits(traits, labels, landmark_indices);
        ok &= check(mds.has_landmarks(), "landmark: has_landmarks");
        ok &= check(mds.landmark_count() == L, "landmark: count");
        ok &= check(static_cast<int>(mds.is_landmark().size()) == n,
                    "landmark: is_landmark length");

        // First L entries must be landmarks; remaining must not.
        for (int i = 0; i < n; ++i) {
            int expected = (i < L) ? 1 : 0;
            if (mds.is_landmark()[i] != expected) {
                std::cerr << "FAIL: landmark: reorder at i=" << i << "\n";
                ok = false;
            }
        }

        // Landmark labels must match the input set (order may differ).
        std::vector<std::string> expected_lm;
        for (int idx : landmark_indices) expected_lm.push_back("p" + std::to_string(idx));
        std::sort(expected_lm.begin(), expected_lm.end());
        std::vector<std::string> got_lm(mds.labels().begin(), mds.labels().begin() + L);
        std::sort(got_lm.begin(), got_lm.end());
        ok &= check(got_lm == expected_lm, "landmark: landmark labels match");

        auto res2 = mds.compute_2d();
        auto res3 = mds.compute_3d();
        ok &= check(res2.embedding.rows() == n && res2.embedding.cols() == 2,
                    "landmark: res2 shape");
        ok &= check(res3.embedding.rows() == n && res3.embedding.cols() == 3,
                    "landmark: res3 shape");
    }

    return ok ? 0 : 1;
}
