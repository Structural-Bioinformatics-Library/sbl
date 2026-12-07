#ifndef SBL_CSB_MDS_DISTANCE_TRAITS_HPP_
#define SBL_CSB_MDS_DISTANCE_TRAITS_HPP_

/** \file Multi_dimensional_scaling_traits.hpp
 *  \brief Distance traits used by sbl-mds to build a squared-distance matrix.
 *
 *  Two traits are provided:
 *   - Euclidean_distance_traits: distance between two rows of an n x d coordinate matrix.
 *   - LRMSD_distance_traits:     least-RMSD between two atom point clouds via Kabsch
 *                                (Umeyama 1991 / Eigen JacobiSVD), assumes equal atom count
 *                                and matching row ordering.
 *
 *  Both traits expose an operator()(i, j) that returns the squared distance, which is what
 *  the MDS kernels in SBL::GT::classical_mds and SBL::GT::landmark_mds consume.
 *  The traits also expose a build_squared_distance_matrix() helper that fills an
 *  Eigen matrix from an index pair generator.
 */

#include <Eigen/Dense>
#include <Eigen/SVD>
#include <vector>
#include <cmath>
#include <stdexcept>

namespace SBL { namespace GT {

/** \brief Squared Euclidean distance between rows of an n x d coordinate matrix.
 */
struct Euclidean_distance_traits {
    /// Coordinates of all points; one row per point, d columns.
    Eigen::MatrixXd coords;

    explicit Euclidean_distance_traits(const Eigen::MatrixXd& X) : coords(X) {}

    int size() const { return static_cast<int>(coords.rows()); }

    /// Returns squared Euclidean distance between rows i and j.
    double squared(int i, int j) const {
        return (coords.row(i) - coords.row(j)).squaredNorm();
    }
};

/** \brief Squared lRMSD (least RMSD after optimal rigid superposition) between point clouds.
 *
 *  Each "molecule" is an N_atoms x 3 matrix. All molecules must share the same number of
 *  atoms and the same row ordering (atom k of molecule i is matched with atom k of molecule j).
 *  Uses the closed-form Umeyama solution via Eigen JacobiSVD (no scale, no reflection).
 */
struct LRMSD_distance_traits {
    /// One matrix per molecule; each shape N_atoms x 3.
    std::vector<Eigen::MatrixXd> clouds;

    int size() const { return static_cast<int>(clouds.size()); }

    /// Squared lRMSD between molecules i and j.
    double squared(int i, int j) const {
        double r = lrmsd(clouds[i], clouds[j]);
        return r * r;
    }

    /// Closed-form lRMSD between two equally sized point clouds.
    /// \pre A.rows() == B.rows(), A.cols() == B.cols() == 3.
    static double lrmsd(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B) {
        if (A.rows() != B.rows() || A.cols() != B.cols())
            throw std::invalid_argument("LRMSD: shape mismatch");
        const int n = static_cast<int>(A.rows());
        if (n == 0) return 0.0;

        Eigen::RowVector3d ca = A.colwise().mean();
        Eigen::RowVector3d cb = B.colwise().mean();
        Eigen::MatrixXd Ac = A.rowwise() - ca;
        Eigen::MatrixXd Bc = B.rowwise() - cb;

        // Optimal rotation R minimises ||Bc - Ac R^T||_F. Use Kabsch:
        Eigen::Matrix3d H = Ac.transpose() * Bc;
        Eigen::JacobiSVD<Eigen::Matrix3d> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
        Eigen::Matrix3d U = svd.matrixU();
        Eigen::Matrix3d V = svd.matrixV();
        double d = (V * U.transpose()).determinant() < 0.0 ? -1.0 : 1.0;
        Eigen::Matrix3d D = Eigen::Matrix3d::Identity();
        D(2, 2) = d;
        Eigen::Matrix3d R = V * D * U.transpose();

        Eigen::MatrixXd diff = Bc - Ac * R.transpose();
        double sq = diff.squaredNorm() / static_cast<double>(n);
        return std::sqrt(std::max(sq, 0.0));
    }
};

/** \brief Fill a symmetric squared-distance matrix from a distance trait.
 *
 *  \tparam Traits Any type with `int size() const` and `double squared(int, int) const`.
 */
template <typename Traits>
Eigen::MatrixXd build_squared_distance_matrix(const Traits& t)
{
    const int n = t.size();
    Eigen::MatrixXd D2 = Eigen::MatrixXd::Zero(n, n);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double s = t.squared(i, j);
            D2(i, j) = s;
            D2(j, i) = s;
        }
    }
    return D2;
}

/** \brief Fill a rectangular squared-distance block between two index sets.
 *
 *  Used for landmark MDS to build D2_LN.
 */
template <typename Traits>
Eigen::MatrixXd build_squared_distance_block(const Traits& t,
                                             const std::vector<int>& rows,
                                             const std::vector<int>& cols)
{
    Eigen::MatrixXd D2(rows.size(), cols.size());
    for (size_t i = 0; i < rows.size(); ++i)
        for (size_t j = 0; j < cols.size(); ++j)
            D2(i, j) = t.squared(rows[i], cols[j]);
    return D2;
}

}} // namespace SBL::GT

#endif // SBL_CSB_MDS_DISTANCE_TRAITS_HPP_
