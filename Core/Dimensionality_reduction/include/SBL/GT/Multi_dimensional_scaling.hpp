#ifndef SBL_CSB_MDS_HPP_
#define SBL_CSB_MDS_HPP_

/** \file Multi_dimensional_scaling.hpp
 *  \brief Generic Multi-Dimensional Scaling (MDS): classical and landmark (Nystrom).
 *
 *  \details
 *  Two flavors are provided, both operating on squared-distance matrices
 *  (distance-agnostic — the caller decides what a distance is):
 *
 *  - SBL::GT::classical_mds(D2, k)
 *      Classical (metric) MDS of de Borg & Groenen. Double-centers the
 *      squared-distance matrix \f$D^2\f$ into the inner-product matrix
 *      \f$B = -\tfrac{1}{2} J D^2 J\f$ with \f$J = I - \tfrac{1}{n}\mathbf{1}\mathbf{1}^T\f$,
 *      eigendecomposes \f$B = U \Lambda U^T\f$, and returns
 *      \f$X = U_k \sqrt{\Lambda_k}\f$ (n x k).
 *
 *  - SBL::GT::landmark_mds(D2_LL, D2_LN, k)
 *      Landmark MDS (de Silva & Tenenbaum, 2004). Runs classical MDS on the
 *      L x L landmark squared-distance block, then embeds each non-landmark
 *      point j by the distance-based formula
 *          y_j = -1/2 * L_k^# (delta_j - delta_bar)
 *      where L_k^# = Lambda_k^{-1/2} U_k^T, delta_j is the squared-distance
 *      vector from point j to the L landmarks, and delta_bar is the column
 *      mean of D2_LL. Landmarks are emitted first in the resulting embedding.
 *
 *  T_MDS_result::eigenvalues stores the signed eigenvalues of the centered
 *  Gram matrix, sorted in non-increasing order. The "singular values"
 *  returned in T_MDS_result::singular_values are
 *  \f$\sigma_i = \sqrt{\max(\lambda_i, 0)}\f$ — i.e. the non-negative
 *  scree-plot quantities. Negative eigenvalues diagnose non-Euclidean
 *  distance distortion and are clamped only for embedding construction.
 *
 *  Numeric type FT is a template parameter for forward compatibility, but
 *  the internal eigensolver is Eigen's double-precision SelfAdjointEigenSolver
 *  for robustness; FT only controls the storage type of the inputs/outputs
 *  exposed to the caller.
 */

#include <Eigen/Dense>
#include <algorithm>
#include <cassert>
#include <stdexcept>
#include <limits>

namespace SBL { namespace GT {

/** \brief Result of an MDS computation.
 *
 *  \tparam FT  Field type of the returned matrices (typically double).
 */
template <typename FT>
struct T_MDS_result {
    /// Signed eigenvalues \f$\lambda_i\f$ of the centered Gram matrix, sorted
    /// in non-increasing order. Negative values indicate non-Euclidean
    /// distance distortion.
    Eigen::Matrix<FT, Eigen::Dynamic, 1> eigenvalues;

    /// Spectrum (scree-plot quantities): \f$\sigma_i = \sqrt{\max(\lambda_i, 0)}\f$,
    /// sorted in non-increasing order. Length equals the dimension of the
    /// landmark / full distance block on which the eigendecomposition ran.
    Eigen::Matrix<FT, Eigen::Dynamic, 1> singular_values;

    /// Embedding, n x k. For landmark MDS, the first L rows are the landmark
    /// embedding and the remaining rows the embedded non-landmarks (same
    /// column ordering as the caller-supplied D2_LN).
    Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic> embedding;
};

/** \brief Classical (metric) MDS from a squared-distance matrix.
 *
 *  \param D2 Squared-distance matrix (n x n, symmetric, zero diagonal).
 *  \param k  Target embedding dimension (1 <= k <= n).
 *  \param positive_embedding Export all numerically positive axes instead of k.
 *  \return T_MDS_result with the full spectrum and the n x k embedding.
 *  \throws std::invalid_argument if D2 is not square or k is out of range.
 */
template <typename FT>
T_MDS_result<FT> classical_mds(
    const Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>& D2,
    int k,
    bool positive_embedding = false)
{
    const int n = static_cast<int>(D2.rows());
    if (D2.cols() != n)
        throw std::invalid_argument("classical_mds: D2 must be square");
    if (k < 1 || k > n)
        throw std::invalid_argument("classical_mds: k out of range");

    Eigen::MatrixXd D2d = D2.template cast<double>();

    // Double-centering: B = -1/2 J D2 J, with J = I - 1/n * 1 1^T.
    // Implemented in O(n^2) without forming J.
    Eigen::VectorXd row_mean = D2d.rowwise().mean();
    double grand_mean = row_mean.mean();
    Eigen::MatrixXd B(n, n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            B(i, j) = -0.5 * (D2d(i, j) - row_mean(i) - row_mean(j) + grand_mean);
        }
    }
    // Enforce symmetry against floating-point drift before eigendecomposition.
    B = 0.5 * (B + B.transpose().eval());

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(B);
    if (es.info() != Eigen::Success)
        throw std::runtime_error("classical_mds: eigendecomposition failed");

    // Eigen returns eigenvalues in ascending order; reverse to descending.
    Eigen::VectorXd lambda_asc = es.eigenvalues();
    Eigen::MatrixXd U_asc      = es.eigenvectors();

    Eigen::VectorXd lambda(n);
    Eigen::MatrixXd U(n, n);
    for (int i = 0; i < n; ++i) {
        lambda(i) = lambda_asc(n - 1 - i);
        U.col(i)  = U_asc.col(n - 1 - i);
    }

    Eigen::VectorXd sigma(n);
    for (int i = 0; i < n; ++i)
        sigma(i) = std::sqrt(std::max(lambda(i), 0.0));

    // Match the Loop_sampling spectrum's numerical-zero classification.
    if (positive_embedding) {
        const double tolerance = std::numeric_limits<double>::epsilon()
            * std::max(1.0, lambda.cwiseAbs().maxCoeff()) * n * 100.0;
        k = static_cast<int>((lambda.array() > tolerance).count());
        if (k == 0)
            throw std::runtime_error("classical_mds: no positive components");
    }
    Eigen::MatrixXd X(n, k);
    for (int j = 0; j < k; ++j)
        X.col(j) = U.col(j) * sigma(j);

    T_MDS_result<FT> result;
    result.eigenvalues     = lambda.template cast<FT>();
    result.singular_values = sigma.template cast<FT>();
    result.embedding       = X.template cast<FT>();
    return result;
}

/** \brief Landmark MDS (Nystrom-style) from squared-distance blocks.
 *
 *  Embeds (L + M) points in k dimensions, where the first L are landmarks
 *  and the remaining M are non-landmarks. Landmarks are placed first in the
 *  returned embedding.
 *
 *  \param D2_LL Squared distances between landmarks (L x L, symmetric).
 *  \param D2_LN Squared distances from landmarks (rows) to non-landmarks
 *               (columns). Shape L x M. May be empty (M = 0), in which case
 *               only the landmark embedding is returned.
 *  \param k     Target embedding dimension (1 <= k <= L).
 *  \return T_MDS_result whose `eigenvalues` and `singular_values` come from
 *          the landmark MDS and whose `embedding` is (L + M) x k.
 *  \throws std::invalid_argument on shape mismatch or invalid k.
 */
template <typename FT>
T_MDS_result<FT> landmark_mds(
    const Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>& D2_LL,
    const Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>& D2_LN,
    int k)
{
    const int L = static_cast<int>(D2_LL.rows());
    if (D2_LL.cols() != L)
        throw std::invalid_argument("landmark_mds: D2_LL must be square");
    if (k < 1 || k > L)
        throw std::invalid_argument("landmark_mds: k out of range");
    const int M = static_cast<int>(D2_LN.cols());
    if (M > 0 && D2_LN.rows() != L)
        throw std::invalid_argument("landmark_mds: D2_LN rows must match D2_LL");

    // 1. Classical MDS on landmarks. We need both eigenvalues/vectors *and*
    //    the embedding, so we re-run a local eigendecomposition rather than
    //    calling classical_mds() (which discards the eigenvectors past k).
    Eigen::MatrixXd D2_LLd = D2_LL.template cast<double>();

    Eigen::VectorXd row_mean = D2_LLd.rowwise().mean(); // delta_bar = column mean of symmetric D2_LL
    double grand_mean = row_mean.mean();
    Eigen::MatrixXd B(L, L);
    for (int i = 0; i < L; ++i)
        for (int j = 0; j < L; ++j)
            B(i, j) = -0.5 * (D2_LLd(i, j) - row_mean(i) - row_mean(j) + grand_mean);
    B = 0.5 * (B + B.transpose().eval());

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(B);
    if (es.info() != Eigen::Success)
        throw std::runtime_error("landmark_mds: eigendecomposition failed");

    Eigen::VectorXd lambda_asc = es.eigenvalues();
    Eigen::MatrixXd U_asc      = es.eigenvectors();

    Eigen::VectorXd lambda(L);
    Eigen::MatrixXd U(L, L);
    for (int i = 0; i < L; ++i) {
        lambda(i) = lambda_asc(L - 1 - i);
        U.col(i)  = U_asc.col(L - 1 - i);
    }

    Eigen::VectorXd sigma(L);
    for (int i = 0; i < L; ++i)
        sigma(i) = std::sqrt(std::max(lambda(i), 0.0));

    // Landmark embedding: X_L = U_k * sqrt(Lambda_k).
    Eigen::MatrixXd X_L(L, k);
    for (int j = 0; j < k; ++j)
        X_L.col(j) = U.col(j) * sigma(j);

    // 2. Embed non-landmarks via distance-based projection.
    //    L_k^# = Lambda_k^{-1/2} U_k^T  (k x L), with safe pseudo-inverse:
    //    components with sigma == 0 are zeroed (eigenvalues below numerical
    //    noise contribute nothing to the embedding).
    Eigen::MatrixXd L_pinv(k, L);
    for (int j = 0; j < k; ++j) {
        double inv_sigma = (sigma(j) > 0.0) ? (1.0 / sigma(j)) : 0.0;
        L_pinv.row(j) = U.col(j).transpose() * inv_sigma;
    }

    Eigen::MatrixXd X(L + M, k);
    X.topRows(L) = X_L;

    if (M > 0) {
        Eigen::MatrixXd D2_LNd = D2_LN.template cast<double>();
        // For each non-landmark column delta_j, y_j = -1/2 L_pinv (delta_j - delta_bar).
        // Vectorize across all M columns:
        //   Delta_centered = D2_LN - delta_bar * 1^T
        //   Y = -1/2 * L_pinv * Delta_centered    (k x M)
        Eigen::MatrixXd centered = D2_LNd.colwise() - row_mean;
        Eigen::MatrixXd Y = -0.5 * (L_pinv * centered); // k x M
        X.bottomRows(M) = Y.transpose();
    }

    T_MDS_result<FT> result;
    result.eigenvalues     = lambda.template cast<FT>();
    result.singular_values = sigma.template cast<FT>();
    result.embedding       = X.template cast<FT>();
    return result;
}

}} // namespace SBL::GT

#endif // SBL_CSB_MDS_HPP_
