#ifndef SBL_GT_MDS_HPP_
#define SBL_GT_MDS_HPP_

/** 
 *  \file MDS.hpp
 *  \brief Object-oriented C++ API for one MDS computation.
 *
 *  \details
 *  This header wraps the free-function kernels `SBL::GT::classical_mds` and
 *  `SBL::GT::landmark_mds` behind a small domain object that owns the inputs
 *  (squared-distance matrix, point labels, optional landmark indices) and
 *  exposes a uniform `compute_2d()` / `compute_3d()` interface.
 *
 *  Mirrors the design of `SBL::CSB::T_Loop<TLCTraits>` in the Loop_sampling
 *  package: the domain object is the C++-first entry point; the driver
 *  (`sbl-mds.exe`) and the loaders under `SBL::IO` become thin adapters
 *  that build a `T_MDS<...>` and dispatch to its methods.
 *
 *  Typical use:
 *  \code{.cpp}
 *  SBL::GT::Euclidean_distance_traits traits(X);
 *  std::vector<std::string> labels = ...;            // n entries
 *  std::vector<int> landmark_indices = ...;          // empty for classical MDS
 *  auto mds = SBL::GT::T_MDS<SBL::GT::Euclidean_distance_traits>::
 *                 from_traits(traits, labels, landmark_indices);
 *  auto res2 = mds.compute_2d();
 *  auto res3 = mds.compute_3d();
 *  \endcode
 */

#include <SBL/GT/Multi_dimensional_scaling.hpp>
#include <SBL/GT/Multi_dimensional_scaling_traits.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace SBL { namespace GT {

/** \brief Inputs needed to build a `T_MDS` instance directly from a squared-distance matrix.
 *
 *  Labels must have the same length as the side of `D2`. `landmark_indices`
 *  is optional; when non-empty it selects the rows/columns of `D2` used as
 *  landmarks and switches the computation to landmark MDS.
 */
struct MDS_build_options
{
    Eigen::MatrixXd D2;
    std::vector<std::string> labels;
    std::vector<int> landmark_indices; //!< Indices into `labels`; empty = classical MDS.
};

/**
 * \sbl_add_package_main_class{Dimensionality_reduction, T_MDS,
   MDS class for performing multidimensional scaling, } 
 * \brief Domain object encapsulating one MDS problem (data + parameters).
 *
 *  \tparam DistTraits Distance trait type (e.g. `Euclidean_distance_traits`,
 *                     `LRMSD_distance_traits`). Carried only as a template
 *                     parameter so that callers can attach traits-specific
 *                     metadata in subclasses; the kernels themselves consume
 *                     the materialized `D2` matrix.
 *
 *  \details
 *  Construction is via the factory methods. After construction the labels and
 *  is_landmark vector are reordered so that, when landmarks are present, the
 *  L landmarks come first and the M non-landmarks follow — this matches the
 *  row ordering returned by `landmark_mds` and the CSV layout the legacy
 *  driver wrote.
 */
template <class DistTraits>
class T_MDS
{
public:
    typedef DistTraits Distance_traits;
    typedef T_MDS_result<double> Result;

    //! Build a `T_MDS` directly from a squared-distance matrix.
    static T_MDS from_squared_distances(MDS_build_options options)
    {
        T_MDS mds;
        mds.adopt(std::move(options));
        return mds;
    }

    //! Build a `T_MDS` from a distance-traits object plus labels and (optional) landmark indices.
    static T_MDS from_traits(const DistTraits& traits,
                             std::vector<std::string> labels,
                             std::vector<int> landmark_indices = {})
    {
        MDS_build_options options;
        options.D2 = build_squared_distance_matrix(traits);
        options.labels = std::move(labels);
        options.landmark_indices = std::move(landmark_indices);
        return from_squared_distances(std::move(options));
    }

    //! True after a successful factory call; false-constructed `T_MDS` is unusable.
    bool is_ready() const { return m_ready; }

    //! Number of points (rows of `D2`).
    int size() const { return static_cast<int>(m_D2.rows()); }

    //! Squared-distance matrix.
    const Eigen::MatrixXd& squared_distances() const { return m_D2; }

    //! Labels in the order the embedding rows will use (landmarks first when applicable).
    const std::vector<std::string>& labels() const { return m_labels; }

    //! 0/1 vector marking landmark rows; empty when no landmarks.
    const std::vector<int>& is_landmark() const { return m_is_landmark; }

    //! True iff landmark MDS will be performed.
    bool has_landmarks() const { return !m_is_landmark.empty(); }

    //! Number of landmarks (0 in the classical case).
    int landmark_count() const
    {
        return static_cast<int>(std::count(m_is_landmark.begin(), m_is_landmark.end(), 1));
    }

    /** \brief Compute the 2D embedding.
     *
     *  Performs classical MDS at \eql{k = 2} when no landmarks are set,
     *  otherwise landmark MDS at \eql{k = \min(2, L)}.
     */
    Result compute_2d() const
    {
        return compute(2);
    }

    //! All numerically positive axes of a single classical eigendecomposition.
    Result compute_positive() const
    {
        if (!m_ready || has_landmarks())
            throw std::runtime_error("T_MDS::compute_positive requires classical MDS");
        return classical_mds<double>(m_D2, 1, true);
    }

    /** \brief Compute the 3D embedding.
     *
     *  Returns an empty result when there are fewer than 3 effective rows
     *  (\eql{n < 3} in classical mode, \eql{L < 3} in landmark mode),
     *  mirroring the legacy driver's behavior of suppressing the 3D output
     *  in that case.
     */
    Result compute_3d() const
    {
        const int effective = has_landmarks() ? landmark_count() : size();
        if (effective < 3) return Result{};
        return compute(3);
    }

    /** \brief Canonical singular-value spectrum (the scree-plot values).
     *
     *  Equal to `compute_2d().singular_values` — provided as a named accessor
     *  so callers do not have to redundantly run the 2D embedding when they
     *  only need the spectrum.
     */
    Eigen::VectorXd singular_values() const
    {
        return compute_2d().singular_values;
    }

    /** \brief Signed centered-Gram eigenvalue spectrum.
     *
     *  Equal to `compute_2d().eigenvalues`. Negative values indicate
     *  non-Euclidean distance distortion.
     */
    Eigen::VectorXd eigenvalues() const
    {
        return compute_2d().eigenvalues;
    }

private:
    Eigen::MatrixXd m_D2;
    std::vector<std::string> m_labels;
    std::vector<int> m_is_landmark; //!< Empty when no landmarks; otherwise length == labels.size().
    std::vector<int> m_landmark_rows; //!< Indices (post-reorder) of landmark rows: 0..L-1.
    std::vector<int> m_nonlandmark_rows; //!< Indices (post-reorder) of non-landmark rows: L..n-1.
    bool m_ready = false;

    void adopt(MDS_build_options options)
    {
        const int n = static_cast<int>(options.D2.rows());
        if (options.D2.cols() != n)
            throw std::invalid_argument("T_MDS: D2 must be square");
        if (static_cast<int>(options.labels.size()) != n)
            throw std::invalid_argument("T_MDS: labels size must match D2 side");

        m_D2 = std::move(options.D2);
        m_labels = std::move(options.labels);
        m_is_landmark.clear();
        m_landmark_rows.clear();
        m_nonlandmark_rows.clear();

        if (options.landmark_indices.empty())
        {
            m_ready = true;
            return;
        }

        // Landmark mode: reorder rows/labels so landmarks come first.
        std::vector<int> in_landmarks(n, 0);
        for (int idx : options.landmark_indices)
        {
            if (idx < 0 || idx >= n)
                throw std::invalid_argument("T_MDS: landmark index out of range");
            in_landmarks[idx] = 1;
        }

        std::vector<int> order;
        order.reserve(n);
        for (int i = 0; i < n; ++i) if (in_landmarks[i]) order.push_back(i);
        const int L = static_cast<int>(order.size());
        for (int i = 0; i < n; ++i) if (!in_landmarks[i]) order.push_back(i);

        const bool already_ordered = [&]() {
            for (int i = 0; i < n; ++i) if (order[i] != i) return false;
            return true;
        }();

        if (!already_ordered)
        {
            Eigen::MatrixXd D2r(n, n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    D2r(i, j) = m_D2(order[i], order[j]);
            m_D2 = std::move(D2r);

            std::vector<std::string> labels_r;
            labels_r.reserve(n);
            for (int idx : order) labels_r.push_back(m_labels[idx]);
            m_labels = std::move(labels_r);
        }

        m_is_landmark.assign(n, 0);
        for (int i = 0; i < L; ++i) m_is_landmark[i] = 1;
        m_landmark_rows.resize(L);
        for (int i = 0; i < L; ++i) m_landmark_rows[i] = i;
        m_nonlandmark_rows.resize(n - L);
        for (int i = 0; i < n - L; ++i) m_nonlandmark_rows[i] = L + i;

        m_ready = true;
    }

    Result compute(int k) const
    {
        if (!m_ready)
            throw std::runtime_error("T_MDS::compute: not ready");

        if (!has_landmarks())
            return classical_mds<double>(m_D2, k);

        const int L = landmark_count();
        const int n = size();
        const int M = n - L;
        if (L < 2)
            throw std::runtime_error("T_MDS::compute: need at least 2 landmarks");

        Eigen::MatrixXd D2_LL = m_D2.topLeftCorner(L, L);
        Eigen::MatrixXd D2_LN = (M > 0) ? Eigen::MatrixXd(m_D2.topRightCorner(L, M))
                                        : Eigen::MatrixXd();
        const int k_eff = std::min(k, L);
        return landmark_mds<double>(D2_LL, D2_LN, k_eff);
    }
};

}} // namespace SBL::GT

#endif // SBL_GT_MDS_HPP_
