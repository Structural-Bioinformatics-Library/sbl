#ifndef GEOMETRY_GROUP_SO3_H
#define GEOMETRY_GROUP_SO3_H

#include "Lie_kernel.hpp"

/**  \file SO3.hpp
     \brief Rotation group implementation with quaternions, with multiplication and action on a vector.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 1\n
     <b>Dependency list</b>: Lie_kernel.hpp\n
*/


namespace SBL::GT {

/**
   \sbl_add_package_main_class{Lie_group_interpolation, T_SO3,
    Rotation group coded with quaternions, }
    \details \f$SO(3)\f$ coded with quaternions, gives multiplication and basic group actions.  
    \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
    \sa T_SE3, T_so3
*/

template <LieKernel K>
class T_SO3 {
public:
    using FT     = typename K::FT;
    using Vector3    = typename K::Vector3;
    using Matrix3    = typename K::Matrix3;
    using Quaternion = typename K::Quaternion;

private:
    Quaternion m_quaternion;   // stored normalized; convention: q = (w, x, y, z)

    // Tolerance on | |q|^2 - 1 | below which the quaternion is taken as unit.
    static FT drift_tolerance() { return FT(64) * K::epsilon(); }

    // Rotation is taken on quaternions of norm 1
    // And non-negative q.w()
    void canonicalize() {
        const FT sq  = m_quaternion.squaredNorm();
        const bool   pos = m_quaternion.w() >= FT(0);

        if (K::abs(sq - FT(1)) <= drift_tolerance()) {   // already unit
            if (!pos) m_quaternion.coeffs() = -m_quaternion.coeffs();
        } else if (sq > FT(0)) {                          // arbitrary norm, one pass
            const FT k = FT(1) / K::sqrt(sq);
            m_quaternion.coeffs() *= (pos ? k : -k);
        }
    }

public:
    //! \name Constructors
    //! @{ 

    /// Identity rotation.
    T_SO3() : m_quaternion(Quaternion::Identity()) {}

    /// \brief Construct from a quaternion (normalized defensively; \f$w\f$ sign should be >= 0).
    /// \details The already-unit case -- by far the most frequent, since composition,
    /// inversion, \c exp() and \c slerp all produce unit quaternions -- costs one
    /// \c squaredNorm() and at most a sign flip, skipping the square root entirely.
    /// A quaternion that has drifted beyond \c drift_tolerance(), or one of arbitrary
    /// norm supplied by the caller, takes the exact path in a single pass over the
    /// coefficients. The guard is self-stabilizing: it fires precisely when needed,
    /// which keeps \f$| |q|^2 - 1 |\f$ bounded by \c drift_tolerance() along
    /// arbitrarily long chains of compositions.
    explicit T_SO3(const Quaternion& q) : m_quaternion(q) { canonicalize(); }

    /// Construct from a rotation matrix. Caller must ensure the matrix is a valid rotation.
    explicit T_SO3(const Matrix3& R) : m_quaternion(Quaternion(R)) { canonicalize(); }

    /// Construct from axis (need not be unit) and angle in radians. Requires sin/cos.
    explicit T_SO3(const Vector3& axis, FT angle) {
        FT half = angle / FT(2);
        FT s    = K::sin(half);
        FT c    = K::cos(half);
        // Fold the w >= 0 convention into the two scalars: cheaper than letting
        // canonicalize() negate the four coefficients afterwards, and it keeps the
        // unit norm exact. canonicalize() is still called, to cover a degenerate axis.
        const FT sgn = (c < FT(0)) ? FT(-1) : FT(1);
        c *= sgn;
        s *= sgn;
        Vector3 u = axis.normalized();
        m_quaternion = Quaternion(c, s * u.x(), s * u.y(), s * u.z());
        canonicalize();
    }

    /// \brief Shortest rotation mapping \p from onto \p to (both nonzero). Requires sqrt.
    /// \details Built from the half-way vector \f$h = (f+t)/\|f+t\|\f$, which gives the
    /// half-angle form \f$q = (f \cdot h,\; f \times h)\f$ directly: unit by construction,
    /// and with \f$w \geq 0\f$ since \f$h\f$ bisects \f$f\f$ and \f$t\f$.
    /// \note The branch is decided on \f$\|f+t\|\f$ rather than on \f$1 + f \cdot t\f$.
    /// Both vanish together as the vectors approach antiparallel, but the first carries an
    /// absolute error of order \c epsilon() and so stays far above its own noise floor,
    /// whereas the second *is* the cancelled quantity: testing it against \c epsilon()
    /// means deciding on pure rounding noise, and the general branch is then taken with a
    /// \f$1 + f \cdot t\f$ that has lost all its significant digits.
    /// \note Near antiparallel the axis is genuinely not determined by the data: \p from
    /// and \p to carry only \c epsilon() of absolute precision, so an axis accurate to
    /// better than \f$\sqrt{\varepsilon}\f$ cannot be recovered by any method. Below that
    /// threshold any orthogonal axis is as good as another, and switching to one bounds
    /// the error by \f$\sqrt{\varepsilon}\f$ -- the optimum over all thresholds.
    explicit T_SO3(const Vector3& from, const Vector3& to) {
        Vector3 f = from.normalized();
        Vector3 t = to.normalized();
        Vector3 h  = f + t;
        FT  hn = h.norm();
        // (Near-)antiparallel: pick any orthogonal axis, rotate by pi.
        if (hn <= K::sqrt(K::epsilon())) {
            Vector3 axis = f.unitOrthogonal();   // Eigen helper
            m_quaternion = Quaternion(FT(0), axis.x(), axis.y(), axis.z());
        } else {
            h /= hn;
            Vector3 c = f.cross(h);
            m_quaternion = Quaternion(f.dot(h), c.x(), c.y(), c.z());
        }
        canonicalize();
    }

    /// Construct from Euler angles (ZYX convention: yaw → pitch → roll). Requires sin/cos.
    static T_SO3 from_euler(FT roll, FT pitch, FT yaw) {
        T_SO3 Rx({FT(1), FT(0), FT(0)}, roll);
        T_SO3 Ry({FT(0), FT(1), FT(0)}, pitch);
        T_SO3 Rz({FT(0), FT(0), FT(1)}, yaw);
        return Rz * Ry * Rx;
    }

    /// Identity rotation (named constructor form).
    static T_SO3 identity() { return T_SO3(); }


    //! @}
    //! \name Accessors
    //! @{

    /// Returns the underlying unit quaternion.
    const Quaternion& quaternion() const { return m_quaternion; }

    /// Returns the \f$3\times3\f$ rotation matrix.
    Matrix3 matrix() const { return m_quaternion.toRotationMatrix(); }

    /// Returns the angle associated to the rotation, given by \f$q = (cos(\theta/2), sin(\theta/2)\times x, sin(\theta/2)\times y, sin(\theta/2)\times z)\f$
    FT angle() const {
        FT w = K::abs(m_quaternion.w());
        return FT(2) * K::atan2(m_quaternion.vec().norm(), w);
    }

    /// \brief Geodesic distance on \f$SO(3)\f$: the angle of \f$R_A^{-1} R_B\f$, in \f$[0, \pi]\f$.
    /// \details The distance of the bi-invariant metric, i.e. the length of the shortest rotation
    /// taking \p RA to \p RB. It is a genuine metric -- symmetric, zero only on equal rotations,
    /// and satisfying the triangle inequality -- and bi-invariant:
    /// \f$d(QR_A, QR_B) = d(R_AQ, R_BQ) = d(R_A, R_B)\f$.
    ///
    /// Computed from \f$q = q_A^{*} q_B\f$ as \f$2\arctan(\|\vec q\|, |q_w|)\f$ rather than from
    /// \f$2\arccos|q_A \cdot q_B|\f$. The two are equal in exact arithmetic, but the arccosine
    /// form is unusable in floating point: its argument reaches 1 with a derivative that blows
    /// up, costing half the significant digits near the diagonal -- an absolute error of
    /// \f$10^{-8}\f$ on rotations \f$10^{-10}\f$ apart -- and rounding pushes \f$|q_A \cdot q_B|\f$
    /// just above 1 often enough that \c acos returns NaN on a rotation compared with itself.
    /// The arctangent form has neither defect, and is exact at 0.
    static FT distance(const T_SO3<K>& RA, const T_SO3<K>& RB) {
        const Quaternion q = RA.m_quaternion.conjugate() * RB.m_quaternion;
        return FT(2) * K::atan2(q.vec().norm(), K::abs(q.w()));
    }

    /// \copybrief distance
    /// \deprecated Former name of distance(); kept for the callers that read it as an angle.
    static FT angle(const T_SO3<K>& RA, const T_SO3<K>& RB) { return distance(RA, RB); }

    //! @}
    //! \name Group structure and group action
    //! @{

    /// Group composition: \f$R_1 \cdot R_2\f$.
    T_SO3 operator*(const T_SO3& other) const {
        return T_SO3(m_quaternion * other.m_quaternion);
    }

    /// Group inverse \f$R^{-1} = R^T\f$ (quaternion conjugate).
    T_SO3 inverse() const {
        return T_SO3(m_quaternion.conjugate());
    }

    /// Apply rotation to a 3-vector: \f$R \cdot v\f$.
    Vector3 act_on(const Vector3& v) const { return m_quaternion * v; }  // Eigen overloads this for Quaternion * Vector3

    /// Apply rotation to a 3-vector: \f$R \cdot v\f$.
    Vector3 operator*(const Vector3& v) const { return act_on(v); }

    /// Renormalize the quaternion in place (counters floating-point drift).
    void normalize() { m_quaternion.normalize(); }

    

    //! @}
    //! \name Predicates for tests
    //! @{

    /// \brief Returns true if \c *this and \c other represent the same rotation within \c epsilon().
    /// Accounts for the double cover (\f$q\f$ and \f$-q\f$ are equivalent).
    bool is_approx(const T_SO3& other, FT eps=K::epsilon()) const {
        FT d = K::abs(m_quaternion.dot(other.m_quaternion));
        return (FT(1) - d) <= eps;
    }

    /// Returns true if this is (approximately) the identity rotation.
    bool is_identity(FT eps = K::epsilon()) const {
        FT w = K::abs(m_quaternion.w());
        return (FT(1) - w) <= eps
            && K::abs(m_quaternion.x()) <= eps
            && K::abs(m_quaternion.y()) <= eps
            && K::abs(m_quaternion.z()) <= eps;
    }

    //! @}
};

} // namespace SBL::GT

#endif