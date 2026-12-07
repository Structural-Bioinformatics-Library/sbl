#ifndef GEOMETRY_ALGEBRA_T_so3_H
#define GEOMETRY_ALGEBRA_T_so3_H

#include "Lie_kernel.hpp"

/**  \file so3_algebra.hpp
     \brief Lie algebra associated to the Lie group SO3.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 1\n
     <b>Dependency list</b>: Lie_kernel.hpp\n
*/


namespace SBL::GT {

/**
 *  \sbl_add_package_main_class{Lie_group_interpolation, T_so3,
   Element of the Lie algebra \f$\mathfrak{so}(3)\f$\, the tangent space of SO(3) at the identity., }
 *
 * \details An element of so(3) is represented with the angle-axis vector representation
 * \eql{\omega = \theta * \vec u}. The exponential map \eql{\exp(t\omega)} gives
 * the rotation of same axis and angle t*theta. 
 * An element is stored as a 3-vector. The corresponding skew-symmetric matrix is
 * obtained via the \em hat map.
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 *
 * \sa T_SO3, exp(const T_so3<K>&), log(const T_SO3<K>&)
 */

template <LieKernel K>
class T_so3 {
public:
    using FT     = typename K::FT;
    using Vector3    = typename K::Vector3;
    using Matrix3    = typename K::Matrix3;

private:
    Vector3 m_omega;   // the "axis - angle" vector, whose norm is the rotation angle

public:
    //! \name Constructors
    //! @{

    /// Identity (zero rotation).
    T_so3() : m_omega(Vector3::Zero()) {}

    /// Construct from axis-angle vector \f$\omega\f$ directly.
    explicit T_so3(const Vector3& omega) : m_omega(omega) {}

    /// Construct from three scalar components.
    explicit T_so3(FT wx, FT wy, FT wz) : m_omega(wx, wy, wz) {}

    /// \brief Construct from an axis (need not be unit) and an angle (radians).
    explicit T_so3(const Vector3& axis, FT angle) : m_omega(angle * axis.normalized()) {}
    
    /// Zero element of the algebra.
    static T_so3 zero() { return T_so3(); }

    //! @}
    //! \name Accessors
    //! @{

    /// Return the axis-angle vector \f$\omega\f$.
    const Vector3& omega() const { return m_omega; }
    /// Return the axis-angle vector \f$\omega\f$.
    Vector3&       omega()       { return m_omega; }

    /// \brief Skew-matrix associated to omega
    /// \details Hat map \f$\hat{\cdot} : \mathbb{R}^3 \to \mathfrak{so}(3)\f$,
    /// returning the \f$3\times3\f$ skew-symmetric matrix associated to \f$\omega\f$.
    Matrix3 hat() const {
        Matrix3 W;
        const FT z(0);
        W <<       z, -m_omega.z(),  m_omega.y(),
             m_omega.z(),       z, -m_omega.x(),
            -m_omega.y(),  m_omega.x(),       z;
        return W;
    }

    /// \brief Skew-matrix to angle-axis vector
    /// \details Vee map \f$\vee : \mathfrak{so}(3) \to \mathbb{R}^3\f$, the inverse of hat().
    /// Reads the three independent entries of a skew-symmetric matrix.
    static T_so3 vee(const Matrix3& W) {
        // Reads the three independent entries; assumes W is skew.
        // No symmetry check by default — add an assertion if you want one.
        return T_so3(Vector3(W(2,1), W(0,2), W(1,0)));
    }

    /// Rotation angle \f$\|\omega\|\f$.
    FT angle() const { return m_omega.norm(); }

    /// Squared magnitude \f$\|\omega\|^2\f$.
    FT squared_norm() const { return m_omega.squaredNorm(); }

    //! @}
    //! \name Vector-space operations (so(3) is a real vector space)
    //! @{

    T_so3 operator+(const T_so3& other) const { return T_so3(m_omega + other.m_omega); }
    T_so3 operator-(const T_so3& other) const { return T_so3(m_omega - other.m_omega); }
    T_so3 operator-() const                 { return T_so3(-m_omega); }

    T_so3& operator+=(const T_so3& other) { m_omega += other.m_omega; return *this; }
    T_so3& operator-=(const T_so3& other) { m_omega -= other.m_omega; return *this; }

    /// FT multiplication
    T_so3 operator*(FT s) const { return T_so3(s * m_omega); }

    /// Infinitesimal action on a point: \f$\omega \times p\f$ (body angular velocity cross position).
    Vector3 act_on(const Vector3& p) const{ return m_omega.cross(p); }

    /// Lie bracket \f$[\xi, \eta] = \omega_\xi \times \omega_\eta\f$. Algebraic.
    T_so3 bracket(const T_so3& other) const { return T_so3(m_omega.cross(other.m_omega)); }

    //! @}
    //! \name Predicates for tests
    //! @{

    /// Returns true if the rotation is (approximately) zero.
    bool is_zero() const {
        FT eps = K::epsilon();
        return K::abs(m_omega.x()) <= eps
            && K::abs(m_omega.y()) <= eps
            && K::abs(m_omega.z()) <= eps;
    }

    /// Returns true if \c *this and \c other represent the same rotation within \c epsilon().
    bool is_approx(const T_so3& other) const {
        return (m_omega - other.m_omega).squaredNorm() <= K::epsilon() * K::epsilon();
    }

    //! @}
};

/// \ingroup Lie_group_interpolation-ref-manual
/// \relates T_so3
/// \brief Left scalar multiplication: \f$s \cdot \xi\f$.
template <LieKernel K>
T_so3<K> operator*(typename K::FT s, const T_so3<K>& xi) {
    return xi * s;
}



} // namespace SBL::GT

#endif // GEOMETRY_GROUP_T_so3_H