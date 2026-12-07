#ifndef GEOMETRY_ALGEBRA_SE3_H
#define GEOMETRY_ALGEBRA_SE3_H

#include "Lie_kernel.hpp"
#include <SBL/GT/so3_algebra.hpp>

/**  \file se3_algebra.hpp
     \brief Lie algebra associated to the Lie group SE3.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 2\n
     <b>Dependency list</b>: Lie_kernel.hpp\n
*/

namespace SBL::GT {

/**
 *  \sbl_add_package_main_class{Lie_group_interpolation, T_se3,
   Element of the Lie algebra \f$\mathfrak{se}(3)\f$\, the tangent space of SE(3) at the identity (a.k.a. a \em twist)., }
 *
 * \details A twist is stored as a pair \f$(\omega, v)\f$ where \f$\omega \in \mathfrak{so}(3)\f$
 * is the angular part and \f$v \in \mathbb{R}^3\f$ is the linear part.
 * In matrix form (the \em hat map) this is the \f$4\times4\f$ matrix
 * \f[
 *   \hat{\xi} = \begin{pmatrix} \hat{\omega} & v \\ 0 & 0 \end{pmatrix}.
 * \f]
 * The 6-vector convention used throughout is \f$(\omega;\, v)\f$.
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations 
 *
 * \sa T_SE3, T_so3, exp(const T_se3<T>&), log(const T_SE3<T>&)
 */
template <LieKernel K>
class T_se3 {
public:
    using FT     = typename K::FT;
    using Vector3    = typename K::Vector3;
    using Vector6    = typename K::Vector6;
    using Matrix3    = typename K::Matrix3;
    using Matrix4    = typename K::Matrix4;

private:
    T_so3<K> m_omega;   // angular part (rotational velocity)
    Vector3 m_v;        // linear part (translational velocity)

public:

    //! \name Constructors
    //! @{

    /// Zero twist (identity tangent vector).
    T_se3() : m_omega(), m_v(Vector3::Zero()) {}

    /// Construct from angular part and linear part.
    explicit T_se3(const T_so3<K>& omega, const Vector3& v) : m_omega(omega), m_v(v) {}

    /// Construct from raw angular vector and linear vector.
    explicit T_se3(const Vector3& omega, const Vector3& v) : m_omega(omega), m_v(v) {}

    /// Construct from a 6-vector, convention \f$(\omega;\, v)\f$.
    explicit T_se3(const Vector6& xi) : m_omega(Vector3(xi[0], xi[1], xi[2])) , m_v (Vector3(xi[3], xi[4], xi[5])) {}

    /// Pure rotation twist (linear part is zero).
    static T_se3 from_rotation(const T_so3<K>& omega) { return T_se3(omega, Vector3::Zero()); }

    /// Pure translation twist (angular part is zero).
    static T_se3 from_translation(const Vector3& v) { return T_se3(T_so3<K>(), v); }

    /// Zero element of the algebra.
    static T_se3 zero() { return T_se3(); }

    //! @}
    //! \name Accessors
    //! @{

    /// Angular part \f$\omega \in \mathfrak{so}(3)\f$.
    const T_so3<K>&  omega() const { return m_omega; }
    T_so3<K>&        omega()       { return m_omega; }
    /// Linear part \f$v \in \mathbb{R}^3\f$.
    const Vector3& v() const     { return m_v; }
    Vector3&       v()           { return m_v; }
    /// Rotation angle \f$\|\omega\|\f$ in radians. Requires sqrt.
    FT     angle() const { return m_omega.angle();}

    /// Return the twist as a 6-vector \f$(\omega;\, v)\f$.
    Vector6 vector() const {
        Vector6 xi;
        xi << m_omega.omega(), m_v;
        return xi;
    }

    /// Hat map: returns the \f$4\times4\f$ matrix representation of the twist.
    Matrix4 hat() const {
        Matrix4 X = Matrix4::Zero();
        X.template block<3,3>(0,0) = m_omega.hat();
        X.template block<3,1>(0,3) = m_v;
        return X;
    }

    /// Vee map \f$\vee : \mathfrak{se}(3) \to \mathbb{R}^6\f$, the inverse of hat().
    static T_se3 vee(const Matrix4& X) {
        Vector3 omega(X(2,1), X(0,2), X(1,0));
        Vector3 v    (X(0,3), X(1,3), X(2,3));
        return T_se3<K>(omega, v);
    }

    /// Speed of a point \p P under the action of this twist: \f$\|\omega \times P + v\|\f$.
    FT speed(const Vector3& P) const {
        return (m_omega.act_on(P) + m_v).norm();
    }

    //! @}
    //! \name Vector-space operations (se(3) is a real vector space)
    //! @{

    T_se3 operator+(const T_se3& other) const { return T_se3(m_omega + other.m_omega, m_v + other.m_v); }
    T_se3 operator-(const T_se3& other) const { return T_se3(m_omega - other.m_omega, m_v - other.m_v); }
    T_se3 operator-() const { return T_se3(-m_omega, -m_v); }

    T_se3& operator+=(const T_se3& other) {
        m_omega += other.m_omega;
        m_v     += other.m_v;
        return *this;
    }
    T_se3& operator-=(const T_se3& other) {
        m_omega -= other.m_omega;
        m_v     -= other.m_v;
        return *this;
    }
    T_se3 operator*(FT s) const {
        return T_se3(m_omega * s, s * m_v);
    }

    /// Lie bracket \f$[\xi_1, \xi_2] = (\omega_1 \times \omega_2,\; \omega_1 \times v_2 - \omega_2 \times v_1)\f$.
    T_se3 bracket(const T_se3& other) const {
        Vector3 w_new = m_omega.omega().cross(other.m_omega.omega());
        Vector3 m_vnew = m_omega.omega().cross(other.m_v)
                      - other.m_omega.omega().cross(m_v);
        return T_se3(T_so3<K>(w_new), m_vnew);
    }

    //! @}
    //! \name se(3) as an euclidean vector space
    //! @{

    /// Implements the dot product \eql{\xi_1\cdot\xi_2 := v_1\cdot v_2 + r^2 \omega_1\cdot \omega_2}.
    FT dot(const T_se3& other, FT r) const{
        return m_v.dot(other.m_v) + r*r * m_omega.dot(other.m_omega);
    }

    //! @}
    //! \name Predicates tests
    //! @{

    /// Returns true if the twist is (approximately) zero.
    bool is_zero() const {
        FT eps = K::epsilon();
        return m_omega.is_zero()
            && K::abs(m_v.x()) <= eps
            && K::abs(m_v.y()) <= eps
            && K::abs(m_v.z()) <= eps;
    }

    /// Returns true if \c *this and \c other are approximately equal.
    bool is_approx(const T_se3& other) const {
        return m_omega.is_approx(other.m_omega)
            && (m_v - other.m_v).squaredNorm() <= K::epsilon() * K::epsilon();
    }

    //! @}
};

/// \ingroup Lie_group_interpolation-ref-manual
/// \relates T_se3
/// \brief Left scalar multiplication: \f$s \cdot \xi\f$.
template <LieKernel K>
T_se3<K> operator*(typename K::FT s, const T_se3<K>& xi) {
    return xi * s;
}



} // namespace SBL::GT

#endif // GEOMETRY_GROUP_SE3_H
