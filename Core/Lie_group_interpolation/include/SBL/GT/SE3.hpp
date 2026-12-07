#ifndef GEOMETRY_GROUP_SE3_H
#define GEOMETRY_GROUP_SE3_H

/**  \file SE3.hpp
     \brief Implementation of the group \eql{\SEn} and the group action.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 2\n
     <b>Dependency list</b>: Lie_kernel.hpp, SO3.hpp\n
*/

#include "Lie_kernel.hpp"
#include <SBL/GT/SO3.hpp>

namespace SBL::GT {

/**
   \sbl_add_package_main_class{Lie_group_interpolation, T_SE3,
    \eql{\SEn} group coded with quaternions, }
    \details \f$SE(3)\f$ coded with quaternions, gives multiplication and basic group actions. 
    The multiplication rule is \eql{(R_1, T_1)\cdot(R_2, T_2) = (R_1R_2, R_1T_2+T_1)}
    \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
    \sa T_SO3, T_Poses3, T_se3
*/

template <LieKernel K>
class T_SE3 {
public:
    using FT     = typename K::FT;
    using Vector3    = typename K::Vector3;
    using Matrix3    = typename K::Matrix3;
    using Matrix4    = typename K::Matrix4;
    using Quaternion = typename K::Quaternion;

private:
    T_SO3<K> m_rotation;
    Vector3 m_translation;

public:

    //! \name Constructors
    //! @{

    /// Identity (no rotation, no translation).
    T_SE3() : m_rotation(), m_translation(Vector3::Zero()) {}

    /// Construct from a rotation and a translation.
    explicit T_SE3(const T_SO3<K>& R, const Vector3& t) : m_rotation(R), m_translation(t) {}

    /// Construct from a rotation only (zero translation).
    explicit T_SE3(const T_SO3<K>& R) : m_rotation(R), m_translation(Vector3::Zero()) {}

    /// Construct from a translation only (identity rotation).
    explicit T_SE3(const Vector3& t) : m_rotation(), m_translation(t) {}

    /// Construct from a quaternion and a translation.
    explicit T_SE3(const Quaternion& q, const Vector3& t) : m_rotation(q), m_translation(t) {}

    /// Construct from a \f$4\times4\f$ homogeneous matrix. Top-left \f$3\times3\f$ must be a rotation.
    explicit T_SE3(const Matrix4& M) : m_rotation(Matrix3(M.template block<3,3>(0,0)))  , m_translation(M.template block<3,1>(0,3)) {}

    /// Construct from axis-angle rotation plus a translation vector. Requires sin/cos.
    explicit T_SE3(const Vector3& axis, FT angle, const Vector3& translation) : m_rotation(axis, angle), m_translation(translation) {}

    /// \brief Construct the rigid motion mapping frame A (center \p centerA, axes \p axisA) to frame B. 
    /// Formula is so that X in A is mapped as his position in B so \eql{TX = T_B T_A^{-1} X} 
    explicit T_SE3(const Vector3& centerA, const Matrix3& axisA, const Vector3& centerB, const Matrix3& axisB) : m_rotation(axisB*axisA.transpose()), m_translation(centerB - m_rotation*centerA){}

    /// Construct the rigid motion from origin and 0 rotation to given translation and quaternion (used e.g. in file reading)
    explicit T_SE3(FT x, FT y, FT z, FT qx, FT qy, FT qz, FT qw) : m_rotation(Quaternion(qw, qx, qy, qz)), m_translation(x, y, z) {}

    // Screw motion: rotation by `angle` plus translation of `pitch` along axis,
    // with axis passing through `center`. (Pitch here is the linear distance
    // per full revolution divided by 2*pi, times angle — i.e., the linear
    // displacement that occurs over the rotation by `angle`. Document your
    // exact convention.)
    /// Named constructor: screw motion with given \p center, \p axis, \p angle, and linear \p pitch.
    static T_SE3 screw(const Vector3& center, const Vector3& axis, FT angle, FT pitch) {
        T_SO3<K> R(axis, angle);
        Vector3 u = axis.normalized();
        Vector3 t = center - R.act_on(center) + pitch * u;
        return T_SE3(R, t);
    }

    /// Identity rigid motion (named constructor form).
    static T_SE3 identity() { return T_SE3(); }

    /// Normalize quaternion -- but T_SO3 constructor already normalize the quaternion
    void normalize() { m_rotation.normalize(); }
    
    //! @}
    //! \name Accessors
    //! @{

    /// Return the rotational component.
    const T_SO3<K>& rotation() const { return m_rotation; }
    /// Return the translational component.
    const Vector3& translation() const { return m_translation; }
    /// Return the rotation as a quaternion.
    const Quaternion& quaternion() const { return m_rotation.quaternion(); }
    /// Set quaternion to a new_value
    void set_quaternion(const Quaternion& q) { m_rotation = T_SO3<K>(q);} 
    /// Set translation to a new_value
    void set_translation(const Vector3& translation) { m_translation = translation;} 

    /// Return the \f$4\times4\f$ homogeneous matrix representation.
    Matrix4 matrix() const {
        Matrix4 M = Matrix4::Identity();
        M.template block<3,3>(0,0) = m_rotation.matrix();
        M.template block<3,1>(0,3) = m_translation;
        return M;
    }

    //! @}
    //! \name Group operations and group action operators
    //! @{

    /// Group composition: \f$(R_1, t_1)(R_2, t_2) = (R_1 R_2,\; R_1 t_2 + t_1)\f$.
    T_SE3 operator*(const T_SE3& other) const {
        return T_SE3(m_rotation * other.m_rotation, m_rotation * other.m_translation + m_translation);
    }

    /// Group inverse: \f$(R, t)^{-1} = (R^T,\; -R^T t)\f$.
    T_SE3 inverse() const {
        T_SO3<K> Rinv = m_rotation.inverse();
        return T_SE3(Rinv, -(Rinv * m_translation));
    }

    /// Apply rigid motion to a 3-point: \f$G \cdot p = R\,p + t\f$.
    Vector3 act_on(const Vector3& p) const { return m_rotation * p + m_translation; }

    /// Apply rigid motion to a 3-point: \f$G \cdot p = R\,p + t\f$.
    Vector3 operator*(const Vector3& p) const { return act_on(p); }

    
    //! @}
    //! \name Metric
    //! @{

    /// \brief Distance between \c *this and \c other with formula \eql{\|T_2-T_1\| + \theta} , 
    /// theta being the angle between the rotations. Careful, this distance is not bi-invariant with the Lie SE(3) group law.
    FT distance(const T_SE3& other) const{
        return (translation() - other.translation()).norm() + T_SO3<K>::angle( rotation() , other.rotation() );
    }

    /// \brief Distance between \c *this and \c other with formula \eql{\|T_2-T_1\| + r * \theta}.
    FT distance(const T_SE3& other, FT r) const{
        return (translation() - other.translation()).norm() + r * T_SO3<K>::angle( rotation() , other.rotation() );
    }

    //! @}
    //! \name Predicates for tests
    //! @{

    /// Returns true if this is (approximately) the identity rigid motion.
    bool is_identity(FT eps = K::epsilon()) const {
        return m_rotation.is_identity(eps)
            && K::abs(m_translation.x()) <= eps
            && K::abs(m_translation.y()) <= eps
            && K::abs(m_translation.z()) <= eps;
    }

    /// Returns true if \c *this and \c other are approximately equal.
    bool is_approx(const T_SE3& other, FT eps=K::epsilon()) const {
        return m_rotation.is_approx(other.m_rotation)
            && (m_translation - other.m_translation).squaredNorm() <= eps * eps;
    }

    //! @}
};

} // namespace SBL::GT

#endif
