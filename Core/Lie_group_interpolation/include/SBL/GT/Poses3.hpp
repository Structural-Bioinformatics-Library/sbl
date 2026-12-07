#ifndef GEOMETRY_GROUP_POSES_H
#define GEOMETRY_GROUP_POSES_H

#include "Lie_kernel.hpp"
#include <SBL/GT/SO3.hpp>

/**  \file Poses3.hpp
     \brief Implementation of the group of poses SO3 x R3 and the group action.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 2\n
     <b>Dependency list</b>: Lie_kernel.hpp, SO3.hpp\n
*/

namespace SBL::GT {

/**
 \sbl_add_package_main_class{ Lie_group_interpolation, T_Poses3,
   Implementation of the group of poses SO3 x R3 and the group action., }
 
  \details A pose is stored as a pair \f$(R, t)\f$ where \f$R \in \mathrm{SO}(3)\f$
  is the rotation and \f$t \in \mathbb{R}^3\f$ is the translation with respect to the origin. 
  The composition follows \f$(R_1, t_1)(R_2, t_2) = (R_1 R_2,\; t_1 + t_2)\f$.
  It's a different class from T_SE3 because of this. It also brings a squared distance
  and is related to the dot product introduced in the algebra T_se3

  \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
  
  \sa T_SE3, T_SO3
 */
template <LieKernel K>
class T_Poses3 {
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
    T_Poses3() : m_rotation(), m_translation(Vector3::Zero()) {}

    /// Construct from a rotation and a translation.
    explicit T_Poses3(const T_SO3<K>& R, const Vector3& t) : m_rotation(R), m_translation(t) {}

    /// Construct from a rotation only (zero translation).
    explicit T_Poses3(const T_SO3<K>& R) : m_rotation(R), m_translation(Vector3::Zero()) {}

    /// Construct from a translation only (identity rotation).
    explicit T_Poses3(const Vector3& t) : m_rotation(), m_translation(t) {}

    /// Construct from a quaternion and a translation.
    explicit T_Poses3(const Quaternion& q, const Vector3& t) : m_rotation(q), m_translation(t) {}

    /// Construct from a \f$4\times4\f$ homogeneous matrix. Top-left \f$3\times3\f$ must be a rotation.
    explicit T_Poses3(const Matrix4& M)
        : m_rotation(Matrix3(M.template block<3,3>(0,0))) , m_translation(M.template block<3,1>(0,3)) {}

    /// Construct from axis-angle rotation plus a translation vector. Requires sin/cos.
    explicit T_Poses3(const Vector3& axis, FT angle, const Vector3& translation) : m_rotation(axis, angle), m_translation(translation) {}

    /// \brief Construct the pose mapping frame A (center \p centerA, axes \p axisA) to frame B. 
    /// Formula is so that \c this maps pose A to pose B, so T * TA = TB 
    explicit T_Poses3(const Vector3& centerA, const Matrix3& axisA, const Vector3& centerB, const Matrix3& axisB) : m_rotation(axisB*axisA.transpose()), m_translation(centerB - centerA){}

    /// Construct the pose from origin and 0 rotation to given translation and quaternion (used e.g. in file reading)
    explicit T_Poses3(FT x, FT y, FT z, FT qx, FT qy, FT qz, FT qw) : m_rotation(Quaternion(qw, qx, qy, qz)), m_translation(x, y, z) {}

    /// Identity pose (named constructor form).
    static T_Poses3 identity() { return T_Poses3(); }

    /// Normalize quaternion -- but T_SO3 constructor already normalize the quaternion
    void normalize() { m_rotation.normalize(); }

    //! @}
    //! \name Accessors
    //! @{

    /// Return the rotational component.
    const T_SO3<K>&  rotation()    const { return m_rotation; }
    /// Return the translational component.
    const Vector3& translation() const { return m_translation; }
    /// Return the rotation as a quaternion.
    const Quaternion& quaternion() const { return m_rotation.quaternion(); }
    /// Set quaternion to a new_value
    void set_quaternion(const Quaternion& q) { m_rotation = T_SO3<K>(q);} 
    /// Set quaternion to a new_value
    void set_translation(const Vector3& translation) { m_translation = translation;} 

    //! @}
    //! \name Group operations and group action operators
    //! @{

    /// Group composition: \f$(R_1, t_1)(R_2, t_2) = (R_1 R_2,\; t_1 + t_2)\f$.
    T_Poses3 operator*(const T_Poses3& other) const {
        return T_Poses3(m_rotation * other.m_rotation, m_translation + other.m_translation);
    }

    /// Group inverse: \f$(R, t)^{-1} = (R^T,\; - t)\f$.
    T_Poses3 inverse() const { return T_Poses3(m_rotation.inverse(), -m_translation); }

    /// Apply rigid motion to a 3-point: \f$g \cdot p = R\,p + t\f$.
    Vector3 act_on(const Vector3& p) const { return m_rotation * p + m_translation; }
    
    /// Apply rigid motion to a 3-point: \f$g \cdot p = R\,p + t\f$.
    Vector3 operator*(const Vector3& p) const { return act_on(p); }

    //! @}
    //! \name Metric
    //! @{


    /// \brief Distance between \c *this and \c other whose square is \eql{\|T2-T1\|^2 + \theta^2} , \eql{theta} is the angle between the rotation.
    FT distance(const T_Poses3& other) const{
        return K::sqrt( squared_distance(other) );
    }

    /// \brief Distance between \c *this and \c other whose square is \eql{\|T2-T1\|^2 + r^2\theta^2} , 
    /// \eql{theta} is the angle between the rotation.
    FT distance(const T_Poses3& other, FT r) const{
        return K::sqrt( squared_distance(other) );
    }

    /// Squared distance skipping the sqrt
    FT squared_distance(const T_Poses3& other) const{
        FT theta = T_SO3<K>::angle(rotation(), other.rotation());
        return (translation() - other.translation()).squaredNorm() + theta*theta;
    }

    /// Squared distance skipping the sqrt
    FT squared_distance(const T_Poses3& other, FT r) const{
        FT rtheta = r * T_SO3<K>::angle(rotation(), other.rotation());
        return (translation() - other.translation()).squaredNorm() + rtheta*rtheta;
    }

    //! @}
    //! \name Predicates for tests
    //! @{

    /// Returns true if this is (approximately) the identity rigid motion.
    bool is_identity() const {
        FT eps = K::epsilon();
        return m_rotation.is_identity()
            && K::abs(m_translation.x()) <= eps
            && K::abs(m_translation.y()) <= eps
            && K::abs(m_translation.z()) <= eps;
    }

    /// Returns true if \c *this and \c other are approximately equal.
    bool is_approx(const T_Poses3& other) const {
        return m_rotation.is_approx(other.m_rotation)
            && (m_translation - other.m_translation).squaredNorm() <= K::epsilon() * K::epsilon();
    }

    //! @}
};

} // namespace SBL::GT

#endif