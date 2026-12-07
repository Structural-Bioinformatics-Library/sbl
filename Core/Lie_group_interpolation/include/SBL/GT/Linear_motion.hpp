#ifndef GEOMETRY_MOTION_LINEAR_MOTION_H
#define GEOMETRY_MOTION_LINEAR_MOTION_H

#include "Motion_base.hpp"
#include "Poses3.hpp"
#include "Log.hpp"

/**  \file Linear_motion.hpp
     \brief Decoupled \f$\mathrm{SO}(3) \times \mathbb{R}^3\f$ motion between two endpoints: 
     geodesic on the rotation, straight line on the translation.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 4\n
     <b>Dependency list</b>: Motion_base.hpp, Poses3.hpp, Log.hpp\n
*/

namespace SBL::GT {

/**
 *  \sbl_add_package_main_class{Lie_group_interpolation, T_Linear_motion,
   Decoupled motion between two endpoints: \f$\mathrm{SO}(3)\f$ geodesic on the rotation\, straight line on the translation., }
 *
 * \details The two degrees of freedom are interpolated independently:
 * \f[
 *   G(t) = \bigl(\mathrm{slerp}(R_0, R_1, t),\; T_0 + t\,(T_1 - T_0)\bigr).
 * \f]
 * This curve is exactly the geodesic of the direct product group
 * \f$\mathrm{SO}(3) \times \mathbb{R}^3\f$ when using the distance implemented in T_Poses3. It is the
 * intuitive "interpolate between two poses" of robotics. By contrast
 * T_Screw_motion couples the two factors, and every body point traces a helix.
 *
 * The curve itself does not depend on \c TransformT: only the group law carried
 * by the returned type does, which matters to a caller that composes or inverts
 * the results. The aliases T_Linear_SE3_motion and T_Linear_poses_motion select the
 * two cases.
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 * \tparam TransformT the group element returned by at(), start() and end()
 *
 * \sa T_Screw_motion, T_Motion_base, T_SE3, T_Poses3
 */
template <LieKernel K, typename TransformT = T_SE3<K>>
class T_Linear_motion : public T_Motion_base<K, TransformT>
{
public:
    using Base       = T_Motion_base<K, TransformT>;
    using FT     = typename Base::FT;
    using Vector3    = typename Base::Vector3;
    using Transform  = typename Base::Transform;
    using SO3Group   = typename Base::SO3Group;
    using SE3Group   = TransformT;
    using SE3Algebra = typename Base::SE3Algebra;
    using Quaternion = typename K::Quaternion;



private:
    Transform  m_G0;
    Quaternion m_q0, m_q1;   // cached endpoint orientations
    FT     m_angle;      // cached total rotation angle
    Vector3    m_dt;         // cached translational delta t1 - t0

public:
    //! \name Constructors
    //! @{

    /// Construct the linear motion from \p G0 to \p G1.
    T_Linear_motion(const Transform& G0, const Transform& G1)
        : m_G0(G0)
        , m_q0(G0.quaternion())
        , m_q1(G1.quaternion())
        , m_dt(G1.translation() - G0.translation())
    {
        Quaternion q = m_q1 * m_q0.conjugate();
        m_angle = FT(2) * K::atan2(q.vec().norm(), K::abs(q.w()));
    }

    //! @}
    //! \name Evaluation
    //! @{

    /// \brief Evaluate \f$G(t)\f$, with \c slerp for rotational part and linear interpolation for translational part.
    Transform at(FT t) const override {
        if (t == FT(0))
            return m_G0;
        Quaternion q  = m_q0.slerp(t, m_q1);
        Vector3    tr = m_G0.translation() + t * m_dt;
        return Transform(T_SO3<K>(q), tr);
    }

    /// Starting pose \f$G(0)\f$.
    Transform start() const override { return m_G0; }

    /// Ending pose \f$G(1)\f$.
    Transform end() const override { return at(FT(1)); }

    //! @}
    //! \name Kinematics
    //! @{

    /// Total rotation angle between the two endpoint orientations. Pre-computed in constructor with quaternions.
    FT get_angle() const override { return m_angle; }

    //! @}
    //! \name Bounds for continuous collision detection
    //! @{

    /// Motion bound
    FT motion_bound(const Vector3& p, FT r) const override{
        return get_angle()*(p.norm() + r) + m_dt.norm();
    }

    /// \brief The share of motion_bound_relative() due to this body alone, the rotational part.
    /// \details The formula for the relative bound is
    /// \eql{\theta_A(\|p_A\| + r_A) + \theta_B(\|p_B\| + r_B) + |\Delta_B - \Delta_A|}. This method implements the first term.
    FT relative_bound_independent_part(const Vector3& p, FT r) const override {
        return get_angle()*(p.norm() + r);
    }

    /// \brief The part due to the pair, exactly \f$\|\Delta_A - \Delta_B\|\f$.
    /// \details The formula for the relative bound is
    /// \eql{\theta_A(\|p_A\| + r_A) + \theta_B(\|p_B\| + r_B) + |\Delta_B - \Delta_A|}. 
    /// This method implements the last term.
    FT relative_bound_coupled_part(const Base& other) const override {
        return (m_dt - static_cast<const T_Linear_motion&>(other).m_dt).norm();
    }

    /// The part due to the pair when the other is an obstacle, hence simply \f$\|T_1 - T_0\|\f$.
    FT relative_bound_coupled_part() const override { return m_dt.norm(); }

    //! @}
};

/// Linear motion valued in \f$\mathrm{SE}(3)\f$.
template <LieKernel K>
using T_Linear_SE3_motion = T_Linear_motion<K, T_SE3<K>>;

/// Linear motion valued in the group of poses \f$\mathrm{SO}(3) \times \mathbb{R}^3\f$.
template <LieKernel K>
using T_Linear_poses_motion = T_Linear_motion<K, T_Poses3<K>>;

} // namespace SBL::GT

#endif // GEOMETRY_MOTION_LINEAR_MOTION_H
