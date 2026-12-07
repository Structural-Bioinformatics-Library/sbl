#ifndef GEOMETRY_MOTION_SCREW_MOTION_H
#define GEOMETRY_MOTION_SCREW_MOTION_H

#include "Motion_base.hpp"
#include "Exp.hpp"
#include "Log.hpp"

/**  \file Screw_motion.hpp
     \brief Screw motion: the geodesic of SE(3) between two rigid placements.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 4\n
     <b>Dependency list</b>: Motion_base.hpp, Exp.hpp, Log.hpp\n
*/

namespace SBL::GT {

/**
 *  \sbl_add_package_main_class{Lie_group_interpolation, T_Screw_motion,
   Motion from \f$G_0\f$ to \f$G_1\f$ given by the Lie exponential map., }
 *
 * \details The geodesic of \f$\mathrm{SE}(3)\f$, parametrized as
 * \f[
 *   G(t) = \exp(t\,\xi)\, G_0, \qquad
 *   \xi = \log(G_1 G_0^{-1}) \in \mathfrak{se}(3).
 * \f]
 * The body twist \f$\xi\f$ is constant in time. Every point of the body traces
 * a helix in space, or a straight line when the motion is a pure translation.
 * By contrast T_Linear_motion interpolates rotation and translation separately.
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 *
 * \sa T_Linear_motion, T_Motion_base, exp(const T_se3<K>&), log(const T_SE3<K>&)
 */
template <LieKernel K>
class T_Screw_motion : public T_Motion_base<K>
{
public:

    using Base       = T_Motion_base<K>;
    using FT     = typename Base::FT;
    using Vector3    = typename Base::Vector3;
    using Transform  = typename Base::Transform;
    using SO3Group   = typename Base::SO3Group;
    using SE3Group   = typename Base::SE3Group;
    using SE3Algebra = typename Base::SE3Algebra;
    using Quaternion = typename K::Quaternion;


private:
    T_SE3<K>   m_G0;
    SE3Algebra m_xi;   // cached body twist: G(t) = exp(t xi) * G0

    static FT square(FT x) { return x * x; }

    /// Below this angle the motion is treated as a pure translation.
    static FT pure_translation_threshold() { return FT(1e-6); }

public:
    //! \name Constructors
    //! @{

    /// Construct the screw motion from \p G0 to \p G1.
    T_Screw_motion(const T_SE3<K>& G0, const T_SE3<K>& G1)
        : m_G0(G0), m_xi(log(G1 * G0.inverse())) {}

    //! @}
    //! \name Evaluation
    //! @{

    /// \brief Evaluate \f$G(t) = \exp(t\,\xi)\,G_0\f$.
    Transform at(FT t) const override {
        return (t == FT(0)) ? m_G0 : exp(m_xi * t) * m_G0;
    }

    /// Starting pose \f$G(0) = G_0\f$.
    Transform start() const override { return m_G0; }

    /// Ending pose \f$G(1) = G_1\f$.
    Transform end() const override { return at(FT(1)); }

    //! @}
    //! \name Kinematics
    //! @{

    /// Total rotation angle \f$\|\omega\|\f$ of the underlying twist.
    FT get_angle() const override { return m_xi.angle(); }

    /// Return the constant body twist; the screw axis and the pitch are encoded in \f$\xi\f$.
    const SE3Algebra& twist() const { return m_xi; }

    //! @}
    //! \name Bounds for continuous collision detection
    //! @{

    /// \brief Upper bound on the distance travelled by any point of the ball (\p p, \p r).
    /// \details Overrides the sum of the two parts: along a helix rotation and translation are
    /// not independent. Writing \f$C = G_0\,p\f$ for the centre in world coordinates at
    /// \f$t = 0\f$, \f$\theta = \|\omega\|\f$, and \f$v_\parallel, v_\perp\f$ for the components
    /// of \f$v\f$ along and across the screw axis,
    /// \f[
    ///   \mu(p, r) \;=\; \sqrt{\bigl(\|\omega \times C + v_\perp\| + r\,\theta\bigr)^{2}
    ///                          \;+\; \|v_\parallel\|^{2}}.
    /// \f]
    /// The spatial velocity field is \f$\dot X = \omega \times X + v\f$. Along the axis it
    /// reduces to the constant \f$v_\parallel\f$, so the axial displacement over \f$[0,1]\f$ is
    /// \f$\|v_\parallel\|\f$. Across the axis, \f$\|\omega \times X + v_\perp\|
    /// = \theta \, d(X, \text{axis})\f$ stays constant along each helix, so the arc swept over
    /// \f$[0,1]\f$ is \f$\|\omega \times C + v_\perp\|\f$; a point of the ball lies within
    /// \f$r\f$ of the centre, hence within \f$r\theta\f$ of that speed. The two displacements
    /// are orthogonal, whence Pythagoras.
    FT motion_bound(const Vector3& p, FT r) const override {
        const Vector3 C = m_G0.act_on(p);
        const Vector3 v = m_xi.v();

        if (m_xi.angle() < pure_translation_threshold())
            return v.norm();

        const Vector3 omega   = m_xi.omega().omega();
        const Vector3 v_omega = omega.dot(v) / omega.squaredNorm() * omega;
        const Vector3 v_perp  = v - v_omega;
        return K::sqrt( square((omega.cross(C) + v_perp).norm() + r * m_xi.angle())
                      + v_omega.squaredNorm() );
    }

    /// \brief The share of motion_bound_relative() due to the body alone
    /// \details Given two screw "helix" motions \eql{A} and \eql{B}, and two balls \eql{(C_A, r_A)} and \eql{(C_B, r_B)},
    /// this method gives a bound on the maximum across all points of balls and all times of \eql{\frac{d\|D(t)\|}{dt}}, 
    /// where \eql{D(t) = \|X_A(t) - X_B(t)\|}.
    /// Simply the bound is divided in two parts, one for each ball, and is equal to
    /// A.motion_bound() + B.motion_bound() 
    FT relative_bound_independent_part(const Vector3& p, FT r) const override {  return motion_bound(p, r); }

    /// \brief The share of motion_bound_relative() due to the pair: 0. 
    /// \sa relative_bound_independent_part().
    FT relative_bound_coupled_part(const Base& /*other*/) const override { return FT(0); }

    /// \brief The share of motion_bound_relative() due to a pair with obstacle: 0
    FT relative_bound_coupled_part() const override { return FT(0); }

    //! @}
};

} // namespace SBL::GT

#endif // GEOMETRY_MOTION_SCREW_MOTION_H
