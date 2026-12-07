#ifndef GEOMETRY_MOTION_MOTION_BASE_H
#define GEOMETRY_MOTION_MOTION_BASE_H

#include "Lie_kernel.hpp"
#include "se3_algebra.hpp"
#include "SE3.hpp"

#include <typeinfo>

/**  \file Motion_base.hpp
     \brief Abstract base for the one-parameter families of rigid motions of the package.
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 3\n
     <b>Dependency list</b>: Lie_kernel.hpp, se3_algebra.hpp, SE3.hpp\n
*/

namespace SBL::GT {

/**
 *  \sbl_add_package_main_class{Lie_group_interpolation, T_Motion_base,
   Abstract base for a one-parameter family of rigid motions \f$G : [0\,1] \to \mathrm{SE}(3)\f$., }
 *
 * \details A concrete subclass defines one interpolation strategy between two
 * endpoints \f$G(0) = G_0\f$ and \f$G(1) = G_1\f$. The interface provides
 * evaluation at time \f$t\f$, the total angle swept, and the conservative bounds
 * consumed by continuous collision detection.
 *
 * Some motion bounds are computed : \
 * \li motion_bound() giving an upper bound on how much a point on a ball \eql{(p, r)} travels under this motion
 * \li \c motion_bound_relative() giving an upper bound on how much \eql{|X_B(t) - X_A(t|} varies, for 
 * given motions \eql{A} and \eql{B} and for any points in balls \eql{(C_A, r_A)} and \eql{(C_B, r_B)}, each following its
 * corresponding motion.
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 * \tparam TransformT the group element returned by at(), start() and end().
 *         Defaults to T_SE3, use T_Poses3 for a motion valued in the group of poses.
 *
 * \sa T_Screw_motion, T_Linear_motion, T_Linear_SE3_motion, T_Linear_poses_motion
 */
template <LieKernel K, typename TransformT = T_SE3<K>>
class T_Motion_base {
public:
    using Kernel     = K;
    using FT     = typename K::FT;
    using Vector3    = typename K::Vector3;

    using Transform  = TransformT;
    using SE3Algebra = T_se3<K>;
    using SO3Group   = T_SO3<K>;
    using SE3Group   = T_SE3<K>;

    virtual ~T_Motion_base() = default;

    //! \name Evaluation
    //! @{

    /// Evaluate \f$G(t)\f$.
    virtual Transform at(FT t) const = 0;

    /// \c motion.get_transform(t) is equivalent to \c motion.at(t).
    Transform get_transform(FT t) const { return at(t); }

    /// \c motion(t) is equivalent to \c motion.at(t).
    Transform operator()(FT t) const { return at(t); }

    /// Starting pose \f$G(0)\f$.
    virtual Transform start() const = 0;

    /// Ending pose \f$G(1)\f$.
    virtual Transform end() const = 0;

    //! @}
    //! \name Kinematics
    //! @{

    /// Total rotation angle swept by the motion, in radians.
    virtual FT get_angle() const = 0;

    //! @}
    //! \name Bounds for continuous collision detection
    //! @{

    /// \brief Upper bound on the distance travelled by any point of the ball
    /// of centre \p p and radius \p r carried by this motion.
    /// \param p center of the ball
    /// \param r radius of the ball
    virtual FT motion_bound(const Vector3& p, FT r) const = 0;


    /// \brief Upper bound on \f$\mu\f$, the rate at which the gap between the ball (\p p, \p r)
    /// of this body and the ball (\p other_p, \p other_r) of \p other can close: a Lipschitz
    /// constant for \f$t \mapsto \mathrm{dist}\bigl(A(t), B(t)\bigr)\f$.
    ///
    /// \details This is the \f$\mu\f$ continuous collision detection prunes with. From
    /// \f$|\mathrm{dist}(t) - \mathrm{dist}(s)| \leq |t-s|\,\mu\f$, a contact at some
    /// \f$t \in [t_0, t_1]\f$ would need the gap to vanish from both ends at once,
    /// \f$d_0 \leq (t - t_0)\,\mu\f$ and \f$d_1 \leq (t_1 - t)\,\mu\f$, hence
    /// \f$d_0 + d_1 \leq (t_1 - t_0)\,\mu\f$: the pair is collision-free over \f$[t_0, t_1]\f$
    /// as soon as that fails. Reading \f$\mu\f$ as a rate is licensed by the scaling law above.
    ///
    /// Generally, the bound formula is separated in three parts : two independent parts and one coupled.
    /// The distinction is done so that each part can be cached efficiently in CCD algorithms.
    /// \f[
    ///   \mu \;=\; \underbrace{\text{indep}(A) + \text{indep}(B)}_{\text{per BVH node}}
    ///          \;+\; \underbrace{\text{coupled}(A, B)}_{\text{per body pair}} ,
    /// \f]
    /// Thus the only effort in subclasses is to implement relative_bound_independent_part() and relative_bound_coupled_part()  
    ///
    /// Not optimized when the Motion type of this* and of other are different. In this case, 
    /// it returns the sum of both motion_bound().
    /// \warning All terms should be homogeneous in time: the restriction of the bound \eql{b} to the interval
    /// \eql{[t_a; t_b]} is then equal to \eql{(t_b-t_a)\times b}. The CCD algorithms use these bounds this way. 
    FT motion_bound_relative(const Vector3& p, FT r,
                                 const T_Motion_base& other,
                                 const Vector3& other_p, FT other_r) const {
        if (typeid(*this) != typeid(other))
            return motion_bound(p, r) + other.motion_bound(other_p, other_r);

        return relative_bound_independent_part(p, r)
             + other.relative_bound_independent_part(other_p, other_r)
             + relative_bound_coupled_part(other);
    }

    /// The mathematical part of motion_bound_relative() due to this body alone.
    virtual FT relative_bound_independent_part(const Vector3& p, FT r) const {
        return motion_bound(p, r);
    }

    /// The mathematical part of motion_bound_relative() due to the pair of motions. 
    /// \pre Motions should be of same type.
    virtual FT relative_bound_coupled_part(const T_Motion_base& other) const = 0;

    /// The mathematical part of motion_bound_relative() due to the pair \c (this*,obstacle)
    virtual FT relative_bound_coupled_part() const = 0;

    //! @}
};

} // namespace SBL::GT

#endif // GEOMETRY_MOTION_MOTION_BASE_H
