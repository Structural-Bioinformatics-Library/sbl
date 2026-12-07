#ifndef GEOMETRY_GROUP_LOG_H
#define GEOMETRY_GROUP_LOG_H

#include "Lie_kernel.hpp"
#include <SBL/GT/so3_algebra.hpp>
#include <SBL/GT/se3_algebra.hpp>
#include <SBL/GT/SO3.hpp>
#include <SBL/GT/SE3.hpp>


/**  \file Log.hpp
     \brief Logarithm maps from SE(3) and SO(3) to se(3) and so(3)
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 3\n
     <b>Dependency list</b>: SO3.hpp, SE3.hpp, se3_algebra.hpp, so3_algebra.hpp, Lie_kernel.hpp\n
*/

namespace SBL::GT {

/**
 * \ingroup Lie_group_interpolation-ref-manual
 * \brief Logarithmic map \f$\log : \mathrm{SO}(3) \to \mathfrak{so}(3)\f$.
 *
 * Given a unit quaternion \f$q = (w, x, y, z)\f$, returns the axis-angle
 * vector \f$\omega = \theta\,u\f$ with \f$\theta \in [0, \pi]\f$ chosen as
 * the "short way" representative (sign of \f$w\f$ is canonicalized to be
 * non-negative before computation).
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 * \param R A rotation in \f$\mathrm{SO}(3)\f$.
 * \return The principal logarithm in \f$\mathfrak{so}(3)\f$.
 *
 * \sa exp(const T_so3<K>&), T_SO3, T_so3
 */
template <LieKernel K>
T_so3<K> log(const T_SO3<K>& R) {
    using FT = typename K::FT;
    using Vector3 = typename K::Vector3;

    auto q = R.quaternion();
    FT w = q.w();
    Vector3 vec(q.x(), q.y(), q.z());

    // Choose the short-way representative: ensure w >= 0.
    if (w < FT(0)) {
        w   = -w;
        vec = -vec;
    }

    FT vec_norm_sq = vec.squaredNorm();
    

    // Near identity: theta is small, sin(theta/2) ~ theta/2, so
    //     omega = theta * vec / sin(theta/2)  ~  2 * vec  *  (1 + ...)
    // Use Taylor: omega = 2 * vec / w * (correction). At leading order,
    // and since w ~ 1 here, omega ~ 2 * vec is sufficient if vec_norm_sq
    // is below the threshold.
    if (vec_norm_sq <= K::epsilon()) {
        // 2*vec is the leading-order approximation; the next correction is
        // O(vec_norm_sq) which is below our tolerance.
        return T_so3<K>(FT(2) * vec);
    }

    FT vec_norm  = K::sqrt(vec_norm_sq);
    FT half_th   = K::atan2(vec_norm, w);   // in [0, pi/2]
    FT theta     = FT(2) * half_th;
    // omega = theta * (vec / vec_norm)
    FT k = theta / vec_norm;
    return T_so3<K>(k * vec);
}

/**
 * \ingroup Lie_group_interpolation-ref-manual
 * \brief Logarithmic map \f$\log : \mathrm{SE}(3) \to \mathfrak{se}(3)\f$.
 *
 * For \f$g = (R, t) \in \mathrm{SE}(3)\f$:
 * \f[
 *   \log(g) = \bigl(\log(R),\; V^{-1}(\omega)\,t\bigr)
 * \f]
 * where \f$\omega = \log(R)\f$ and \f$V^{-1}\f$ is the inverse left Jacobian
 * of SO(3). Taylor expansions are used near \f$\theta = 0\f$.
 *
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 * \param g   An element of \f$\mathrm{SE}(3)\f$.
 * \return    The principal logarithm in \f$\mathfrak{se}(3)\f$.
 *
 * \sa exp(const T_se3<K>&), T_SE3, T_se3
 */
template <LieKernel K>
T_se3<K> log(const T_SE3<K>& g) {
    using FT = typename K::FT;
    using Vector3 = typename K::Vector3;

    T_so3<K> omega = log(g.rotation());
    const Vector3& w = omega.omega();
    const Vector3& t = g.translation();
    FT theta_sq = w.squaredNorm();
    FT eps      = K::epsilon();

    // V^{-1} * t  =  t  -  (1/2) * (w x t)  +  coeff * (w x (w x t))
    Vector3 wxt   = w.cross(t);
    Vector3 wxwxt = w.cross(wxt);     // == w * (w.dot(t)) - theta_sq * t

    Vector3 v;
    if (theta_sq <= eps) {
        // V^{-1} ~ I - (1/2) hat(w) + (1/12) hat(w)^2
        v = t
          - (FT(1) / FT(2))  * wxt
          + (FT(1) / FT(12)) * wxwxt;
    } else {
        FT theta    = K::sqrt(theta_sq);
        FT half     = theta / FT(2);
        FT half_cot = half * K::cos(half) / K::sin(half);
        FT coeff    = (FT(1) - half_cot) / theta_sq;
        v = t
          - (FT(1) / FT(2)) * wxt
          + coeff * wxwxt;
    }

    return T_se3<K>(omega, v);
}

} // namespace SBL::GT

#endif
