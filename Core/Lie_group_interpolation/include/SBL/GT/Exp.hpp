#ifndef GEOMETRY_GROUP_EXP_H
#define GEOMETRY_GROUP_EXP_H

#include "Lie_kernel.hpp"
#include <SBL/GT/se3_algebra.hpp>
#include <SBL/GT/so3_algebra.hpp>
#include <SBL/GT/SE3.hpp>
#include <SBL/GT/SO3.hpp>

/**  \file Exp.hpp
     \brief Exponential maps mapping se(3) and so(3) to SE(3) and SO(3)
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 3\n
     <b>Dependency list</b>: SO3.hpp, SE3.hpp, se3_algebra.hpp, so3_algebra.hpp, Lie_kernel.hpp\n
*/

namespace SBL::GT {

/**
 * \ingroup Lie_group_interpolation-ref-manual
 * \brief Exponential map \f$\exp : \mathfrak{so}(3) \to \mathrm{SO}(3)\f$.
 *
 * \details Implements Rodrigues' formula in quaternion form:
 * \f[
 *   \exp(\omega) = \left(\cos\tfrac{\theta}{2},\;
 *                         \mathrm{sinc}\!\left(\tfrac{\theta}{2}\right)\tfrac{\omega}{2}\right)
 * \f]
 * where \f$\theta = \|\omega\|\f$. The sinc form is numerically stable near
 * \f$\theta = 0\f$ (Taylor-expanded below the epsilon threshold).
 *
 * \tparam K a model of SBL::GT::LieKernel
 * \param xi  An element of \f$\mathfrak{so}(3)\f$.
 * \return    The corresponding element of \f$\mathrm{SO}(3)\f$.
 *
 * \sa log(const T_SO3<K>&), T_so3, T_SO3
 */

template <LieKernel K>
T_SO3<K> exp(const T_so3<K>& xi) {
    using FT = typename K::FT;
    using Quaternion = typename K::Quaternion;

    const auto& w = xi.omega();
    FT theta_sq = w.squaredNorm();
    FT eps      = K::epsilon();

    // Near identity: use Taylor series for sinc(theta/2) and cos(theta/2).
    //   cos(x)  ~ 1 - x^2/2  + x^4/24
    //   sinc(x) ~ 1 - x^2/6  + x^4/120
    // with x = theta/2.
    //
    // The threshold here is chosen so the discarded O(x^4) term is below eps.
    // For double, theta_sq < 1e-8 is comfortably safe.
    if (theta_sq <= eps) {
        FT half_theta_sq = theta_sq / FT(4);
        FT cos_half  = FT(1) - half_theta_sq / FT(2);
        FT sinc_half = FT(1) - half_theta_sq / FT(6);
        // q_vec = sinc(theta/2) * omega / 2
        FT k = sinc_half / FT(2);
        Quaternion q(cos_half, k * w.x(), k * w.y(), k * w.z());
        return T_SO3<K>(q);
    }

    FT theta = K::sqrt(theta_sq);
    FT half  = theta / FT(2);
    FT c     = K::cos(half);
    FT s     = K::sin(half) / theta;    // = 0.5*sinc(half) but no std::sinc implemented 

    Quaternion q(c, s * w.x(), s * w.y(), s * w.z());
    return T_SO3<K>(q);
}

/**
 * \ingroup Lie_group_interpolation-ref-manual
 * \brief Exponential map \f$\exp : \mathfrak{se}(3) \to \mathrm{SE}(3)\f$.
 *
 * \details For a twist \f$\xi = (\omega, v)\f$:
 * \f[
 *   \exp(\xi) = \bigl(\exp(\omega),\; V(\omega)\,v\bigr)
 * \f]
 * where \f$V(\omega) = I + B\,\hat\omega + C\,\hat\omega^2\f$ is the left
 * Jacobian of SO(3), with \f$B = (1-\cos\theta)/\theta^2\f$ and
 * \f$C = (\theta-\sin\theta)/\theta^3\f$. Near \f$\theta=0\f$ Taylor
 * expansions are used for numerical stability.
 * 
 * \tparam K a model of SBL::GT::LieKernel containing number types and basic numerical operations
 * \param xi  An element of \f$\mathfrak{se}(3)\f$.
 * \return    The corresponding element of \f$\mathrm{SE}(3)\f$.
 *
 * \sa log(const T_SE3<K>&), T_se3, T_SE3
 */
template <LieKernel K>
T_SE3<K> exp(const T_se3<K>& xi) {
    using FT = typename K::FT;
    using Vector3 = typename K::Vector3;

    const Vector3& w = xi.omega().omega();
    const Vector3& v = xi.v();
    FT theta_sq = w.squaredNorm();
    FT eps      = K::epsilon();

    T_SO3<K> R = exp(xi.omega());

    // V * v = v + B*(w x v) + C*(w x (w x v))
    Vector3 wxv   = w.cross(v);
    Vector3 wxwxv = w.cross(wxv);
    Vector3 t;

    if (theta_sq <= eps) {
        // B ~ 1/2,  C ~ 1/6
        t = v
          + (FT(1) / FT(2)) * wxv
          + (FT(1) / FT(6)) * wxwxv;
    } else {
        FT theta = K::sqrt(theta_sq);
        FT B = (FT(1) - K::cos(theta)) / theta_sq;
        FT C = (theta - K::sin(theta)) / (theta_sq * theta);
        t = v + B * wxv + C * wxwxv;
    }

    return T_SE3<K>(R, t);
}

} // namespace SBL::GT

#endif
