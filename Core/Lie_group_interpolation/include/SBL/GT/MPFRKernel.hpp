#ifndef SBL_GT_MPFR_KERNEL_HPP
#define SBL_GT_MPFR_KERNEL_HPP

#include <CGAL/Gmpfr.h> // supplies Eigen::NumTraits<CGAL::Gmpfr>
#include "Lie_kernel.hpp"
#include <algorithm>

/** \file MPFRKernel.hpp
 * \brief Optional higher-precision floating-point model of LieKernel.
 * \details Requires CGAL, MPFR, GMP and Eigen. This is not certified interval
 * arithmetic. Include this header explicitly to opt in to those dependencies.
 */

namespace SBL::GT {

/** \brief Lie kernel with at least PrecisionBits bits in its scalar operations.
 *
 * Import native floating-point inputs with from_scalar(); constructing FT directly instead
 * follows CGAL::Gmpfr's constructor precision rules. Native MPFR operations
 * below round to nearest and retain higher input precision. Eigen arithmetic
 * uses CGAL::Gmpfr's operand precision and ambient rounding-mode rules. Neither
 * the global precision nor rounding mode is changed by this kernel.
 */
template <mpfr_prec_t PrecisionBits = 256>
struct MPFRKernel {
    static_assert(PrecisionBits >= MPFR_PREC_MIN && PrecisionBits <= MPFR_PREC_MAX,
                  "MPFRKernel precision is outside MPFR's supported range");
    using FT = CGAL::Gmpfr;
    using Vector3 = Eigen::Matrix<FT, 3, 1>;
    using Vector4 = Eigen::Matrix<FT, 4, 1>;
    using Vector6 = Eigen::Matrix<FT, 6, 1>;
    using Matrix3 = Eigen::Matrix<FT, 3, 3>;
    using Matrix4 = Eigen::Matrix<FT, 4, 4>;
    using Matrix6 = Eigen::Matrix<FT, 6, 6>;
    using Quaternion = Eigen::Quaternion<FT>;

    static constexpr mpfr_prec_t precision_bits = PrecisionBits;

    template <std::floating_point Source>
    static FT from_scalar(Source x) {
        FT result(0, std::round_to_nearest, PrecisionBits);
        if constexpr (std::same_as<Source, long double>)
            mpfr_set_ld(result.fr(), x, MPFR_RNDN);
        else
            mpfr_set_d(result.fr(), x, MPFR_RNDN); // float converts exactly to double
        return result;
    }
    template <std::floating_point Target>
    static Target to_scalar(const FT& x) {
        if constexpr (std::same_as<Target, long double>)
            return mpfr_get_ld(x.fr(), MPFR_RNDN);
        else if constexpr (std::same_as<Target, float>)
            return mpfr_get_flt(x.fr(), MPFR_RNDN);
        else
            return mpfr_get_d(x.fr(), MPFR_RNDN);
    }
    static FT from_double(double x) { return from_scalar(x); }
    static double to_double(const FT& x) { return to_scalar<double>(x); }

private:
    template <int (*Operation)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t)>
    static FT unary(const FT& x) {
        FT result(0, std::round_to_nearest,
                  std::max(PrecisionBits, x.get_precision()));
        Operation(result.fr(), x.fr(), MPFR_RNDN);
        return result;
    }

public:
    static FT sin(const FT& x) { return unary<mpfr_sin>(x); }
    static FT cos(const FT& x) { return unary<mpfr_cos>(x); }
    static FT sqrt(const FT& x) { return unary<mpfr_sqrt>(x); }
    static FT acos(const FT& x) { return unary<mpfr_acos>(x); }
    static FT abs(const FT& x) { return unary<mpfr_abs>(x); }
    static FT atan2(const FT& y, const FT& x) {
        FT result(0, std::round_to_nearest,
                  std::max({PrecisionBits, y.get_precision(), x.get_precision()}));
        mpfr_atan2(result.fr(), y.fr(), x.fr(), MPFR_RNDN);
        return result;
    }

    /// Distance from 1 to its next representable value at PrecisionBits bits.
    static FT epsilon() {
        FT result(0, std::round_to_nearest, PrecisionBits);
        mpfr_set_ui_2exp(result.fr(), 1, 1 - PrecisionBits, MPFR_RNDN);
        return result;
    }
};

static_assert(LieKernel<MPFRKernel<>>, "MPFRKernel must model LieKernel");

} // namespace SBL::GT
#endif
