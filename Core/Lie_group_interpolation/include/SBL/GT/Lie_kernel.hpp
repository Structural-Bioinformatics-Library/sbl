#ifndef _LIE_KERNEL_H_
#define _LIE_KERNEL_H_

#include <Eigen/Dense>
#include <cmath>
#include <limits>
#include <concepts>

/**  \file Lie_kernel.hpp
     \brief Kernel used for Lie_group_interpolation. Tells the scalar type and gives the mathematical operations on them
     \author F. Cazals and N. Feyeux
     \details
     <b>Namespace</b>: SBL::GT\n
     <b>Dependency level</b>: 0\n
     <b>Dependency list</b>: None\n
     <b>External Dependency list</b>: Eigen\n
*/

namespace SBL::GT {

/**
   * \ingroup Lie_group_interpolation-ref-manual
   * \brief Requirements on the kernel parametrizing every class of the package Lie_group_interpolation.
   * \details The default model is SBL::GT::Double_kernel, SBL::GT::MPFRKernel
   * (include MPFRKernel.hpp separately) is used when needing more precision.
   * Motion consumers can use the models' explicit from_scalar()/to_scalar()
   * conversion helpers at their input/output boundary.
   * \sa Double_kernel, T_SO3, T_SE3
   */
template <typename K>
concept LieKernel = requires (typename K::FT x, typename K::FT y)
{
    typename K::FT;
    typename K::Vector3;   typename K::Vector4;   typename K::Vector6;
    typename K::Matrix3;   typename K::Matrix4;   typename K::Matrix6;
    typename K::Quaternion;

    { K::sin(x)      } -> std::convertible_to<typename K::FT>;  //checks if K::sin(x) exists and if K::sin(x) is convertible into K::scalar
    { K::cos(x)      } -> std::convertible_to<typename K::FT>;
    { K::sqrt(x)     } -> std::convertible_to<typename K::FT>;
    { K::atan2(x, y) } -> std::convertible_to<typename K::FT>;
    { K::acos(x)     } -> std::convertible_to<typename K::FT>;
    { K::abs(x)      } -> std::convertible_to<typename K::FT>;
    { K::epsilon()   } -> std::convertible_to<typename K::FT>;
};

/** \brief Lie kernel retaining a native floating-point scalar type.
 * The standard mathematical overloads operate directly on Scalar; explicit
 * conversions narrow only when the requested destination type is narrower.
 */
template <std::floating_point Scalar>
struct FloatingPointKernel
{
    using FT = Scalar;

    using Vector3    = Eigen::Matrix<FT, 3, 1>;
    using Vector4    = Eigen::Matrix<FT, 4, 1>;
    using Vector6    = Eigen::Matrix<FT, 6, 1>;   ///< se(3) twist
    using Matrix3    = Eigen::Matrix<FT, 3, 3>;
    using Matrix4    = Eigen::Matrix<FT, 4, 4>;   ///< SE(3) homogeneous
    using Matrix6    = Eigen::Matrix<FT, 6, 6>;   ///< se(3) adjoint
    using Quaternion = Eigen::Quaternion<FT>;

    static FT sin(FT x)             { return std::sin(x); }
    static FT cos(FT x)             { return std::cos(x); }
    static FT sqrt(FT x)            { return std::sqrt(x); }
    static FT atan2(FT y, FT x) { return std::atan2(y, x); }
    static FT acos(FT x)           { return std::acos(x); }
    static FT abs(FT x)             { return std::abs(x); }

    template <std::floating_point Source>
    static constexpr FT from_scalar(Source x) { return static_cast<FT>(x); }
    template <std::floating_point Target>
    static constexpr Target to_scalar(FT x) { return static_cast<Target>(x); }

    static constexpr FT from_double(double x) { return from_scalar(x); }
    static constexpr double to_double(FT x) { return to_scalar<double>(x); }

    static constexpr FT epsilon() { return std::numeric_limits<FT>::epsilon(); }
};


/**
 \sbl_add_package_main_class{Lie_group_interpolation, Double_kernel,
    Default model of LieKernel\, in IEEE double precision.,
    \details Forwards to the \c std:: transcendentals and uses
    \c std::numeric_limits<double>::epsilon() as comparison tolerance.
    \sa LieKernel, FloatingPointKernel
    }
*/
struct Double_kernel : FloatingPointKernel<double> {};

static_assert(LieKernel<Double_kernel>, "Double_kernel must model LieKernel");


// The optional MPFRKernel<PrecisionBits> model is defined in MPFRKernel.hpp.
// Keep its CGAL/MPFR dependencies out of this double-only header.


}   // namespace SBL::GT

#endif // _LIE_KERNEL_H_
