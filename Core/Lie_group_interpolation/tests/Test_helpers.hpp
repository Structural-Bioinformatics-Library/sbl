#ifndef GEOMETRY_TEST_HELPERS_H
#define GEOMETRY_TEST_HELPERS_H

#include <random>
#include <SBL/GT/Lie_kernel.hpp>
#include <SBL/GT/so3_algebra.hpp>
#include <SBL/GT/se3_algebra.hpp>
#include <SBL/GT/SO3.hpp>
#include <SBL/GT/SE3.hpp>
#include <SBL/GT/Exp.hpp>
#include <SBL/GT/Log.hpp>

namespace SBL::GT::test {

// ---------------------------------------------------------------------------
// Reproducible RNG. Each test fixture seeds its own generator so failures
// are reproducible — never use a time-based seed in tests.
// ---------------------------------------------------------------------------
inline std::mt19937& rng() {
    static std::mt19937 gen(0xC0FFEE);
    return gen;
}

// ---------------------------------------------------------------------------
// Random samplers, parametrized on a model of LieKernel.
// ---------------------------------------------------------------------------
template <LieKernel K>
typename K::Vector3 random_vec3(double scale = 1.0) {
    using FT = typename K::FT;
    std::uniform_real_distribution<double> uniform(-scale, scale);
    return typename K::Vector3(FT(uniform(rng())),
                               FT(uniform(rng())),
                               FT(uniform(rng())));
}

template <LieKernel K>
typename K::Vector3 random_spherical_vec3(double scale = M_PI) {
    using FT = typename K::FT;
    std::normal_distribution<double> normal(0, 1);
    double x = normal(rng()), y = normal(rng()), z = normal(rng());
    double norm = std::sqrt(x*x + y*y + z*z);
    std::uniform_real_distribution<double> uniform(0, 1);
    scale  = scale * std::cbrt(uniform(rng())) / norm;  // cube root for uniform in ball
    return typename K::Vector3(FT(x * scale),
                               FT(y * scale),
                               FT(z * scale));
}

template <LieKernel K>
T_so3<K> random_so3(double angle_scale = 3.0) {
    // angle_scale = pi covers the full range; smaller values stress the
    // small-angle Taylor branches.
    return T_so3<K>(random_spherical_vec3<K>(angle_scale));
}

template <LieKernel K>
T_se3<K> random_se3(double angle_scale = 3.0, double trans_scale = 5.0) {
    return T_se3<K>(random_so3<K>(angle_scale), random_vec3<K>(trans_scale));
}

template <LieKernel K>
T_SO3<K> random_SO3() {
    return exp(random_so3<K>());
}

template <LieKernel K>
T_SE3<K> random_SE3() {
    return exp(random_se3<K>());
}

// ---------------------------------------------------------------------------
// Approximate comparators. These take a tolerance argument because
// different tests need different scales (a round-trip through exp/log
// loses more precision than a single matrix multiply).
// ---------------------------------------------------------------------------
template <LieKernel K>
bool approx_equal(const typename K::Vector3& a,
                  const typename K::Vector3& b,
                  double tol = 1e-10) {
    return (a - b).squaredNorm() <= tol * tol;
}

template <LieKernel K>
bool approx_equal(const T_so3<K>& a, const T_so3<K>& b, double tol = 1e-10) {
    return approx_equal<K>(a.omega(), b.omega(), tol);
}

template <LieKernel K>
bool approx_equal(const T_se3<K>& a, const T_se3<K>& b, double tol = 1e-10) {
    return approx_equal<K>(a.omega().omega(), b.omega().omega(), tol)
        && approx_equal<K>(a.v(), b.v(), tol);
}

template <LieKernel K>
bool approx_equal(const T_SO3<K>& a, const T_SO3<K>& b, double tol = 1e-10) {
    // Account for double cover via |q · q'|.
    auto d = std::abs(a.quaternion().dot(b.quaternion()));
    return (1.0 - d) <= tol;
}

template <LieKernel K>
bool approx_equal(const T_SE3<K>& a, const T_SE3<K>& b, double tol = 1e-10) {
    return approx_equal<K>(a.rotation(), b.rotation(), tol)
        && approx_equal<K>(a.translation(), b.translation(), tol);
}

} // namespace SBL::GT::test

#endif
