#include <catch2/catch_test_macros.hpp>
#include <SBL/GT/Lie_kernel.hpp>
#include <SBL/GT/so3_algebra.hpp>
#include <SBL/GT/se3_algebra.hpp>
#include <SBL/GT/SO3.hpp>
#include <SBL/GT/SE3.hpp>
#include <SBL/GT/Exp.hpp>
#include <SBL/GT/Log.hpp>
#include "Test_helpers.hpp"

using K = SBL::GT::Double_kernel;
using namespace SBL::GT;
using namespace SBL::GT::test;

constexpr int N_SAMPLES = 200;

TEST_CASE("exp(0) == identity") {
    REQUIRE(approx_equal<K>(exp(T_so3<K>::zero()), T_SO3<K>::identity()));
    REQUIRE(approx_equal<K>(exp(T_se3<K>::zero()), T_SE3<K>::identity()));
}

TEST_CASE("log(identity) == 0") {
    REQUIRE(approx_equal<K>(log(T_SO3<K>::identity()), T_so3<K>::zero()));
    REQUIRE(approx_equal<K>(log(T_SE3<K>::identity()), T_se3<K>::zero()));
}

TEST_CASE("log(exp(xi)) == xi  for ||omega|| < pi  [SO(3)]") {
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto xi = random_so3<K>(/*angle_scale=*/3.0);  // < pi
        auto result = log(exp(xi));

        INFO("iteration i = " << i);
        INFO("xi angle = "<< xi.angle());
        INFO("xi.omega() = " << xi.omega().transpose());
        INFO("result.omega() = " << result.omega().transpose());
        INFO("|| diff || = " << (result.omega() - xi.omega()).norm());

        REQUIRE(approx_equal<K>(log(exp(xi)), xi, 1e-9));
    }
}

TEST_CASE("exp(log(R)) == R  [SO(3)]") {
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto R = random_SO3<K>();
        REQUIRE(approx_equal<K>(exp(log(R)), R, 1e-9));
    }
}

TEST_CASE("log(exp(xi)) == xi  for any twist  [SE(3)]") {
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto xi = random_se3<K>(3.0, 5.0);
        auto result = log(exp(xi));
        
        INFO("iteration i = " << i);
        INFO("xi.omega() = " << xi.omega().omega().transpose());
        INFO("result.omega() = " << result.omega().omega().transpose());
        INFO("|| diff || = " << (result.omega().omega() - xi.omega().omega()).norm());

        INFO("xi.v() = " << xi.v().transpose());
        INFO("result.v() = " << result.v().transpose());
        INFO("|| diff || = " << (result.v() - xi.v()).norm());


        REQUIRE(approx_equal<K>(log(exp(xi)), xi, 1e-8));
    }
}

TEST_CASE("exp(log(g)) == g  [SE(3)]") {
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto g = random_SE3<K>();
        REQUIRE(approx_equal<K>(exp(log(g)), g, 1e-8));
    }
}

TEST_CASE("exp(-xi) == exp(xi).inverse()") {
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto xi = random_se3<K>();
        REQUIRE(approx_equal<K>(exp(-xi), exp(xi).inverse(), 1e-9));
    }
}

TEST_CASE("Small-angle exp matches Taylor series") {
    // For very small omega, exp(omega) ~ I + hat(omega) at first order
    // and its rotation should rotate vectors by approximately omega x v.
    using Vector3 = typename K::Vector3;
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto xi  = random_so3<K>(1e-6);   // very small
        auto R   = exp(xi);
        Vector3 v = random_vec3<K>(1.0);
        Vector3 rotated     = R.act_on(v);
        Vector3 first_order = v + xi.omega().cross(v);
        REQUIRE((rotated - first_order).squaredNorm() <= 1e-20);
    }
}

TEST_CASE("Small-twist log is well-behaved (no NaN, no division by zero)") {
    // The Taylor branches in log near identity must engage cleanly.
    for (double scale : {1e-15, 1e-12, 1e-9, 1e-6}) {
        auto g = exp(random_se3<K>(scale, scale));
        auto xi = log(g);
        REQUIRE(std::isfinite(xi.omega().omega().x()));
        REQUIRE(std::isfinite(xi.v().x()));
    }
}

TEST_CASE("Pi-angle rotation: log returns angle of magnitude pi") {
    using Vector3 = typename K::Vector3;
    Vector3 axis(1.0, 0.0, 0.0);
    T_SO3<K> R(axis, M_PI);
    auto xi = log(R);
    double theta = std::sqrt(xi.omega().squaredNorm());
    REQUIRE(std::abs(theta - M_PI) <= 1e-9);
}

TEST_CASE("exp(2*x) == exp(x) * exp(x) ") {
    for (int i = 0; i < N_SAMPLES; ++i) {
        auto xi = random_se3<K>(3.0, 5.0);
        REQUIRE(approx_equal<K>(exp(2 * xi), exp(xi) * exp(xi), 1e-8));
    }
}
