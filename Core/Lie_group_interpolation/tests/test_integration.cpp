#include <catch2/catch_test_macros.hpp>
#include <SBL/GT/Lie_kernel.hpp>
#include <SBL/GT/so3_algebra.hpp>
#include <SBL/GT/se3_algebra.hpp>
#include <SBL/GT/SO3.hpp>
#include <SBL/GT/SE3.hpp>
#include <SBL/GT/Exp.hpp>
#include <SBL/GT/Log.hpp>
#include <SBL/GT/Screw_motion.hpp>
#include <SBL/GT/Linear_motion.hpp>
#include "Test_helpers.hpp"

#include <iostream>

using K = SBL::GT::Double_kernel;
using namespace SBL::GT;
using namespace SBL::GT::test;

constexpr int N = 50;

// ===========================================================================
// Cross-component identities
// ===========================================================================

TEST_CASE("Group action via SE3 == action via 4x4 matrix") {
    // Hits: SE3::act, SE3::matrix, the homogeneous-coordinate convention.
    for (int i = 0; i < N; ++i) {
        auto g = random_SE3<K>();
        auto p = random_vec3<K>(5.0);

        auto via_act = g.act_on(p);

        typename K::Vector4 ph;
        ph << p, 1.0;
        typename K::Vector4 result = g.matrix() * ph;
        typename K::Vector3 via_matrix(result[0], result[1], result[2]);

        INFO("i = " << i);
        REQUIRE((via_act - via_matrix).norm() <= 1e-12);
    }
}

TEST_CASE("SO3 quaternion and matrix representations agree") {
    // Hits: SO3 storage, both accessors, action consistency.
    for (int i = 0; i < N; ++i) {
        T_SO3<K> R = random_SO3<K>();
        typename K::Vector3 v = random_vec3<K>(3.0);

        typename K::Vector3 via_quat   = R.act_on(v);
        typename K::Vector3 via_matrix = R.matrix() * v;

        INFO("i = " << i);
        INFO("via_quat = " << via_quat.transpose());
        INFO("via_matrix = " << via_matrix.transpose());
        INFO("v = " << v.transpose());
        INFO("R.matrix() =\n" << R.matrix() <<"\ndeterminant = " << R.matrix().determinant());
        INFO((via_quat - via_matrix).norm());
        REQUIRE((via_quat - via_matrix).norm() <= 1e-12);
    }
}

TEST_CASE("SO3 matrix is orthogonal with determinant +1") {
    // Sanity: the quaternion -> matrix conversion produces a real rotation.
    for (int i = 0; i < N; ++i) {
        auto R  = random_SO3<K>();
        auto M  = R.matrix();
        auto MM = M * M.transpose();
        typename K::Matrix3 I = K::Matrix3::Identity();

        INFO("i = " << i);
        REQUIRE((MM - I).norm() <= 1e-12);
        REQUIRE(std::abs(M.determinant() - 1.0) <= 1e-12);
    }
}

// ===========================================================================
// End-to-end scenarios
// ===========================================================================

TEST_CASE("Composing N rotations of angle 2*pi/N around same axis == identity") {
    // Hits: SO3 axis-angle constructor, repeated composition, normalization.
    using Vector3 = typename K::Vector3;
    Vector3 axis(0.3, 0.5, 0.8);
    const int N_steps = 7;
    double dtheta = 2.0 * M_PI / N_steps;

    T_SO3<K> R = T_SO3<K>::identity();
    for (int k = 0; k < N_steps; ++k) {
        R = R * T_SO3<K>(axis, dtheta);
    }
    REQUIRE(approx_equal<K>(R, T_SO3<K>::identity(), 1e-12));
}

TEST_CASE("Screw_motion sampled finely matches integrated body twist") {
    // Hits: motion sampling, exp, group composition.
    // For Screw_motion the body twist is constant, so summing small exp(dt*xi)
    // forward from G0 should reach G1.
    auto G0 = random_SE3<K>();
    auto G1 = random_SE3<K>();
    T_Screw_motion<K> screw(G0, G1);

    auto xi = screw.twist();
    const int n_steps = 1000;
    double dt = 1.0 / n_steps;

    T_SE3<K> g = G0;
    for (int k = 0; k < n_steps; ++k) {
        g = exp(xi * dt) * g;
    }
    REQUIRE(approx_equal<K>(g, G1, 1e-4));
}

TEST_CASE("Linear_SE3_motion at midpoint: translation is exact average") {
    // Sanity: at t=0.5 translation should be (t0+t1)/2 exactly,
    // since translation is interpolated linearly with no exp/log involved.
    auto G0 = random_SE3<K>();
    auto G1 = random_SE3<K>();
    T_Linear_SE3_motion<K> linear(G0, G1);

    typename K::Vector3 expected = 0.5 * (G0.translation() + G1.translation());
    typename K::Vector3 actual   = linear.at(0.5).translation();
    REQUIRE((expected - actual).norm() <= 1e-12);
}

TEST_CASE("Inverse of motion: at(t) of (G0 -> G1) reversed == at(1-t) of (G1 -> G0)") {
    // Sanity check: motions are time-reversible.
    auto G0 = random_SE3<K>();
    auto G1 = random_SE3<K>();
    T_Screw_motion<K> forward (G0, G1);
    T_Screw_motion<K> backward(G1, G0);

    for (double t : {0.0, 0.25, 0.5, 0.75, 1.0}) {
        REQUIRE(approx_equal<K>(forward.at(t), backward.at(1.0 - t), 1e-9));
    }
}
