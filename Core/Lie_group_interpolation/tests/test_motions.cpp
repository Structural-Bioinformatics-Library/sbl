#include <catch2/catch_test_macros.hpp>
#include <SBL/GT/Lie_kernel.hpp>
#include <SBL/GT/SE3.hpp>
#include <SBL/GT/Screw_motion.hpp>
#include <SBL/GT/Linear_motion.hpp>
#include "Test_helpers.hpp"

using K = SBL::GT::Double_kernel;
using namespace SBL::GT;
using namespace SBL::GT::test;

TEST_CASE("Motion endpoints match G0 and G1") {
    auto G0 = random_SE3<K>();
    auto G1 = random_SE3<K>();

    T_Screw_motion<K>      screw  (G0, G1);
    T_Linear_SE3_motion<K> linear (G0, G1);

    REQUIRE(approx_equal<K>(screw.at(0.0),  G0, 1e-10));
    REQUIRE(approx_equal<K>(screw.at(1.0),  G1, 1e-9));   // looser: rides exp/log
    REQUIRE(approx_equal<K>(linear.at(0.0), G0, 1e-10));
    REQUIRE(approx_equal<K>(linear.at(1.0), G1, 1e-9));
}

TEST_CASE("Screw_motion is a one-parameter subgroup") {
    auto G0 = random_SE3<K>();
    auto G1 = random_SE3<K>();
    T_Screw_motion<K> screw(G0, G1);

    // G(t) = exp(t xi) G0, so the transform relating two instants depends on their
    // difference alone: equal increments give equal relative transforms.
    auto step_early = screw.at(0.50) * screw.at(0.25).inverse();
    auto step_late  = screw.at(0.75) * screw.at(0.50).inverse();
    REQUIRE(approx_equal<K>(step_early, step_late));

    // and the twist that generates them is the cached one
    REQUIRE(approx_equal<K>(log(step_early), screw.twist() * 0.25));
}

TEST_CASE("Linear_SE3_motion translates the origin along a straight line") {
    using Vector3 = K::Vector3;
    auto G0 = random_SE3<K>();
    auto G1 = random_SE3<K>();
    T_Linear_SE3_motion<K> linear(G0, G1);

    Vector3 t0 = G0.translation();
    Vector3 t1 = G1.translation();
    for (double t : {0.0, 0.25, 0.5, 0.75, 1.0}) {
        Vector3 expected = (1.0 - t) * t0 + t * t1;
        Vector3 actual   = linear.at(t).translation();
        REQUIRE((expected - actual).squaredNorm() <= 1e-18);
    }
}

TEST_CASE("Screw and Linear coincide for pure rotation") {
    using Vector3 = K::Vector3;
    Vector3 t0(1.0, 2.0, 3.0);
    T_SE3<K> G0(random_SO3<K>(), t0);
    T_SE3<K> G1(random_SO3<K>(), t0);   // same translation

    T_Screw_motion<K>      screw  (G0, G1);
    T_Linear_SE3_motion<K> linear (G0, G1);

    for (double t : {0.0, 0.3, 0.7, 1.0}) {
        REQUIRE(approx_equal<K>(screw.at(t), linear.at(t), 1e-9));
    }
}

TEST_CASE("Screw and Linear coincide for pure translation") {
    T_SO3<K> R = T_SO3<K>::identity();
    T_SE3<K> G0(R, K::Vector3(0, 0, 0));
    T_SE3<K> G1(R, K::Vector3(1, 2, 3));

    T_Screw_motion<K>      screw  (G0, G1);
    T_Linear_SE3_motion<K> linear (G0, G1);

    for (double t : {0.0, 0.3, 0.7, 1.0}) {
        REQUIRE(approx_equal<K>(screw.at(t), linear.at(t), 1e-12));
    }
}