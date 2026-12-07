/// \file example_lie_group_interpolation_poses.cpp
/// Interpolating between two random poses, and watching the distance to each
/// endpoint as time runs. Shows that T_Linear_poses_motion is the constant-speed
/// geodesic of T_Poses3, and that T_Screw_motion is not a geodesic for it.

#include <SBL/GT/Linear_motion.hpp>
#include <SBL/GT/Screw_motion.hpp>

#include <iomanip>
#include <iostream>
#include <random>

using namespace SBL::GT;

using Kernel  = Double_kernel;
using Vector3 = Kernel::Vector3;
using SO3     = T_SO3<Kernel>;
using SE3     = T_SE3<Kernel>;
using Poses3  = T_Poses3<Kernel>;

//-- A reproducible source of random poses -----------------------------------
static std::mt19937& rng() { static std::mt19937 gen(0xC0FFEE); return gen; }

static Vector3 random_vector(double scale = 1.0) {
    std::normal_distribution<double> normal(0.0, scale);
    return Vector3(normal(rng()), normal(rng()), normal(rng()));
}

/// A rotation drawn from a random axis and a random angle, plus a random offset.
static Poses3 random_pose() {
    std::uniform_real_distribution<double> angle(-M_PI, M_PI);
    Vector3 axis = random_vector();
    if (axis.norm() < 1e-12) axis = Vector3(1, 0, 0);
    return Poses3(SO3(axis, angle(rng())), random_vector(5.0));
}

int main() {
    const Poses3 P0 = random_pose();
    const Poses3 P1 = random_pose();

    // On T_Poses3 the distance is the product one, sqrt(|dt|^2 + theta^2): the
    // translations of SO(3) x R^3 and the geodesic distance on the rotations.
    const double span = P0.distance(P1);
    std::cout << "Two random poses, " << std::fixed << std::setprecision(6)
              << span << " apart.\n"
              << "  translation gap : " << (P1.translation() - P0.translation()).norm() << '\n'
              << "  rotation  gap   : " << SO3::distance(P0.rotation(), P1.rotation())
              << " rad\n\n";

    // The decoupled motion: SLERP on the rotation, straight line on the translation.
    const T_Linear_poses_motion<Kernel> linear(P0, P1);

    // The screw motion needs SE(3) placements; same rotations and translations,
    // only the group law differs.
    const T_Screw_motion<Kernel> screw(SE3(P0.rotation(), P0.translation()),
                                      SE3(P1.rotation(), P1.translation()));

    std::cout << "        |------------ linear (Poses3) -----------|  |--- screw ---|\n"
              << "    t     d(P0,P(t))   d(P(t),P1)   sum      t*span   d(P0,G(t))\n";

    for (int k = 0; k <= 10; ++k) {
        const double t  = k / 10.0;
        const Poses3 Pt = linear.at(t);

        const double from_start = P0.distance(Pt);
        const double to_end     = Pt.distance(P1);

        const SE3    Gt = screw.at(t);
        const Poses3 Gt_as_pose(Gt.rotation(), Gt.translation());

        std::cout << std::setw(5) << std::setprecision(1) << t
                  << std::setprecision(6)
                  << std::setw(13) << from_start
                  << std::setw(13) << to_end
                  << std::setw(11) << from_start + to_end
                  << std::setw(11) << t * span
                  << std::setw(13) << P0.distance(Gt_as_pose) << '\n';
    }
    
    return 0;
}
