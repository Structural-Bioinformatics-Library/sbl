#include <SBL/CSB/Molecular_coordinates_utilities.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <type_traits>

namespace
{

typedef SBL::CSB::Molecular_coordinates_utilities Utilities;
typedef Utilities::Point_3d Point_3;

struct Vector_3
{
    double x;
    double y;
    double z;
};

int failure_count = 0;

void require(bool condition, const std::string& message)
{
    if(condition)
        return;

    std::cerr << "[FAIL] " << message << std::endl;
    ++failure_count;
}

void require_close(double actual,
                   double expected,
                   double tolerance,
                   const std::string& message)
{
    if(std::isfinite(actual) && std::fabs(actual - expected) <= tolerance)
        return;

    std::cerr << "[FAIL] " << message
              << " (actual " << actual
              << ", expected " << expected
              << ", tolerance " << tolerance << ')'
              << std::endl;
    ++failure_count;
}

Vector_3 vector_from_to(const Point_3& from, const Point_3& to)
{
    return Vector_3{to.x() - from.x(),
                    to.y() - from.y(),
                    to.z() - from.z()};
}

double dot(const Vector_3& first, const Vector_3& second)
{
    return first.x * second.x + first.y * second.y + first.z * second.z;
}

Vector_3 cross(const Vector_3& first, const Vector_3& second)
{
    return Vector_3{first.y * second.z - first.z * second.y,
                    first.z * second.x - first.x * second.z,
                    first.x * second.y - first.y * second.x};
}

double norm(const Vector_3& vector)
{
    return std::sqrt(dot(vector, vector));
}

double distance(const Point_3& first, const Point_3& second)
{
    return norm(vector_from_to(first, second));
}

double angle_at(const Point_3& first,
                const Point_3& vertex,
                const Point_3& second)
{
    const Vector_3 first_direction = vector_from_to(vertex, first);
    const Vector_3 second_direction = vector_from_to(vertex, second);
    double cosine = dot(first_direction, second_direction) /
                    (norm(first_direction) * norm(second_direction));
    cosine = std::max(-1.0, std::min(1.0, cosine));
    return std::acos(cosine);
}

double signed_tetrahedron_volume_six(const Point_3& first,
                                     const Point_3& second,
                                     const Point_3& third,
                                     const Point_3& fourth)
{
    return dot(cross(vector_from_to(first, second),
                     vector_from_to(first, third)),
               vector_from_to(first, fourth));
}

bool finite_point(const Point_3& point)
{
    return std::isfinite(point.x()) &&
           std::isfinite(point.y()) &&
           std::isfinite(point.z());
}

void require_same_point(const Point_3& first,
                        const Point_3& second,
                        const std::string& message)
{
    require_close(distance(first, second), 0.0, 1e-12, message);
}

double radians(double degrees)
{
    return degrees * std::acos(-1.0) / 180.0;
}

Point_3 rigid_transform(const Point_3& point)
{
    const double x_angle = 0.3;
    const double y_angle = -0.4;
    const double z_angle = 0.7;
    const double x1 = point.x();
    const double y1 = std::cos(x_angle) * point.y() -
                      std::sin(x_angle) * point.z();
    const double z1 = std::sin(x_angle) * point.y() +
                      std::cos(x_angle) * point.z();
    const double x2 = std::cos(y_angle) * x1 +
                      std::sin(y_angle) * z1;
    const double y2 = y1;
    const double z2 = -std::sin(y_angle) * x1 +
                      std::cos(y_angle) * z1;
    return Point_3(std::cos(z_angle) * x2 - std::sin(z_angle) * y2 + 2.5,
                   std::sin(z_angle) * x2 + std::cos(z_angle) * y2 - 1.5,
                   z2 + 0.75);
}

void require_coplanar(const Point_3& first,
                      const Point_3& second,
                      const Point_3& third,
                      const Point_3& fourth,
                      const std::string& message)
{
    require_close(signed_tetrahedron_volume_six(first, second, third, fourth),
                  0.0, 1e-9, message);
}

void require_opposite_sides(const Point_3& vertex,
                            const Point_3& axis_point,
                            const Point_3& selector,
                            const Point_3& candidate,
                            const std::string& message)
{
    const Vector_3 axis = vector_from_to(vertex, axis_point);
    const double axis_squared = dot(axis, axis);
    const Vector_3 selector_direction = vector_from_to(vertex, selector);
    const Vector_3 candidate_direction = vector_from_to(vertex, candidate);
    const double selector_projection = dot(selector_direction, axis) / axis_squared;
    const double candidate_projection = dot(candidate_direction, axis) / axis_squared;
    const Vector_3 selector_perpendicular{
        selector_direction.x - selector_projection * axis.x,
        selector_direction.y - selector_projection * axis.y,
        selector_direction.z - selector_projection * axis.z};
    const Vector_3 candidate_perpendicular{
        candidate_direction.x - candidate_projection * axis.x,
        candidate_direction.y - candidate_projection * axis.y,
        candidate_direction.z - candidate_projection * axis.z};
    require(dot(selector_perpendicular, candidate_perpendicular) < 0.0, message);
}

struct Reconstruction_profile
{
    const char* name;
    double ca_cb_length;
    double n_ca_cb_angle;
    double cb_ca_c_angle;
    double nonterminal_c_o_length;
    double nonterminal_ca_c_o_angle;
    double terminal_c_o_length;
    double terminal_ca_c_o_angle;
};

void test_public_aliases()
{
    static_assert(std::is_same<Utilities::Point_d, Utilities::Point_3d>::value,
                  "Point_3d must remain an alias for the double-precision point");

    Utilities::cos cosine;
    Utilities::sin sine;
    require_close(cosine(0.0), 1.0, 1e-15,
                  "Get_cosine functor alias returned an unexpected value");
    require_close(sine(0.0), 0.0, 1e-15,
                  "Get_sinus functor alias returned an unexpected value");
}

void test_Cbeta_embedding_with_ala5_reference()
{
    // First alanine in Core/Molecular_coordinates/data/ala5.pdb. Its
    // N-CA-C angle is about 111 degrees, so it detects a 90-degree fallback.
    const Point_3 n(-0.677, -1.230, -0.491);
    const Point_3 ca(-0.001, 0.064, -0.491);
    const Point_3 c(1.499, -0.110, -0.491);
    const Point_3 reference_cb(-0.509, 0.856, 0.727);

    const double ca_cb_length = distance(ca, reference_cb);
    const double n_ca_cb_angle = angle_at(n, ca, reference_cb);
    const double cb_ca_c_angle = angle_at(reference_cb, ca, c);
    const double n_ca_c_angle = angle_at(n, ca, c);
    const double pi = std::acos(-1.0);

    require(std::fabs(n_ca_c_angle - pi / 2.0) > 0.2,
            "ala5 reference unexpectedly has a near-90-degree N-CA-C angle");
    require(signed_tetrahedron_volume_six(n, c, ca, reference_cb) > 0.0,
            "ala5 reference does not have the documented positive chirality");

    const Point_3 explicit_angle_cb = Utilities::embedd_Cbeta<double>(
        n, ca, c, ca_cb_length, n_ca_cb_angle, cb_ca_c_angle, n_ca_c_angle);
    const Point_3 inferred_angle_cb = Utilities::embedd_Cbeta<double>(
        n, ca, c, ca_cb_length, n_ca_cb_angle, cb_ca_c_angle);

    require(finite_point(explicit_angle_cb),
            "explicit-angle Cbeta embedding returned a non-finite point");
    require(finite_point(inferred_angle_cb),
            "inferred-angle Cbeta embedding returned a non-finite point");

    require_close(distance(ca, explicit_angle_cb), ca_cb_length, 1e-8,
                  "explicit-angle embedding changed the requested CA-CB length");
    require_close(distance(ca, inferred_angle_cb), ca_cb_length, 1e-8,
                  "inferred-angle embedding changed the requested CA-CB length");
    require_close(angle_at(n, ca, explicit_angle_cb), n_ca_cb_angle, 1e-8,
                  "explicit-angle embedding changed the N-CA-CB angle");
    require_close(angle_at(explicit_angle_cb, ca, c), cb_ca_c_angle, 1e-8,
                  "explicit-angle embedding changed the CB-CA-C angle");
    require_close(angle_at(n, ca, inferred_angle_cb), n_ca_cb_angle, 1e-8,
                  "inferred-angle embedding changed the N-CA-CB angle");
    require_close(angle_at(inferred_angle_cb, ca, c), cb_ca_c_angle, 1e-8,
                  "inferred-angle embedding changed the CB-CA-C angle");

    require(signed_tetrahedron_volume_six(n, c, ca, explicit_angle_cb) > 0.0,
            "explicit-angle embedding selected negative chirality");
    require(signed_tetrahedron_volume_six(n, c, ca, inferred_angle_cb) > 0.0,
            "inferred-angle embedding selected negative chirality");
    require_same_point(explicit_angle_cb, inferred_angle_cb,
                       "the two Cbeta embedding overloads disagree");
    require_same_point(explicit_angle_cb, reference_cb,
                       "Cbeta embedding does not recover the ala5 reference point");
}

void test_derived_atom_reconstruction_profiles()
{
    const Point_3 n(-0.677, -1.230, -0.491);
    const Point_3 ca(-0.001, 0.064, -0.491);
    const Point_3 c(1.499, -0.110, -0.491);
    const Point_3 next_n(2.311, 0.711, -1.400);

    // ALA uses the nonterminal profile; terminal O/OXT values come from CALA.
    // All bundled ffxml values are represented here in Angstrom and radians.
    const Reconstruction_profile profiles[] = {
        {"Amber ff14SB",
         1.526, radians(109.7), radians(111.1),
         1.229, radians(120.4),
         1.250, radians(117.0)},
        {"CHARMM36",
         1.538, radians(113.5), radians(108.0),
         1.230, radians(121.0),
         1.260, radians(118.0)}
    };

    for(const Reconstruction_profile& profile : profiles)
    {
        const std::string prefix = std::string(profile.name) + ' ';
        const std::optional<Point_3> cb = Utilities::reconstruct_Cbeta(
            n, ca, c,
            profile.ca_cb_length,
            profile.n_ca_cb_angle,
            profile.cb_ca_c_angle);
        const std::optional<Point_3> o = Utilities::reconstruct_carbonyl_O(
            n, ca, c,
            profile.nonterminal_c_o_length,
            profile.nonterminal_ca_c_o_angle);
        const std::optional<Point_3> o_from_next_n =
            Utilities::reconstruct_carbonyl_O_from_next_N(
                ca, c, next_n,
                profile.nonterminal_c_o_length,
                profile.nonterminal_ca_c_o_angle);
        const std::optional<Point_3> terminal_o =
            Utilities::reconstruct_carbonyl_O(
                n, ca, c,
                profile.terminal_c_o_length,
                profile.terminal_ca_c_o_angle);

        require(cb.has_value(), prefix + "Cbeta reconstruction failed");
        require(o.has_value(), prefix + "carbonyl-O reconstruction failed");
        require(o_from_next_n.has_value(),
                prefix + "next-N carbonyl-O reconstruction failed");
        require(terminal_o.has_value(),
                prefix + "terminal carbonyl-O reconstruction failed");
        if(!cb || !o || !o_from_next_n || !terminal_o)
            continue;

        const std::optional<Point_3> oxt = Utilities::reconstruct_terminal_OXT(
            ca, c, *terminal_o,
            profile.terminal_c_o_length,
            profile.terminal_ca_c_o_angle);
        require(oxt.has_value(), prefix + "terminal-OXT reconstruction failed");
        if(!oxt)
            continue;

        require(finite_point(*cb), prefix + "Cbeta is non-finite");
        require_close(distance(ca, *cb), profile.ca_cb_length, 1e-9,
                      prefix + "Cbeta has an incorrect CA-CB length");
        require_close(angle_at(n, ca, *cb), profile.n_ca_cb_angle, 1e-9,
                      prefix + "Cbeta has an incorrect N-CA-CB angle");
        require_close(angle_at(*cb, ca, c), profile.cb_ca_c_angle, 1e-9,
                      prefix + "Cbeta has an incorrect CB-CA-C angle");
        require(signed_tetrahedron_volume_six(n, c, ca, *cb) > 0.0,
                prefix + "Cbeta selected negative chirality");

        require(finite_point(*o), prefix + "carbonyl O is non-finite");
        require_close(distance(c, *o), profile.nonterminal_c_o_length, 1e-9,
                      prefix + "carbonyl O has an incorrect C-O length");
        require_close(angle_at(ca, c, *o),
                      profile.nonterminal_ca_c_o_angle, 1e-9,
                      prefix + "carbonyl O has an incorrect CA-C-O angle");
        require_coplanar(c, ca, n, *o,
                         prefix + "carbonyl O is outside the N-CA-C plane");
        require_opposite_sides(c, ca, n, *o,
                               prefix + "carbonyl O is on the N side of CA-C");

        require(finite_point(*o_from_next_n),
                prefix + "next-N carbonyl O is non-finite");
        require_close(distance(c, *o_from_next_n),
                      profile.nonterminal_c_o_length, 1e-9,
                      prefix + "next-N carbonyl O has an incorrect C-O length");
        require_close(angle_at(ca, c, *o_from_next_n),
                      profile.nonterminal_ca_c_o_angle, 1e-9,
                      prefix + "next-N carbonyl O has an incorrect CA-C-O angle");
        require_coplanar(c, ca, next_n, *o_from_next_n,
                         prefix + "next-N carbonyl O is outside the peptide plane");
        require_opposite_sides(c, ca, next_n, *o_from_next_n,
                               prefix + "carbonyl O is on the next-N side of CA-C");

        require(finite_point(*terminal_o),
                prefix + "terminal carbonyl O is non-finite");
        require_close(distance(c, *terminal_o),
                      profile.terminal_c_o_length, 1e-9,
                      prefix + "terminal carbonyl O has an incorrect C-O length");
        require_close(angle_at(ca, c, *terminal_o),
                      profile.terminal_ca_c_o_angle, 1e-9,
                      prefix + "terminal carbonyl O has an incorrect CA-C-O angle");
        require(std::fabs(distance(c, *terminal_o) - distance(c, *o)) > 1e-3,
                prefix + "terminal and nonterminal C-O lengths did not differ");

        require(finite_point(*oxt), prefix + "terminal OXT is non-finite");
        require_close(distance(c, *oxt), profile.terminal_c_o_length, 1e-9,
                      prefix + "terminal OXT has an incorrect C-OXT length");
        require_close(angle_at(ca, c, *oxt),
                      profile.terminal_ca_c_o_angle, 1e-9,
                      prefix + "terminal OXT has an incorrect CA-C-OXT angle");
        require_coplanar(c, ca, *terminal_o, *oxt,
                         prefix + "terminal OXT is outside the carboxyl plane");
        require_opposite_sides(c, ca, *terminal_o, *oxt,
                               prefix + "terminal OXT is on the O side of CA-C");
        require_close(angle_at(*terminal_o, c, *oxt),
                      2.0 * std::acos(-1.0) -
                          2.0 * profile.terminal_ca_c_o_angle,
                      1e-9,
                      prefix + "terminal O-C-OXT angle is not emergent");
    }
}

void test_Cbeta_reconstruction_is_rigid_transform_covariant()
{
    const Point_3 n(-0.677, -1.230, -0.491);
    const Point_3 ca(-0.001, 0.064, -0.491);
    const Point_3 c(1.499, -0.110, -0.491);
    const double ca_cb_length = 1.526;
    const double n_ca_cb_angle = radians(109.7);
    const double cb_ca_c_angle = radians(111.1);

    const std::optional<Point_3> cb = Utilities::reconstruct_Cbeta(
        n, ca, c, ca_cb_length, n_ca_cb_angle, cb_ca_c_angle);
    const std::optional<Point_3> transformed_cb = Utilities::reconstruct_Cbeta(
        rigid_transform(n), rigid_transform(ca), rigid_transform(c),
        ca_cb_length, n_ca_cb_angle, cb_ca_c_angle);

    require(cb.has_value(), "reference Cbeta reconstruction failed");
    require(transformed_cb.has_value(),
            "rigidly transformed Cbeta reconstruction failed");
    if(cb && transformed_cb)
        require_same_point(*transformed_cb, rigid_transform(*cb),
                           "Cbeta reconstruction is not rigid-transform covariant");
}

void test_residue_Cbeta_filtering()
{
    require(Utilities::residue_has_Cbeta("ALA"),
            "ALA should have a reconstructed Cbeta");
    require(!Utilities::residue_has_Cbeta("GLY"),
            "uppercase GLY should not have a reconstructed Cbeta");
    require(!Utilities::residue_has_Cbeta("gly"),
            "lowercase gly should not have a reconstructed Cbeta");
    require(!Utilities::residue_has_Cbeta("gLy"),
            "mixed-case gLy should not have a reconstructed Cbeta");
}

void test_invalid_geometry_returns_nullopt()
{
    const Point_3 n(-0.677, -1.230, -0.491);
    const Point_3 ca(-0.001, 0.064, -0.491);
    const Point_3 c(1.499, -0.110, -0.491);
    const Point_3 next_n(2.311, 0.711, -1.400);
    const double pi = std::acos(-1.0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();

    require(!Utilities::reconstruct_Cbeta(
                n, ca, c, 0.0, radians(109.7), radians(111.1)),
            "Cbeta reconstruction accepted a zero length");
    require(!Utilities::reconstruct_Cbeta(
                n, ca, c, 1.526, nan, radians(111.1)),
            "Cbeta reconstruction accepted a NaN angle");
    require(!Utilities::reconstruct_carbonyl_O(
                n, ca, c, -1.229, radians(120.4)),
            "carbonyl-O reconstruction accepted a negative length");
    require(!Utilities::reconstruct_carbonyl_O(n, ca, c, 1.229, 0.0),
            "carbonyl-O reconstruction accepted a zero angle");
    require(!Utilities::reconstruct_carbonyl_O_from_next_N(
                ca, c, next_n, infinity, radians(120.4)),
            "next-N carbonyl-O reconstruction accepted an infinite length");
    require(!Utilities::reconstruct_carbonyl_O_from_next_N(
                ca, c, next_n, 1.229, pi),
            "next-N carbonyl-O reconstruction accepted a straight angle");
    require(!Utilities::reconstruct_terminal_OXT(
                ca, c, n, 0.0, radians(117.0)),
            "terminal-OXT reconstruction accepted a zero length");
    require(!Utilities::reconstruct_terminal_OXT(ca, c, n, 1.250, nan),
            "terminal-OXT reconstruction accepted a NaN angle");
}

void test_nonfinite_points_return_nullopt()
{
    const Point_3 n(-0.677, -1.230, -0.491);
    const Point_3 ca(-0.001, 0.064, -0.491);
    const Point_3 c(1.499, -0.110, -0.491);
    const Point_3 next_n(2.311, 0.711, -1.400);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();
    const Point_3 nan_point(nan, 0.0, 0.0);
    const Point_3 infinite_point(0.0, infinity, 0.0);

    require(!Utilities::reconstruct_Cbeta(
                nan_point, ca, c, 1.526, radians(109.7), radians(111.1)),
            "Cbeta reconstruction accepted a non-finite N point");
    require(!Utilities::reconstruct_carbonyl_O(
                n, infinite_point, c, 1.229, radians(120.4)),
            "carbonyl-O reconstruction accepted a non-finite CA point");
    require(!Utilities::reconstruct_carbonyl_O_from_next_N(
                ca, c, nan_point, 1.229, radians(120.4)),
            "next-N carbonyl-O reconstruction accepted a non-finite selector point");
    require(!Utilities::reconstruct_terminal_OXT(
                ca, c, infinite_point, 1.250, radians(117.0)),
            "terminal-OXT reconstruction accepted a non-finite O point");
}

void test_regular_Cbeta_constraint_handling()
{
    const Point_3 ca(0.0, 0.0, 0.0);
    const Point_3 n(1.0, 0.0, 0.0);
    const Point_3 c(0.0, 1.0, 0.0);
    const Point_3 near_collinear_c(1.0, 1e-7, 0.0);

    require(!Utilities::reconstruct_Cbeta(
                n, ca, c, 1.5, radians(10.0), radians(10.0)),
            "Cbeta reconstruction accepted incompatible angles at a regular frame");
    require(!Utilities::reconstruct_Cbeta(
                n, ca, near_collinear_c,
                1.5, radians(60.0), radians(120.0)),
            "Cbeta reconstruction accepted incompatible angles at a near-collinear frame");

    const std::optional<Point_3> near_collinear_cb =
        Utilities::reconstruct_Cbeta(
            n, ca, near_collinear_c,
            1.5, radians(60.0), radians(60.0));
    require(near_collinear_cb.has_value(),
            "Cbeta reconstruction rejected compatible near-collinear constraints");
    if(near_collinear_cb)
    {
        require_close(distance(ca, *near_collinear_cb), 1.5, 1e-9,
                      "near-collinear Cbeta has an incorrect CA-CB length");
        require_close(angle_at(n, ca, *near_collinear_cb),
                      radians(60.0), 1e-9,
                      "near-collinear Cbeta has an incorrect N-CA-CB angle");
        require_close(angle_at(*near_collinear_cb, ca, near_collinear_c),
                      radians(60.0), 1e-9,
                      "near-collinear Cbeta has an incorrect CB-CA-C angle");
        require(signed_tetrahedron_volume_six(
                    n, near_collinear_c, ca, *near_collinear_cb) > 0.0,
                "near-collinear Cbeta selected negative chirality");
    }

    require(!Utilities::reconstruct_Cbeta(
                n, ca, c, 1.5, radians(60.0), radians(30.0)),
            "Cbeta reconstruction accepted a zero-chirality solution");
}

void test_terminal_OXT_uses_supplied_geometry()
{
    const Point_3 n(-0.677, -1.230, -0.491);
    const Point_3 ca(-0.001, 0.064, -0.491);
    const Point_3 c(1.499, -0.110, -0.491);
    const std::optional<Point_3> o = Utilities::reconstruct_carbonyl_O(
        n, ca, c, 1.229, radians(120.4));
    require(o.has_value(), "synthetic OXT selector reconstruction failed");
    if(!o)
        return;

    const double c_oxt_length = 1.411;
    const double ca_c_oxt_angle = radians(104.3);
    const std::optional<Point_3> oxt = Utilities::reconstruct_terminal_OXT(
        ca, c, *o, c_oxt_length, ca_c_oxt_angle);
    require(oxt.has_value(), "synthetic OXT reconstruction failed");
    if(!oxt)
        return;

    require_close(distance(c, *oxt), c_oxt_length, 1e-9,
                  "synthetic OXT ignored its supplied C-OXT length");
    require_close(angle_at(ca, c, *oxt), ca_c_oxt_angle, 1e-9,
                  "synthetic OXT ignored its supplied CA-C-OXT angle");
    require_coplanar(c, ca, *o, *oxt,
                     "synthetic OXT is outside the selector plane");
    require_opposite_sides(c, ca, *o, *oxt,
                           "synthetic OXT is on the selector-O side of CA-C");
}

void test_fallback_case(const std::string& name,
                        const Point_3& n,
                        const Point_3& ca,
                        const Point_3& c,
                        const Point_3& next_n,
                        const Point_3& existing_o,
                        bool reference_angles_are_meaningful)
{
    const double ca_cb_length = 1.777;
    const double c_o_length = 1.333;
    const double c_oxt_length = 1.411;
    const double n_ca_cb_angle = radians(109.7);
    const double cb_ca_c_angle = radians(111.1);
    const double ca_c_o_angle = radians(120.4);
    const double ca_c_oxt_angle = radians(117.0);

    const std::optional<Point_3> cb_first = Utilities::reconstruct_Cbeta(
        n, ca, c, ca_cb_length, n_ca_cb_angle, cb_ca_c_angle);
    const std::optional<Point_3> cb_second = Utilities::reconstruct_Cbeta(
        n, ca, c, ca_cb_length, n_ca_cb_angle, cb_ca_c_angle);
    const std::optional<Point_3> o_first = Utilities::reconstruct_carbonyl_O(
        n, ca, c, c_o_length, ca_c_o_angle);
    const std::optional<Point_3> o_second = Utilities::reconstruct_carbonyl_O(
        n, ca, c, c_o_length, ca_c_o_angle);
    const std::optional<Point_3> next_o_first =
        Utilities::reconstruct_carbonyl_O_from_next_N(
            ca, c, next_n, c_o_length, ca_c_o_angle);
    const std::optional<Point_3> next_o_second =
        Utilities::reconstruct_carbonyl_O_from_next_N(
            ca, c, next_n, c_o_length, ca_c_o_angle);
    const std::optional<Point_3> oxt_first = Utilities::reconstruct_terminal_OXT(
        ca, c, existing_o, c_oxt_length, ca_c_oxt_angle);
    const std::optional<Point_3> oxt_second = Utilities::reconstruct_terminal_OXT(
        ca, c, existing_o, c_oxt_length, ca_c_oxt_angle);

    require(cb_first.has_value(), name + " fallback Cbeta failed");
    require(cb_second.has_value(), name + " repeated fallback Cbeta failed");
    require(o_first.has_value(), name + " fallback carbonyl O failed");
    require(o_second.has_value(), name + " repeated fallback carbonyl O failed");
    require(next_o_first.has_value(), name + " fallback next-N carbonyl O failed");
    require(next_o_second.has_value(),
            name + " repeated fallback next-N carbonyl O failed");
    require(oxt_first.has_value(), name + " fallback terminal OXT failed");
    require(oxt_second.has_value(), name + " repeated fallback terminal OXT failed");
    if(!cb_first || !cb_second || !o_first || !o_second ||
       !next_o_first || !next_o_second || !oxt_first || !oxt_second)
        return;

    require(finite_point(*cb_first), name + " fallback Cbeta is non-finite");
    require(finite_point(*o_first), name + " fallback carbonyl O is non-finite");
    require(finite_point(*next_o_first),
            name + " fallback next-N carbonyl O is non-finite");
    require(finite_point(*oxt_first), name + " fallback terminal OXT is non-finite");

    require_same_point(*cb_first, *cb_second,
                       name + " fallback Cbeta is not deterministic");
    require_same_point(*o_first, *o_second,
                       name + " fallback carbonyl O is not deterministic");
    require_same_point(*next_o_first, *next_o_second,
                       name + " fallback next-N carbonyl O is not deterministic");
    require_same_point(*oxt_first, *oxt_second,
                       name + " fallback terminal OXT is not deterministic");

    require_close(distance(ca, *cb_first), ca_cb_length, 1e-9,
                  name + " fallback Cbeta has an incorrect CA-CB length");
    require_close(distance(c, *o_first), c_o_length, 1e-9,
                  name + " fallback carbonyl O has an incorrect C-O length");
    require_close(distance(c, *next_o_first), c_o_length, 1e-9,
                  name + " fallback next-N carbonyl O has an incorrect C-O length");
    require_close(distance(c, *oxt_first), c_oxt_length, 1e-9,
                  name + " fallback terminal OXT has an incorrect C-OXT length");

    if(reference_angles_are_meaningful)
    {
        require_close(angle_at(n, ca, *cb_first), n_ca_cb_angle, 1e-9,
                      name + " fallback Cbeta ignored the N-CA-CB angle");
        require_close(angle_at(ca, c, *o_first), ca_c_o_angle, 1e-9,
                      name + " fallback carbonyl O ignored the CA-C-O angle");
        require_close(angle_at(ca, c, *next_o_first), ca_c_o_angle, 1e-9,
                      name + " fallback next-N O ignored the CA-C-O angle");
        require_close(angle_at(ca, c, *oxt_first), ca_c_oxt_angle, 1e-9,
                      name + " fallback OXT ignored the CA-C-OXT angle");
    }
}

void test_degenerate_fallback_geometry()
{
    const Point_3 coincident(2.0, -3.0, 4.0);
    test_fallback_case("coincident",
                       coincident, coincident, coincident, coincident, coincident,
                       false);

    const Point_3 n(0.0, 0.0, 0.0);
    const Point_3 ca(1.0, 0.0, 0.0);
    const Point_3 c(2.0, 0.0, 0.0);
    const Point_3 next_n(3.0, 0.0, 0.0);
    const Point_3 existing_o(3.0, 0.0, 0.0);
    test_fallback_case("collinear", n, ca, c, next_n, existing_o, true);

    const std::optional<Point_3> c_only_cb = Utilities::reconstruct_Cbeta(
        ca, ca, c, 1.777, radians(109.7), radians(111.1));
    require(c_only_cb.has_value(),
            "Cbeta fallback failed when only the C direction was meaningful");
    if(c_only_cb)
    {
        require_close(distance(ca, *c_only_cb), 1.777, 1e-9,
                      "C-only Cbeta fallback has an incorrect CA-CB length");
        require_close(angle_at(*c_only_cb, ca, c), radians(111.1), 1e-9,
                      "C-only Cbeta fallback ignored the CB-CA-C angle");
    }

    const std::optional<Point_3> n_only_cb = Utilities::reconstruct_Cbeta(
        n, ca, ca, 1.777, radians(109.7), radians(111.1));
    require(n_only_cb.has_value(),
            "Cbeta fallback failed when only the N direction was meaningful");
    if(n_only_cb)
    {
        require_close(distance(ca, *n_only_cb), 1.777, 1e-9,
                      "N-only Cbeta fallback has an incorrect CA-CB length");
        require_close(angle_at(n, ca, *n_only_cb), radians(109.7), 1e-9,
                      "N-only Cbeta fallback ignored the N-CA-CB angle");
    }
}

} // namespace

int main()
{
    test_public_aliases();
    test_Cbeta_embedding_with_ala5_reference();
    test_derived_atom_reconstruction_profiles();
    test_Cbeta_reconstruction_is_rigid_transform_covariant();
    test_residue_Cbeta_filtering();
    test_invalid_geometry_returns_nullopt();
    test_nonfinite_points_return_nullopt();
    test_regular_Cbeta_constraint_handling();
    test_terminal_OXT_uses_supplied_geometry();
    test_degenerate_fallback_geometry();

    if(failure_count != 0)
    {
        std::cerr << failure_count << " molecular-coordinate check(s) failed" << std::endl;
        return 1;
    }

    std::cout << "[PASS] test_molecular_coordinates_utilities" << std::endl;
    return 0;
}
