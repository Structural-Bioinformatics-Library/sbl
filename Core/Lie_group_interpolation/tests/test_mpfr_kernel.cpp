#include <SBL/GT/MPFRKernel.hpp>
#include <SBL/GT/SE3.hpp>
#include <catch2/catch_test_macros.hpp>
#include <array>

namespace {
using F = CGAL::Gmpfr;

// Raw MPFR at 1024 bits is an independent oracle: no kernel functions or
// SO3/SE3 implementation are used to construct the expected coordinates.
F reference(long value = 0) { return F(value, std::round_to_nearest, 1024); }
F power_of_two(long exponent, mpfr_prec_t bits) {
    F result(0, std::round_to_nearest, bits);
    mpfr_set_ui_2exp(result.fr(), 1, exponent, MPFR_RNDN);
    return result;
}
using Unary = int (*)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);

template <typename K>
void check_scalar_operations() {
    const auto precision_before = F::get_default_precision();
    const auto rounding_before = F::get_default_rndmode();
    const std::array<Unary, 5> operations{{mpfr_sin, mpfr_cos, mpfr_sqrt,
                                        mpfr_acos, mpfr_abs}};
    const std::array<F (*)(const F&), 5> actual_operations{{
        K::sin, K::cos, K::sqrt, K::acos, K::abs}};
    for (const mpfr_prec_t bits : {mpfr_prec_t(53), mpfr_prec_t(768)}) {
        F x(0, std::round_to_nearest, bits);
        mpfr_set_str(x.fr(), "0.3123456789012345678901234567890123456789", 10, MPFR_RNDN);
        for (std::size_t i = 0; i < operations.size(); ++i) {
            const F actual = actual_operations[i](x);
            REQUIRE(actual.get_precision() == std::max(bits, K::precision_bits));
            F expected = reference();
            operations[i](expected.fr(), x.fr(), MPFR_RNDN);
            // Correctly round the 1024-bit reference at the result precision.
            REQUIRE(actual == F(expected, std::round_to_nearest, actual.get_precision()));
        }
        const F y = K::from_double(-0.75);
        for (bool swap_arguments : {false, true}) {
            const F actual = swap_arguments ? K::atan2(x, y) : K::atan2(y, x);
            F expected = reference();
            mpfr_atan2(expected.fr(), swap_arguments ? x.fr() : y.fr(),
                       swap_arguments ? y.fr() : x.fr(), MPFR_RNDN);
            REQUIRE(actual.get_precision() == std::max(bits, K::precision_bits));
            REQUIRE(actual == F(expected, std::round_to_nearest, actual.get_precision()));
        }
    }
    const F input = K::from_double(0.125);
    REQUIRE(input.get_precision() == K::precision_bits);
    REQUIRE(K::to_double(input) == 0.125);
    REQUIRE(K::epsilon() == power_of_two(1 - K::precision_bits, K::precision_bits));
    REQUIRE(K::epsilon().get_precision() == K::precision_bits);
    REQUIRE(F::get_default_precision() == precision_before);
    REQUIRE(F::get_default_rndmode() == rounding_before);
}

// Rodrigues' formula expanded into scalar operations at reference precision.
std::array<F, 3> rodrigues_reference(const std::array<F, 3>& axis,
                                   const F& angle, const std::array<F, 3>& point,
                                   const std::array<F, 3>& translation) {
    F norm = reference(), temporary = reference();
    for (int i = 0; i < 3; ++i) {
        mpfr_mul(temporary.fr(), axis[i].fr(), axis[i].fr(), MPFR_RNDN);
        mpfr_add(norm.fr(), norm.fr(), temporary.fr(), MPFR_RNDN);
    }
    mpfr_sqrt(norm.fr(), norm.fr(), MPFR_RNDN);
    std::array<F, 3> unit{{reference(), reference(), reference()}};
    F dot = reference();
    for (int i = 0; i < 3; ++i) {
        mpfr_div(unit[i].fr(), axis[i].fr(), norm.fr(), MPFR_RNDN);
        mpfr_mul(temporary.fr(), unit[i].fr(), point[i].fr(), MPFR_RNDN);
        mpfr_add(dot.fr(), dot.fr(), temporary.fr(), MPFR_RNDN);
    }
    F sine = reference(), cosine = reference(), one_minus_cosine = reference();
    mpfr_sin_cos(sine.fr(), cosine.fr(), angle.fr(), MPFR_RNDN);
    mpfr_ui_sub(one_minus_cosine.fr(), 1, cosine.fr(), MPFR_RNDN);
    std::array<F, 3> result{{reference(), reference(), reference()}};
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        F cross = reference(), axial = reference();
        mpfr_mul(cross.fr(), unit[j].fr(), point[k].fr(), MPFR_RNDN);
        mpfr_mul(temporary.fr(), unit[k].fr(), point[j].fr(), MPFR_RNDN);
        mpfr_sub(cross.fr(), cross.fr(), temporary.fr(), MPFR_RNDN);
        mpfr_mul(cross.fr(), cross.fr(), sine.fr(), MPFR_RNDN);
        mpfr_mul(axial.fr(), unit[i].fr(), dot.fr(), MPFR_RNDN);
        mpfr_mul(axial.fr(), axial.fr(), one_minus_cosine.fr(), MPFR_RNDN);
        mpfr_mul(result[i].fr(), point[i].fr(), cosine.fr(), MPFR_RNDN);
        mpfr_add(result[i].fr(), result[i].fr(), cross.fr(), MPFR_RNDN);
        mpfr_add(result[i].fr(), result[i].fr(), axial.fr(), MPFR_RNDN);
        mpfr_add(result[i].fr(), result[i].fr(), translation[i].fr(), MPFR_RNDN);
    }
    return result;
}

template <typename K>
void check_geometry() {
    using V = typename K::Vector3;
    using R = SBL::GT::T_SO3<K>;
    using T = SBL::GT::T_SE3<K>;
    const auto precision_before = F::get_default_precision();
    const auto rounding_before = F::get_default_rndmode();
    const V axis(K::from_double(2), K::from_double(-3), K::from_double(4));
    const V point(K::from_double(3), K::from_double(-2), K::from_double(7));
    const V translation(K::from_double(1), K::from_double(2), K::from_double(-3));
    F pi = reference();
    mpfr_const_pi(pi.fr(), MPFR_RNDN);
    const F epsilon = K::epsilon();
    // Tiny rotation remains far below double precision, but above kernel epsilon.
    const F tiny = power_of_two(-K::precision_bits / 2, K::precision_bits);
    const std::array<F, 5> angles{{K::from_double(0), tiny,
        K::from_double(0.75), F(pi, std::round_to_nearest, K::precision_bits),
        F(pi * F(9), std::round_to_nearest, K::precision_bits)}};
    for (const auto& angle : angles) {
        const R rotation(axis, angle);
        const T transform(rotation, translation);
        const V actual = transform.act_on(point);
        const auto expected = rodrigues_reference(
            {{axis[0], axis[1], axis[2]}}, angle,
            {{point[0], point[1], point[2]}},
            {{translation[0], translation[1], translation[2]}});
        for (int i = 0; i < 3; ++i) {
            REQUIRE(actual[i].get_precision() >= K::precision_bits);
            REQUIRE(K::abs(actual[i] - expected[i]) <= F(256) * epsilon);
            REQUIRE(K::abs(transform.inverse().act_on(actual)[i] - point[i])
                    <= F(512) * epsilon);
        }
        REQUIRE(K::abs(rotation.quaternion().squaredNorm() - F(1)) <= F(64) * epsilon);
        REQUIRE(K::abs(rotation.act_on(point).squaredNorm() - point.squaredNorm())
                <= F(2048) * epsilon);
        REQUIRE(K::abs(rotation.matrix().determinant() - F(1)) <= F(256) * epsilon);
    }
    const R small(axis, tiny);
    REQUIRE(small.angle() > F(0));
    REQUIRE_FALSE(small.is_identity());
    REQUIRE(small.is_identity(tiny));
    REQUIRE(K::abs(small.angle() - tiny) <= F(64) * epsilon * tiny);
    REQUIRE(T().is_identity());
    const V shift(epsilon * F(4), K::from_double(0), K::from_double(0));
    REQUIRE_FALSE(T(shift).is_identity());
    REQUIRE(T(shift).is_identity(epsilon * F(8)));
    REQUIRE_FALSE(T(small, V::Zero()).is_identity());
    REQUIRE(T(small, V::Zero()).is_identity(tiny));
    REQUIRE(F::get_default_precision() == precision_before);
    REQUIRE(F::get_default_rndmode() == rounding_before);
}
}

TEST_CASE("MPFR Lie kernels preserve precision and match native 1024-bit references") {
    SECTION("128 bits") { check_scalar_operations<SBL::GT::MPFRKernel<128>>(); check_geometry<SBL::GT::MPFRKernel<128>>(); }
    SECTION("256 bits") { check_scalar_operations<SBL::GT::MPFRKernel<256>>(); check_geometry<SBL::GT::MPFRKernel<256>>(); }
    SECTION("512 bits") { check_scalar_operations<SBL::GT::MPFRKernel<512>>(); check_geometry<SBL::GT::MPFRKernel<512>>(); }
}

TEST_CASE("Double identity predicates honor the supplied tolerance") {
    using K = SBL::GT::Double_kernel;
    using R = SBL::GT::T_SO3<K>;
    using T = SBL::GT::T_SE3<K>;
    REQUIRE(T().is_identity());
    const R rotation(K::Vector3(0, 0, 1), 1e-5);
    REQUIRE_FALSE(rotation.is_identity());
    REQUIRE(rotation.is_identity(1e-4));
    REQUIRE_FALSE(T(rotation, K::Vector3::Zero()).is_identity());
    REQUIRE(T(rotation, K::Vector3::Zero()).is_identity(1e-4));
    REQUIRE_FALSE(T(K::Vector3(1e-5, 0, 0)).is_identity());
    REQUIRE(T(K::Vector3(1e-5, 0, 0)).is_identity(1e-4));
    REQUIRE(K::to_double(K::from_double(0.125)) == 0.125);
}

TEST_CASE("Native scalar conversions preserve the selected floating-point type") {
    using Native = SBL::GT::FloatingPointKernel<long double>;
    using MP = SBL::GT::MPFRKernel<128>;
    static_assert(SBL::GT::LieKernel<Native>);
    static_assert(std::same_as<Native::FT, long double>);
    const auto precision_before = F::get_default_precision();
    const auto rounding_before = F::get_default_rndmode();
    // x86 long double can expose silent double narrowing. On arm64 macOS it
    // has only 53 mantissa bits; still test its actual native precision there.
    constexpr int exponent = std::min(60, std::numeric_limits<long double>::digits - 1);
    const long double extended = 1.0L + std::scalbn(1.0L, -exponent);
    REQUIRE(extended > 1.0L);
    REQUIRE(Native::from_scalar(extended) == extended);
    REQUIRE(Native::to_scalar<long double>(extended) == extended);
    const F imported = MP::from_scalar(extended);
    REQUIRE(imported.get_precision() == 128);
    REQUIRE(MP::to_scalar<long double>(imported) == extended);
    if constexpr (std::numeric_limits<long double>::digits > 60) {
        REQUIRE(static_cast<long double>(static_cast<double>(extended)) != extended);
        REQUIRE(imported != MP::from_double(static_cast<double>(extended)));
    }
    REQUIRE(Native::sqrt(extended * extended) == extended);
    REQUIRE(Native::sin(extended) == std::sin(extended));
    REQUIRE(Native::cos(extended) == std::cos(extended));
    REQUIRE(Native::atan2(extended, 1.0L) == std::atan2(extended, 1.0L));
    REQUIRE(Native::acos(0.5L) == std::acos(0.5L));
    REQUIRE(Native::abs(-extended) == extended);
    REQUIRE(Native::epsilon() == std::numeric_limits<long double>::epsilon());
    const float single = std::nextafter(1.0f, 2.0f);
    const double ordinary = std::nextafter(1.0, 2.0);
    REQUIRE(MP::from_scalar(single).get_precision() == 128);
    REQUIRE(MP::to_scalar<float>(MP::from_scalar(single)) == single);
    REQUIRE(MP::from_scalar(ordinary).get_precision() == 128);
    REQUIRE(MP::to_scalar<double>(MP::from_scalar(ordinary)) == ordinary);
    REQUIRE(MP::to_double(MP::from_double(ordinary)) == ordinary);
    // A 128-bit value just above a float midpoint must round directly to float,
    // rather than first rounding to double (which would land on the midpoint).
    const F midpoint_plus = MP::from_double(1.0) + power_of_two(-24, 128)
                                                 + power_of_two(-100, 128);
    REQUIRE(MP::to_scalar<float>(midpoint_plus) == single);
    REQUIRE(F::get_default_precision() == precision_before);
    REQUIRE(F::get_default_rndmode() == rounding_before);
}
