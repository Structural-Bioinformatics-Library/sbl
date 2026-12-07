# Memo: `T_SE3_representation`, speed and precision of Gmpfr

*Date:* 2026-09-10. *Branch:* `exp/NS` at `6880ff45a9`. *Author:* N. Feyeux, with measurements run by Claude Code.
*Scope:* what `T_SE3_representation<double, CGAL::Gmpfr>` costs compared with `T_Screw_motion<Double_kernel>`, why, and whether the Gmpfr arithmetic delivers more precision. Nothing in the library was modified. All numbers below were re-measured on the commit above.

---

## Summary

1. **Gmpfr costs about 500x in speed, and the matrix formulation costs almost nothing.** `T_SE3_representation<double, Gmpfr>` is about 500x slower than `T_Screw_motion<Double_kernel>`. The same class instantiated as `<double, double>` is only 1.2 to 1.3x slower than `Screw_motion`.
2. **Gmpfr gives no extra precision here.** The Gmpfr and double instantiations agree to about 1e-11. Every `sin`, `cos` and `acos` taken on a `Gmpfr` drops back to double precision, however many bits the rest of the computation carries.
3. **In the default build, trig on a `Gmpfr` is less accurate than `std::sin`.** `Trigonometric_interval_kernel_boost.hpp` returns about 51 correct bits in a number labelled as 512 bits. The MPFI variant returns 54 bits. MPFR itself can return all 512 bits.
4. **The build flag changes the numbers.** Which kernel a target compiles depends on whether it lists `MPFI` in `SBL_USE_LIBS`, so the same source gives results that differ in the last 1 or 2 digits from one target to another.
5. **What this affects today:** the TLC solver, used by `Tripeptide_loop_closure` and by every `Loop_sampling` binary. No live code currently calls `T_SE3_representation::interpolate`.

---

## 1. Speed: `T_SE3_representation` vs `T_Screw_motion`

Three versions compute the same SE(3) geodesic:

| | formulation | scalars |
|---|---|---|
| A `T_SE3_representation<double, CGAL::Gmpfr>` | 3x3 rotation matrix, `SO3log`, Eberly's formulas | MPFR (512 bits, see §2) |
| B `T_SE3_representation<double, double>` | same code | IEEE double |
| C `T_Screw_motion<Double_kernel>` | quaternion, `G(t) = exp(t xi) G0` | IEEE double |

B is the control. Comparing A with B isolates the effect of the number type, and comparing B with C isolates the effect of the formulation.

**All three compute the same result.** Maximum deviation from A over 20 motions and 7 values of t:

| | max abs. rotation-matrix entry | max abs. translation |
|---|---|---|
| B `<double,double>` | 1.96e-12 | 9.98e-12 |
| C `Screw_motion` | 2.58e-12 | 1.31e-11 |

**Timings** (200 random pose pairs, range over 3 runs):

| | single query, setup included | 50 samples per motion, setup amortized |
|---|---|---|
| A `<double, Gmpfr>` | 73 to 78 µs | 32.2 to 32.8 µs per sample |
| B `<double, double>` | 0.15 to 0.19 µs | 0.055 to 0.057 µs per sample |
| C `Screw_motion` | 0.12 to 0.14 µs | 0.047 to 0.050 µs per sample |

| ratio | single query | batched |
|---|---|---|
| A / B (**number type only**) | x418 to x487 | x574 to x600 |
| B / C (**formulation only**) | x1.31 to x1.33 | x1.16 to x1.17 |

**Two notes on `SE3_representation.hpp` itself:**

- `interpolate(other, t)` (line 178) recomputes `SO3log` and `get_Vinverse` on every call. The batched overload (line 195) computes them once, which is why a single query costs about 2.4x a batched sample.
- `<double, double>` only compiles because four members are never instantiated. `rotation()`, `translation()`, `matrix()` and `operator<<` (lines 168, 171, 174, 199-200) call `x.to_double()`, which `double` does not have. The benchmark reads the public members `m_rotation_matrix` and `m_translation_vector` (lines 146-147) directly. Writing `CGAL::to_double(x)` instead would make `<double, double>` a supported instantiation.

---

## 2. Why Gmpfr is slow

`CGAL::Gmpfr` is CGAL's C++ wrapper around MPFR's `mpfr_t`, a software floating-point number whose mantissa is allocated on the heap. Three separate costs add up:

| one multiplication | ns | step |
|---|---|---|
| `double a*b` | 0.2 | hardware |
| `mpfr_mul`, 53 bits, preallocated | 6.8 | **software instead of hardware** (x30) |
| `mpfr_mul`, 512 bits, preallocated | 57.4 | **a mantissa about 10x larger** (x8.5) |
| `CGAL::Gmpfr a*b`, 53 bits | 43.4 | adds a heap temporary |
| `CGAL::Gmpfr a*b`, 512 bits *(what SBL runs)* | 90.4 | both of the above |
| `CGAL::Gmpfr(double)`, construct and destroy only | 41.5 | cost of the temporary alone |

1. **Software arithmetic.** An `mpfr_mul` is a function call that loops over limbs and handles normalization, rounding and the exponent. It cannot be inlined or vectorized. This cost is inherent to MPFR.
2. **512 bits by default.** CGAL's constructor from `double` (`/usr/include/CGAL/GMP/Gmpfr_type.h:321`) calls `mpfr_init2(fr(), mp_bits_per_limb*sizeof(_type))`, which is 64 x 8 = **512 bits**, to hold a value that has 53 significant bits. Arithmetic results take `max(prec(a), prec(b), default)` (`CGAL_GMPFR_MEMBER_PREC_2`), so 512 bits spreads to every later value. `Gmpfr::get_default_precision()` is 53, but values built from a `double` do not use it.
3. **One heap allocation per operation.** Each `c = a*b` creates a reference-counted `Gmpfr` temporary: `malloc`, `mpfr_init2`, `free`.

Transcendental functions cost more still, because MPFR guarantees correct rounding:

| `sin` | ns |
|---|---|
| `std::sin` | 3.9 |
| `mpfr_sin`, 53 bits, preallocated | 598 |
| one `invoke_mpfr` call (init, sin, get_d, clear) | 649 |

---

## 3. Precision of `sin`, `cos` and `acos` on a `Gmpfr`

### Two number types and an interval

| | what it is | precision |
|---|---|---|
| `double` | IEEE 754, hardware | 53 bits |
| `CGAL::Gmpfr` | wrapper around MPFR `mpfr_t` | arbitrary |
| `boost::numeric::interval<double, full_rounding>` | **a pair of doubles** `[lo, hi]` that encloses the true value | 53 bits |

The third type is not a high-precision number. MPFR appears in it only through `full_rounding::invoke_mpfr` (`Core/Spherical_kernel_extension_3/include/SBL/GT/Trigonometric_interval_kernel_boost.hpp:92`). That function calls `mpfr_init_set_d` at MPFR's default 53 bits and returns a `double` rounded down or up, which yields a guaranteed enclosure of a double-precision result.

### What the boost kernel's Gmpfr overload does

`Trigonometric_interval_kernel_boost.hpp:287-296` (`Get_sinus`) is shown below. `Get_cosine` at `:257` and `Get_arc_cosinus` at `:223` follow the same pattern.

```cpp
CGAL::Gmpfr operator()(const CGAL::Gmpfr& angle) const{
    ...
    v(angle.to_interval().first, angle.to_interval().second);        // Gmpfr -> [double, double]
    v = boost::numeric::sin(v);
    return CGAL::Gmpfr(0.5*(boost::numeric::lower(v) + boost::numeric::upper(v)));  // midpoint -> Gmpfr(double)
}
```

The data flow is `Gmpfr (512 bits) -> [double, double] -> sin -> midpoint -> Gmpfr (512 bits)`. The value passes through `double` in the middle, so the extra bits are lost. Taking the midpoint also discards the enclosure, which was the point of using intervals.

### The MPFI variant

`Trigonometric_interval_kernel_mpfi.hpp` calls MPFR properly (`mpfr_sin` at `:342`, `mpfr_cos` at `:289`, `mpfr_acos` at `:236`). However, it writes into `CGAL::Gmpfr sin;`, which is default-constructed at **53 bits**, so the result is correctly rounded to double precision and no more.

### Measurements

`sin(1/3)`, argument held at 512 bits, compared against a 1200-bit reference:

| path | output precision | correct bits | ns |
|---|---|---|---|
| boost kernel `Get_sinus(Gmpfr)` *(default build)* | 512 | **51.0** | 1253 |
| MPFI kernel `Get_sinus(Gmpfr)` | 53 | **54.0** | 711 |
| `mpfr_sin` into a 53-bit destination | 53 | 54.0 | 682 |
| `mpfr_sin` into a **512-bit** destination | 512 | **512.0** | 3638 |
| `mpfr_sin` into a 1024-bit destination | 1024 | 513.1 (limited by the argument) | 8046 |
| `std::sin` | 53 | 53.0 | 4.1 |

MPFR is not the limitation. Both SBL wrappers discard the extra bits: the boost variant before the computation, the MPFI variant through a destination that is too small.

### The build flag changes the result

`Trigonometric_interval_kernel.hpp` selects the MPFI variant only when `SBL_WITH_MPFI` is defined, which happens only for targets that list `MPFI` in `SBL_USE_LIBS`. Same code, same input, `T_SE3_representation<double, Gmpfr>::interpolate` at t = 0.37:

```
[boost] T = -1.3756204150055937 -2.832544806884898   1.6989015390626621   R00 = 0.74255454861956305
[MPFI ] T = -1.375620415005594  -2.8325448068848988  1.6989015390626621   R00 = 0.74255454861956316
```

Targets that list MPFI: `Applications/Cradle_dynamics`, `Core/Motion_planning` (src and tests), `Core/Distributions`. Targets that do not list it and therefore use the boost kernel: `Core/Tripeptide_loop_closure`, `Core/Loop_sampling`, `Core/Lie_group_interpolation`.

---

## 4. Where trig is taken on a `Gmpfr` (as of `6880ff45a9`)

**Live paths:**

| call site | why the type is `Gmpfr` | reached by |
|---|---|---|
| `Core/Tripeptide_loop_closure/include/SBL/CSB/TLC_solver.hpp:284-322`, about 12 `sin`/`cos`/`acos` calls on `Cnsts.eta/xi/delta/theta` and bond angles | `typedef CGAL::Gmpfr NT;` (`:209`) | `T_TLC_traits<double, CGAL::Gmpfr>` in `sbl-tripeptide-loop-closure.cpp:13`, `sbl-loop-sampling.cpp:99`, `sbl-all-loop-sampling.cpp:12`, `sbl-multiloop-sampling.cpp:12`, `Loop_sampling/tests/test_multiloop_sampler.cpp:20` |
| `MCU::set_coordinates_n<NT>`, `Core/Molecular_coordinates/include/SBL/CSB/Molecular_coordinates_utilities.hpp:149-151` | instantiated with `Gmpfr` from `TLC_solver.hpp:286` | same as above |
| `MCU::get_bond_angle` and `get_torsion_angle`, same file, `:206` and `:221` (`acos`) | explicit `Gmpfr` | TLC engine and module |

None of these targets lists MPFI, so **all of them use the boost kernel: 51-bit trig at about 1.2 µs per call.** TLC then solves a degree-16 polynomial from these constants, where conditioning matters.

Side note on `Molecular_coordinates_utilities.hpp:221`: the `acos` result is stored in a `CGAL::Gmpfi`, and the code then takes `(test.inf()+test.sup())/2`. Both kernel variants return a scalar `Gmpfr`, so this `Gmpfi` always has zero width. The code looks like interval arithmetic but provides no enclosure.

**Code that instantiates `T_SE3_representation<…, Gmpfr>` without calling `interpolate`:**

- `Core/Loop_sampling/include/SBL/CSB/Point_interpolator_for_loop_sampling.hpp:68` and `Constraint_surfaces_intersection_for_loop_sampling.hpp:60`: typedef only, with no remaining calls after the Loop_sampling refactor.
- `Applications/Cradle_dynamics/src/Cradle_dynamics/sbl-cradle-visu-txt.cpp:72, 238`: uses the frame constructor only, which does no trig. The same file (`:259`), `sbl-cradle-interpolate.cpp:62` and `sbl-tmp.cpp:79` still refer to `T_SE3_motion<double, CGAL::Gmpfr>`, a class that no longer exists in the repository.

**Not affected** (no `Gmpfr` instantiation found): `Molecular_potential_energy` and `Molecular_cartesian_coordinates` (`FT` from `Conformation_traits`, double in practice), `Tripeptide_loop_angular_conformation_space` (instantiated with `double`, `Loop.hpp:302`), `Union_of_balls_surface_volume_3`, `Alpha_complex_3_edge_dual_restriction`, `Spherical_kernel_extension_3`. Callers that pass `Interval_nt` get the interval overloads, which is the correct use of the boost kernel.

*Caveat:* this list comes from reading the source. A symbol scan of the objects in `build/` (built before the refactor) found `Get_sinus/Get_cosine::operator()(CGAL::Gmpfr)` in `sbl-tripeptide-loop-closure`, the three `Loop_sampling` binaries and seven `Loop_sampling` tests, which is consistent with the table above. A symbol scan can only show that a function is used: calls that the compiler inlined leave no symbol.

---

## 5. Possible fixes (none applied)

| fix | effect | size |
|---|---|---|
| Boost kernel Gmpfr overloads (`:223, :257, :287`): call `mpfr_acos`, `mpfr_cos` and `mpfr_sin` directly into a destination at `value.get_precision()` | real multiprecision trig, and both variants give the same result | 3 small functions |
| MPFI kernel Gmpfr overloads (`:232, :286, :339`): create the destination at `value.get_precision()` instead of 53 bits | full precision instead of 53 bits | 1 line each |
| `SE3_representation.hpp:168, 171, 174, 199-200`: replace `x.to_double()` with `CGAL::to_double(x)` | `<double, double>` becomes a supported instantiation | 5 lines |
| Decide what precision SE(3) interpolation needs: with trig limited to double precision, `<double, Gmpfr>` costs about 500x for no gain over `<double, double>` or `T_Screw_motion` | speed | design decision |

Fixing the trig functions **will not make things faster**: they account for about 2 of the roughly 200 scalar operations in each `interpolate` call. Switching kernels only moved it from 67.7 to 65.7 µs. The cost comes from 512-bit arithmetic. Precise trig would make the result more accurate, and 512-bit `mpfr_sin` is about 3x slower than the current boost path (3638 ns vs 1253 ns).

---

## 6. How to reproduce

*Machine:* Intel Core Ultra 7 165H, Fedora 42 (Linux 6.19). *Toolchain:* g++ 15.2.1, CGAL 6.0.3, MPFR 4.2.2, GMP 6, Boost 1.83. *Flags:* `-O3 -DNDEBUG -std=gnu++20`.

From the repository root:

```sh
INC="-ICore/Lie_group_interpolation/include -ICore/Spherical_kernel_extension_3/include -I/usr/include/eigen3"
g++ -O3 -DNDEBUG -std=gnu++20 $INC bench_se3.cpp -o bench_se3 -lmpfr -lgmp && ./bench_se3
g++ -O3 -DNDEBUG -std=gnu++20 gmpfr_cost.cpp -o gmpfr_cost -lmpfr -lgmp && ./gmpfr_cost
for F in "" -DSBL_WITH_MPFI; do
  g++ -O3 -DNDEBUG -std=gnu++20 $F $INC trig_precision.cpp -o trig_precision -lmpfr -lgmp -lmpfi && ./trig_precision
done
```

Absolute timings depend on the machine. The ratios and the correct-bit counts should not.

<details><summary><code>bench_se3.cpp</code></summary>

```cpp
// SE(3) geodesic interpolation: representation vs arithmetic backend.
//   A) T_SE3_representation<double, CGAL::Gmpfr>   4x4 matrix, MPFR scalars
//   B) T_SE3_representation<double, double>        4x4 matrix, IEEE double  (control)
//   C) T_Screw_motion<Double_kernel>                 quaternion, IEEE double
// B vs A isolates the number type, B vs C isolates the formulation.
// Note: B only compiles because rotation()/translation()/matrix()/operator<<
// (which call .to_double()) are never instantiated; members are read directly.
#include <eigen3/Eigen/Geometry>
#include <SBL/GT/SE3_representation.hpp>
#include <SBL/GT/Lie_kernel.hpp>
#include <SBL/GT/SE3.hpp>
#include <SBL/GT/SO3.hpp>
#include <SBL/GT/Screw_motion.hpp>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

using K       = SBL::GT::Double_kernel;
using RepG    = SBL::GT::T_SE3_representation<double, CGAL::Gmpfr>;
using RepD    = SBL::GT::T_SE3_representation<double, double>;
using SE3     = SBL::GT::T_SE3<K>;
using SO3     = SBL::GT::T_SO3<K>;
using Vector3 = K::Vector3;
using Matrix3 = K::Matrix3;
using Clock   = std::chrono::steady_clock;
static double ms(Clock::duration d) { return std::chrono::duration<double, std::milli>(d).count(); }

static std::mt19937 rng(20260909);
static Matrix3 random_rotation() {
    std::normal_distribution<double> g(0.0, 1.0);
    Eigen::Quaterniond q(g(rng), g(rng), g(rng), g(rng)); q.normalize();
    return q.toRotationMatrix();
}
static Vector3 random_translation() {
    std::uniform_real_distribution<double> u(-10.0, 10.0);
    return Vector3(u(rng), u(rng), u(rng));
}
struct Pose { Matrix3 R; Vector3 t; };

static Matrix3 rot_of(const RepD& r) { return r.m_rotation_matrix; }
static Vector3 tr_of (const RepD& r) { return r.m_translation_vector; }
static Matrix3 rot_of(const RepG& r) { Matrix3 M; for (int i=0;i<3;++i) for (int j=0;j<3;++j) M(i,j)=CGAL::to_double(r.m_rotation_matrix(i,j)); return M; }
static Vector3 tr_of (const RepG& r) { Vector3 v; for (int i=0;i<3;++i) v(i)=CGAL::to_double(r.m_translation_vector(i)); return v; }

int main() {
    const int n_motions = 200, n_samples = 50; const double t_fixed = 0.37;
    std::vector<Pose> P0(n_motions), P1(n_motions);
    for (int i = 0; i < n_motions; ++i) { P0[i] = {random_rotation(), random_translation()}; P1[i] = {random_rotation(), random_translation()}; }
    std::vector<RepG> AG(n_motions), BG(n_motions); std::vector<RepD> AD(n_motions), BD(n_motions); std::vector<SE3> G0(n_motions), G1(n_motions);
    for (int i = 0; i < n_motions; ++i) {
        AG[i] = RepG(P0[i].t, P0[i].R); BG[i] = RepG(P1[i].t, P1[i].R);
        AD[i] = RepD(P0[i].t, P0[i].R); BD[i] = RepD(P1[i].t, P1[i].R);
        G0[i] = SE3(SO3(P0[i].R), P0[i].t); G1[i] = SE3(SO3(P1[i].R), P1[i].t);
    }
    { double dRD=0,dtD=0,dRS=0,dtS=0;
      for (int i = 0; i < 20; ++i) for (double t : {0.0,0.1,0.25,0.5,0.75,0.9,1.0}) {
          RepG g = AG[i].interpolate(BG[i], t); RepD d = AD[i].interpolate(BD[i], t);
          SE3 s = SBL::GT::T_Screw_motion<K>(G0[i], G1[i]).at(t);
          dRD = std::max(dRD, (rot_of(d)-rot_of(g)).cwiseAbs().maxCoeff()); dtD = std::max(dtD, (tr_of(d)-tr_of(g)).cwiseAbs().maxCoeff());
          dRS = std::max(dRS, (s.rotation().matrix()-rot_of(g)).cwiseAbs().maxCoeff()); dtS = std::max(dtS, (s.translation()-tr_of(g)).cwiseAbs().maxCoeff());
      }
      printf("Deviation from Rep<double,Gmpfr> (20 motions x 7 times):\n");
      printf("  Rep<double,double> : max|dR| = %.3e  max|dt| = %.3e\n", dRD, dtD);
      printf("  Screw_motion       : max|dR| = %.3e  max|dt| = %.3e\n\n", dRS, dtS); }
    double sink = 0;
    auto c0=Clock::now(); for (int i=0;i<n_motions;++i) sink += tr_of(AG[i].interpolate(BG[i], t_fixed))(0);
    auto c1=Clock::now(); for (int i=0;i<n_motions;++i) sink += tr_of(AD[i].interpolate(BD[i], t_fixed))(0);
    auto c2=Clock::now(); for (int i=0;i<n_motions;++i) sink += SBL::GT::T_Screw_motion<K>(G0[i], G1[i]).at(t_fixed).translation()(0);
    auto c3=Clock::now();
    double g1=ms(c1-c0), d1=ms(c2-c1), s1=ms(c3-c2);
    printf("Scenario 1: single query per motion, setup included\n");
    printf("  Rep<double,Gmpfr>  : %9.3f us/query\n  Rep<double,double> : %9.3f us/query\n  Screw_motion       : %9.3f us/query\n\n", g1*1000/n_motions, d1*1000/n_motions, s1*1000/n_motions);
    auto c4=Clock::now(); for (int i=0;i<n_motions;++i){ std::vector<RepG> o; o.reserve(n_samples+1); AG[i].interpolate(BG[i], n_samples, std::back_inserter(o)); sink += tr_of(o.back())(0); }
    auto c5=Clock::now(); for (int i=0;i<n_motions;++i){ std::vector<RepD> o; o.reserve(n_samples+1); AD[i].interpolate(BD[i], n_samples, std::back_inserter(o)); sink += tr_of(o.back())(0); }
    auto c6=Clock::now(); for (int i=0;i<n_motions;++i){ SBL::GT::T_Screw_motion<K> m(G0[i], G1[i]); std::vector<SE3> o; o.reserve(n_samples+1); for (int k=0;k<=n_samples;++k) o.push_back(m.at(double(k)/n_samples)); sink += o.back().translation()(0); }
    auto c7=Clock::now();
    double g2=ms(c5-c4), d2=ms(c6-c5), s2=ms(c7-c6), nev=double(n_motions)*(n_samples+1);
    printf("Scenario 2: %d samples per motion, setup amortized\n", n_samples);
    printf("  Rep<double,Gmpfr>  : %9.4f us/sample\n  Rep<double,double> : %9.4f us/sample\n  Screw_motion       : %9.4f us/sample\n\n", g2*1000/nev, d2*1000/nev, s2*1000/nev);
    printf("Ratios  Gmpfr/double (same code): x%.0f one-shot, x%.0f batched\n", g1/d1, g2/d2);
    printf("        Rep<double,double>/Screw: x%.2f one-shot, x%.2f batched\n", d1/s1, d2/s2);
    printf("[sink %g]\n", sink);
}
```

</details>

<details><summary><code>trig_precision.cpp</code></summary>

```cpp
// Accuracy and cost of sin() on a CGAL::Gmpfr, per Trigonometric_interval_kernel variant.
// Build twice: without and with -DSBL_WITH_MPFI.
#include <eigen3/Eigen/Geometry>
#include <SBL/GT/SE3_representation.hpp>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#include <CGAL/Gmpfr.h>
#include <mpfr.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
using Clock = std::chrono::steady_clock;
static mpfr_t ref;   // 1200-bit reference for sin(1/3)
static double bits(mpfr_srcptr v) {
    mpfr_t e; mpfr_init2(e, 1200); mpfr_sub(e, v, ref, MPFR_RNDN); mpfr_div(e, e, ref, MPFR_RNDN); mpfr_abs(e, e, MPFR_RNDN);
    double r = mpfr_get_d(e, MPFR_RNDN); mpfr_clear(e); return r == 0 ? 1200.0 : -std::log2(r);
}
static double bits_d(double v) { mpfr_t t; mpfr_init2(t, 1200); mpfr_set_d(t, v, MPFR_RNDN); double b = bits(t); mpfr_clear(t); return b; }
static double ns(Clock::time_point a, Clock::time_point b, long n) { return std::chrono::duration<double, std::nano>(b - a).count() / n; }

int main() {
#ifdef SBL_WITH_MPFI
    const char* v = "MPFI ";
#else
    const char* v = "boost";
#endif
    mpfr_t x; mpfr_init2(x, 1200); mpfr_init2(ref, 1200);
    mpfr_set_ui(x, 1, MPFR_RNDN); mpfr_div_ui(x, x, 3, MPFR_RNDN); mpfr_sin(ref, x, MPFR_RNDN);

    CGAL::Gmpfr third = CGAL::Gmpfr(1.0) / CGAL::Gmpfr(3.0);           // 512 bits, as in SBL
    const long N = 100000;
    CGAL::Gmpfr s = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(third);
    auto t0 = Clock::now(); for (long i = 0; i < N; ++i) s = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(third); auto t1 = Clock::now();
    printf("[%s] Get_sinus(Gmpfr): input %ld bits, output %ld bits, %.1f correct bits, %.0f ns\n",
           v, (long)third.get_precision(), (long)s.get_precision(), bits(s.fr()), ns(t0, t1, N));

    // SE(3) interpolation result under this kernel
    std::mt19937 rng(20260909); std::normal_distribution<double> g(0, 1);
    Eigen::Quaterniond q0(g(rng),g(rng),g(rng),g(rng)); q0.normalize(); Eigen::Quaterniond q1(g(rng),g(rng),g(rng),g(rng)); q1.normalize();
    using Rep = SBL::GT::T_SE3_representation<double, CGAL::Gmpfr>;
    Rep A(Eigen::Vector3d(1.3,-2.7,0.9), Eigen::Matrix3d(q0.toRotationMatrix())), B(Eigen::Vector3d(-4.1,0.55,3.2), Eigen::Matrix3d(q1.toRotationMatrix()));
    Rep o = A.interpolate(B, 0.37);
    printf("[%s] SE3 interpolate t=0.37: T = %.17g %.17g %.17g   R00 = %.17g\n", v,
           CGAL::to_double(o.m_translation_vector(0)), CGAL::to_double(o.m_translation_vector(1)), CGAL::to_double(o.m_translation_vector(2)), CGAL::to_double(o.m_rotation_matrix(0,0)));

#ifndef SBL_WITH_MPFI
    // Kernel-independent reference points: raw MPFR and libm
    mpfr_t x512; mpfr_init2(x512, 512); mpfr_set(x512, x, MPFR_RNDN);
    for (long prec : {53L, 512L, 1024L}) {
        mpfr_t c; mpfr_init2(c, prec);
        auto a = Clock::now(); for (long i = 0; i < N; ++i) mpfr_sin(c, x512, MPFR_RNDN); auto b = Clock::now();
        printf("[raw  ] mpfr_sin 512-bit arg -> %4ld-bit destination: %6.1f correct bits, %.0f ns\n", prec, bits(c), ns(a, b, N));
        mpfr_clear(c);
    }
    volatile double xd = mpfr_get_d(x512, MPFR_RNDN), sd = 0;
    auto a = Clock::now(); for (long i = 0; i < N; ++i) sd = std::sin(xd); auto b = Clock::now();
    printf("[raw  ] std::sin: %.1f correct bits, %.1f ns\n", bits_d(sd), ns(a, b, N));
#endif
}
```

</details>

<details><summary><code>gmpfr_cost.cpp</code></summary>

```cpp
// Where the per-operation cost of CGAL::Gmpfr comes from.
#include <CGAL/Gmpfr.h>
#include <mpfr.h>
#include <chrono>
#include <cmath>
#include <cstdio>
using Clock = std::chrono::steady_clock;
#define TIME(label, N, body) { auto t0 = Clock::now(); body; auto t1 = Clock::now(); \
    printf("  %-48s %8.1f ns\n", label, std::chrono::duration<double, std::nano>(t1 - t0).count() / (N)); }
int main() {
    CGAL::Gmpfr x(0.1), y(0.2);
    printf("Precision: default %ld bits; Gmpfr(double) %ld bits; Gmpfr(double)*Gmpfr(double) %ld bits\n\n",
           (long)CGAL::Gmpfr::get_default_precision(), (long)x.get_precision(), (long)(x * y).get_precision());
    const long N = 500000;
    printf("Multiply:\n");
    { volatile double a = 1.0000001, b = 0.9999999, c = 0; TIME("double a*b", N, for (long i = 0; i < N; ++i) c = a * b;) }
    for (long p : {53L, 512L}) {
        mpfr_t a, b, c; mpfr_init2(a, p); mpfr_init2(b, p); mpfr_init2(c, p);
        mpfr_set_d(a, 1.0000001, MPFR_RNDN); mpfr_set_d(b, 0.9999999, MPFR_RNDN);
        char l[64]; snprintf(l, 64, "mpfr_mul %ld bits, preallocated", p);
        TIME(l, N, for (long i = 0; i < N; ++i) mpfr_mul(c, a, b, MPFR_RNDN);)
        mpfr_clear(a); mpfr_clear(b); mpfr_clear(c);
    }
    { CGAL::Gmpfr a(1.0000001, CGAL::Gmpfr::Precision_type(53)), b(0.9999999, CGAL::Gmpfr::Precision_type(53)), c;
      TIME("CGAL::Gmpfr a*b, 53 bits", N, for (long i = 0; i < N; ++i) c = a * b;) }
    { CGAL::Gmpfr a(1.0000001), b(0.9999999), c;
      TIME("CGAL::Gmpfr a*b, 512 bits (from double)", N, for (long i = 0; i < N; ++i) c = a * b;) }
    { TIME("CGAL::Gmpfr(double) construct+destroy only", N, for (long i = 0; i < N; ++i) { CGAL::Gmpfr t(1.0000001); (void)t; }) }
    const long M = 200000;
    printf("\nsin:\n");
    { volatile double a = 0.333, s = 0; TIME("std::sin", M, for (long i = 0; i < M; ++i) s = std::sin(a);) }
    { mpfr_t a, c; mpfr_init2(a, 53); mpfr_init2(c, 53); mpfr_set_d(a, 0.333, MPFR_RNDN);
      TIME("mpfr_sin 53 bits, preallocated", M, for (long i = 0; i < M; ++i) mpfr_sin(c, a, MPFR_RNDN);) mpfr_clear(a); mpfr_clear(c); }
    TIME("one invoke_mpfr (init + sin + get_d + clear)", M, for (long i = 0; i < M; ++i) {
        mpfr_t xx; mpfr_init_set_d(xx, 0.333, MPFR_RNDN); mpfr_sin(xx, xx, MPFR_RNDD); volatile double r = mpfr_get_d(xx, MPFR_RNDD); (void)r; mpfr_clear(xx); })
}
```

</details>

