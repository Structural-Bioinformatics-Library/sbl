// test_fixed_radius_near_neighbors_grid.cpp
// Validates T_Fixed_radius_near_neighbors_grid against a brute-force O(n^2) reference.

#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <string>
#include <vector>

// ─── Minimal point type satisfying the .x() .y() .z() contract ────────────

struct TestPoint {
    double m_x, m_y, m_z;
    double x() const { return m_x; }
    double y() const { return m_y; }
    double z() const { return m_z; }
};

// ─── Brute-force O(n^2) reference ─────────────────────────────────────────

using Pairs = std::set<std::pair<unsigned, unsigned>>;

static Pairs brute_force(const std::vector<TestPoint> &pts, double delta) {
    Pairs result;
    const double d2 = delta * delta;
    for (unsigned i = 0; i < pts.size(); ++i)
        for (unsigned j = i + 1; j < pts.size(); ++j) {
            const double dx = pts[i].x() - pts[j].x();
            const double dy = pts[i].y() - pts[j].y();
            const double dz = pts[i].z() - pts[j].z();
            if (dx * dx + dy * dy + dz * dz < d2)
                result.emplace(i, j);
        }
    return result;
}

// ─── Convert hashed result to a comparable set ────────────────────────────

static Pairs to_set(
    const SBL::GT::T_Fixed_radius_near_neighbors_grid<double>::Pairs &v) {
    Pairs s;
    for (const auto &p : v) {
        if (p.first > p.second) {
            std::cerr << "FAIL: pair (" << p.first << "," << p.second
                      << ") has first > second (ordering violated)" << std::endl;
        }
        s.insert(p);
    }
    if (s.size() != v.size()) {
        std::cerr << "FAIL: hashed result contains duplicate pairs" << std::endl;
    }
    return s;
}

// Streaming must retain collecting order, pass exact squared distances, and
// stop immediately when the predicate accepts a candidate.
static bool compare_streaming(const std::string &label,
                              const std::vector<TestPoint> &pts, double delta) {
    const SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    const auto collected = checker(pts, delta);
    decltype(checker(pts, delta)) streamed;
    bool valid_distances = true;
    checker.for_each_pair(pts, delta,
                          [&](unsigned first, unsigned second, double squared_distance) {
                              streamed.emplace_back(first, second);
                              const double dx = pts[first].x() - pts[second].x();
                              const double dy = pts[first].y() - pts[second].y();
                              const double dz = pts[first].z() - pts[second].z();
                              valid_distances = valid_distances && first < second && squared_distance == dx * dx + dy * dy + dz * dz && squared_distance < delta * delta;
                          });
    if (!valid_distances || streamed != collected) {
        std::cerr << "FAIL: " << label << " changed streamed order or distances" << std::endl;
        return false;
    }

    streamed.clear();
    checker.for_each_pair(pts.size(), delta, [&](std::size_t index) -> const TestPoint & { return pts[index]; }, [&](unsigned first, unsigned second, double) { streamed.emplace_back(first, second); });
    if (streamed != collected) {
        std::cerr << "FAIL: " << label << " indexed accessor changed candidate order" << std::endl;
        return false;
    }

    if (!collected.empty()) {
        for (std::size_t stop : {std::size_t(1), (collected.size() + 1) / 2, collected.size()}) {
            streamed.clear();
            const bool stopped = checker.any_pair(pts, delta,
                                                  [&](unsigned first, unsigned second, double) {
                                                      streamed.emplace_back(first, second);
                                                      return streamed.size() == stop;
                                                  });
            if (!stopped || streamed.size() != stop || !std::equal(streamed.begin(), streamed.end(), collected.begin())) {
                std::cerr << "FAIL: " << label << " did not stop at candidate " << stop << std::endl;
                return false;
            }
            std::size_t indexed_calls = 0;
            if (!checker.any_pair(pts.size(), delta, [&](std::size_t index) -> const TestPoint & { return pts[index]; }, [&](unsigned, unsigned, double) { return ++indexed_calls == stop; }) || indexed_calls != stop) {
                std::cerr << "FAIL: " << label << " indexed traversal did not stop immediately" << std::endl;
                return false;
            }
        }
    }
    return true;
}

// ─── Test helper ──────────────────────────────────────────────────────────

static bool compare(const std::string &label,
                    const std::vector<TestPoint> &pts,
                    double delta) {
    SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    const auto hashed = checker(pts, delta);
    const Pairs hs = to_set(hashed);
    const Pairs bf = brute_force(pts, delta);

    if (hs == bf && hs.size() == hashed.size() && compare_streaming(label, pts, delta)) {
        std::cout << "PASS: " << label
                  << " (n=" << pts.size()
                  << ", delta=" << delta
                  << ", pairs=" << bf.size() << ")" << std::endl;
        return true;
    }

    // Report mismatch details
    std::cerr << "FAIL: " << label << std::endl;
    std::cerr << "  Brute-force pairs: " << bf.size() << std::endl;
    std::cerr << "  Hashed pairs:      " << hs.size() << std::endl;

    for (const auto &p : bf)
        if (!hs.count(p))
            std::cerr << "  MISSED: (" << p.first << "," << p.second << ")" << std::endl;
    for (const auto &p : hs)
        if (!bf.count(p))
            std::cerr << "  SPURIOUS: (" << p.first << "," << p.second << ")" << std::endl;
    return false;
}

// ─── Tests ────────────────────────────────────────────────────────────────

static bool test_empty() {
    SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    std::vector<TestPoint> empty;
    if (!checker(empty, 1.0).empty()) {
        std::cerr << "FAIL: empty input must return empty" << std::endl;
        return false;
    }
    std::vector<TestPoint> single{{0, 0, 0}};
    if (!checker(single, 1.0).empty()) {
        std::cerr << "FAIL: single-point input must return empty" << std::endl;
        return false;
    }
    std::cout << "PASS: empty / single-point input" << std::endl;
    return true;
}

static bool test_negative_delta() {
    SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    std::vector<TestPoint> pts{{0, 0, 0}, {0, 0, 0}};
    if (!checker(pts, -1.0).empty() || !checker(pts, 0.0).empty()) {
        std::cerr << "FAIL: non-positive delta must return empty" << std::endl;
        return false;
    }
    std::cout << "PASS: non-positive delta returns empty" << std::endl;
    return true;
}

static bool test_random(unsigned seed, unsigned n, double box, double delta,
                        const std::string &label) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(0.0, box);
    std::vector<TestPoint> pts(n);
    for (auto &p : pts)
        p = {dist(rng), dist(rng), dist(rng)};
    return compare(label, pts, delta);
}

static bool test_coincident() {
    // All points at the same location — O(n^2) intra-cell case.
    std::vector<TestPoint> pts(20, {1.0, 2.0, 3.0});
    return compare("coincident points (20 at same location)", pts, 0.5);
}

static bool test_degenerate_axes() {
    // All points share Z and Y — degenerate AABB in 2 axes.
    std::vector<TestPoint> pts;
    for (int i = 0; i < 10; ++i)
        pts.push_back({static_cast<double>(i) * 0.4, 0.0, 0.0});
    return compare("degenerate Y/Z axis (1D arrangement)", pts, 0.5);
}

static bool test_exact_boundary() {
    // Pair at distance exactly delta — must NOT be reported (strict <).
    const double delta = 1.0;
    std::vector<TestPoint> pts = {{0, 0, 0}, {delta, 0, 0}};
    SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    const auto hashed = checker(pts, delta);
    if (!hashed.empty()) {
        std::cerr << "FAIL: pair at distance exactly delta must not be reported"
                  << std::endl;
        return false;
    }
    std::cout << "PASS: pair at distance == delta is excluded (strict <)" << std::endl;
    return true;
}

static bool test_cell_boundary_points() {
    // Two points just inside and just outside the cell boundary — within delta.
    const double delta = 1.0;
    const double L = delta * (1.0 + 1e-9);
    // Place one point at the very end of cell 0 and another at the start of cell 1.
    // Their distance is L * 1e-9 < delta.
    std::vector<TestPoint> pts = {
        {L - 1e-12, 0, 0}, // near upper edge of cell 0
        {L + 1e-12, 0, 0}  // near lower edge of cell 1
    };
    // Distance ≈ 2e-12 < delta=1 → must be reported.
    return compare("cell-boundary adjacent points (dist << delta)", pts, delta);
}

static bool test_large_delta() {
    // delta >> bbox → nx=ny=nz=1 → single self-cell O(n^2) loop.
    std::vector<TestPoint> pts;
    for (int i = 0; i < 8; ++i)
        pts.push_back({static_cast<double>(i), 0, 0});
    return compare("large delta (all in one cell)", pts, 100.0);
}

static bool test_small_delta() {
    // delta << inter-point spacing → no pairs.
    std::vector<TestPoint> pts;
    for (int i = 0; i < 8; ++i)
        pts.push_back({static_cast<double>(i) * 10.0, 0, 0});
    return compare("small delta (no pairs expected)", pts, 0.01);
}

static bool test_no_duplicates_random(unsigned seed) {
    // Verify hashed output has no duplicate pairs.
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> d(0.0, 5.0);
    std::vector<TestPoint> pts(50);
    for (auto &p : pts)
        p = {d(rng), d(rng), d(rng)};

    SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    const auto hashed = checker(pts, 1.5);
    const std::set<std::pair<unsigned, unsigned>> s(hashed.begin(), hashed.end());
    if (s.size() != hashed.size()) {
        std::cerr << "FAIL: hashed result contains " << (hashed.size() - s.size())
                  << " duplicate pairs" << std::endl;
        return false;
    }
    std::cout << "PASS: no duplicate pairs (n=50, seed=" << seed << ")" << std::endl;
    return true;
}

static bool test_streaming_boundaries_and_lifecycle() {
    const double inside = std::nextafter(1.0, 0.0);
    const double outside = std::nextafter(1.0, std::numeric_limits<double>::infinity());
    for (double distance : {inside, 1.0, outside})
        if (!compare("one-ULP cutoff", {{0, 0, 0}, {distance, 0, 0}}, 1.0))
            return false;

    const std::vector<TestPoint> ordered = {
        {2.25, -2.0, 0.0}, {0.0, -2.0, 0.0}, {0.25, -2.0, 0.0}, {1.25, -2.0, 0.0}, {1.5, -2.0, 0.0}, {2.5, -2.0, 0.0}, {-0.5, -2.0, 0.0}};
    const SBL::GT::T_Fixed_radius_near_neighbors_grid<double> checker;
    // Frozen dense-cell order from the original collecting implementation.
    const SBL::GT::T_Fixed_radius_near_neighbors_grid<double>::Pairs expected = {
        {1, 2}, {1, 6}, {2, 6}, {3, 4}, {0, 4}, {0, 5}};
    if (checker(ordered, 1.0) != expected || !compare("negative coordinates and dense cell order", ordered, 1.0)) {
        std::cerr << "FAIL: collecting traversal changed original dense-cell order" << std::endl;
        return false;
    }

    // Extents exceed the dense-cell budget in three dimensions without using
    // huge allocations. Nearby pairs exercise sparse intra- and inter-cell paths.
    const std::vector<TestPoint> sparse = {
        {-1000.0, -1000.0, -1000.0}, {-999.5, -1000.0, -1000.0}, {1000.0, 1000.0, 1000.0}, {999.75, 1000.0, 1000.0}, {-998.75, -1000.0, -1000.0}, {0.0, 0.0, 0.0}};
    if (!compare("sparse fallback and early termination", sparse, 1.0))
        return false;

    for (double delta : {0.0, -1.0, 0.5, 2.0, 1.0})
        if (!compare_streaming("changed input and delta", ordered, delta) || !compare_streaming("empty stream", {}, delta) || !compare_streaming("single point stream", {{-2, -3, -4}}, delta))
            return false;

    bool nested_checked = false;
    bool nested_ok = true;
    std::size_t outer_calls = 0;
    const bool found = checker.any_pair(ordered, 1.0,
                                        [&](unsigned, unsigned, double) {
                                            ++outer_calls;
                                            if (!nested_checked) {
                                                nested_checked = true;
                                                std::size_t inner_calls = 0;
                                                nested_ok = checker.any_pair(sparse, 1.0,
                                                                             [&](unsigned, unsigned, double) { return ++inner_calls == 1; });
                                                nested_ok = nested_ok && inner_calls == 1;
                                            }
                                            return false;
                                        });
    if (found || !nested_checked || !nested_ok || outer_calls != expected.size()) {
        std::cerr << "FAIL: nested const query changed outer traversal" << std::endl;
        return false;
    }
    return true;
}

// ─── main ─────────────────────────────────────────────────────────────────

int main() {
    bool ok = true;

    ok &= test_empty();
    ok &= test_negative_delta();
    ok &= test_coincident();
    ok &= test_degenerate_axes();
    ok &= test_exact_boundary();
    ok &= test_cell_boundary_points();
    ok &= test_large_delta();
    ok &= test_small_delta();
    ok &= test_streaming_boundaries_and_lifecycle();

    // Randomised brute-force cross-checks — deterministic seeds.
    ok &= test_random(42, 30, 5.0, 1.0, "random n=30  box=5  delta=1.0  seed=42");
    ok &= test_random(123, 50, 5.0, 0.8, "random n=50  box=5  delta=0.8  seed=123");
    ok &= test_random(999, 100, 10.0, 1.5, "random n=100 box=10 delta=1.5  seed=999");
    ok &= test_random(7, 20, 2.0, 0.5, "random n=20  box=2  delta=0.5  seed=7");
    ok &= test_random(314, 200, 20.0, 2.0, "random n=200 box=20 delta=2.0  seed=314");
    // Dense case: many pairs — tests intra-cell and cross-cell correctness.
    ok &= test_random(555, 80, 3.0, 1.8, "dense n=80   box=3  delta=1.8  seed=555");

    ok &= test_no_duplicates_random(42);
    ok &= test_no_duplicates_random(1234);

    if (!ok) {
        std::cerr << "FAIL: one or more collision-check tests failed." << std::endl;
        return -1;
    }
    std::cout << "All collision check tests passed." << std::endl;
    return 0;
}
