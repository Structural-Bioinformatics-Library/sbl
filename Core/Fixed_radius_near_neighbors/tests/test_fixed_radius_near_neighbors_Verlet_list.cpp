// Checks T_Fixed_radius_near_neighbors_Verlet_list against the n(n-1)/2 pairs along a sequence of
// small random displacements: the pairs at each step, and a rebuild exactly when a point has
// moved by more than skin / 2 since the last build, or when delta, the number of points change,
// or after invalidate(). With the grid and with the kd-tree as list builders.

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_kd_tree.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_Verlet_list.hpp>

#include <algorithm>
#include <iostream>
#include <random>
#include <set>
#include <string>
#include <vector>

using Point = SBL::GT::T_Point_xyz<double>;
using Pairs = std::set<std::pair<unsigned, unsigned>>;
using Verlet_list_grid = SBL::GT::T_Fixed_radius_near_neighbors_Verlet_list<double>;
using Verlet_list_kd_tree = SBL::GT::T_Fixed_radius_near_neighbors_Verlet_list<double, SBL::GT::T_Fixed_radius_near_neighbors_kd_tree<double>>;

static_assert(SBL::GT::FixedRadiusNearNeighbors<Verlet_list_grid, double>);
static_assert(SBL::GT::FixedRadiusNearNeighbors<Verlet_list_kd_tree, double>);

static double squared_distance(const Point &p, const Point &q) {
    const double dx = p.x() - q.x(), dy = p.y() - q.y(), dz = p.z() - q.z();
    return dx * dx + dy * dy + dz * dz;
}

static Pairs brute_force(const std::vector<Point> &points, double delta) {
    Pairs pairs;
    for (unsigned i = 0; i < points.size(); ++i)
        for (unsigned j = i + 1; j < points.size(); ++j)
            if (squared_distance(points[i], points[j]) < delta * delta)
                pairs.emplace(i, j);
    return pairs;
}

// The pairs reported by the finder; false if a pair is reported twice, or with i >= j, or with a wrong squared distance
template <class Finder>
static bool get_pairs(Finder &finder, const std::vector<Point> &points, double delta, Pairs &pairs) {
    bool ok = true;
    finder.for_each_pair(points.size(), delta, [&](std::size_t i) { return points[i]; }, [&](unsigned i, unsigned j, double d2) {
        if (i >= j || !pairs.emplace(i, j).second || d2 != squared_distance(points[i], points[j]))
            ok = false;
    });
    return ok;
}

static int number_of_failures = 0;

static void check(const std::string &what, bool ok) {
    if (!ok) {
        std::cout << "FAIL " << what << std::endl;
        ++number_of_failures;
    }
}

static std::vector<Point> random_points(std::mt19937 &generator, unsigned n, double box) {
    std::uniform_real_distribution<double> uniform(0, box);
    std::vector<Point> points;
    for (unsigned i = 0; i < n; ++i)
        points.push_back({uniform(generator), uniform(generator), uniform(generator)});
    return points;
}

// One query: the pairs must be those of the brute force, and the list rebuilt iff expected
template <class Finder>
static void step(const std::string &label, Finder &finder, const std::vector<Point> &points, double delta, bool rebuild_expected) {
    const unsigned builds = finder.get_number_of_builds();
    Pairs pairs;
    const bool well_formed = get_pairs(finder, points, delta, pairs);
    check(label + ": pairs", well_formed && pairs == brute_force(points, delta));
    check(label + (rebuild_expected ? ": rebuild expected" : ": no rebuild expected"), (finder.get_number_of_builds() == builds + 1) == rebuild_expected);
}

template <class Finder>
static void test_sequence(const std::string &name, unsigned seed, double skin) {
    std::mt19937 generator(seed);
    const double delta = 4.;
    std::vector<Point> points = random_points(generator, 1000, 30.), reference = points;
    Finder finder(skin);

    step(name + ", first query", finder, points, delta, true);
    step(name + ", same points", finder, points, delta, false);

    // Small displacements: the rebuilds follow the largest displacement since the last build
    std::uniform_real_distribution<double> move(-0.05, 0.05);
    unsigned number_of_rebuilds = 0;
    for (int k = 0; k < 40; ++k) {
        for (Point &p : points)
            p = {p.x() + move(generator), p.y() + move(generator), p.z() + move(generator)};
        double largest = 0;
        for (std::size_t i = 0; i < points.size(); ++i)
            largest = std::max(largest, squared_distance(points[i], reference[i]));
        const bool rebuild = largest > skin * skin / 4;
        if (rebuild) {
            reference = points;
            ++number_of_rebuilds;
        }
        step(name + ", step " + std::to_string(k), finder, points, delta, rebuild);
    }
    check(name + ": some steps without rebuild", skin == 0 || number_of_rebuilds < 40);
    std::cout << name << ", skin " << skin << ": " << number_of_rebuilds << " rebuilds in 40 steps, list of " << finder.get_list_size() << " pairs" << std::endl;

    // Other delta, other number of points, invalidate
    step(name + ", other delta", finder, points, 5., true);
    step(name + ", same delta again", finder, points, 5., false);
    points.pop_back();
    step(name + ", one point less", finder, points, 5., true);
    finder.invalidate();
    step(name + ", after invalidate", finder, points, 5., true);
}

int main(void) {
    test_sequence<Verlet_list_grid>("grid builder", 1, 1.);
    test_sequence<Verlet_list_grid>("grid builder", 2, 2.);
    test_sequence<Verlet_list_grid>("grid builder", 3, 0.);
    test_sequence<Verlet_list_kd_tree>("kd-tree builder", 4, 1.);

    // Degenerate inputs
    {
        Verlet_list_grid verlet_list(1.);
        const std::vector<Point> none, one{{0, 0, 0}}, two{{0, 0, 0}, {0.5, 0, 0}};
        Pairs pairs;
        get_pairs(verlet_list, none, 1., pairs);
        get_pairs(verlet_list, one, 1., pairs);
        get_pairs(verlet_list, two, 0., pairs);
        check("no pair for 0 or 1 point, or delta <= 0", pairs.empty() && verlet_list.get_number_of_builds() == 0);
    }

    // Stop of the traversal at the first pair
    {
        std::mt19937 generator(5);
        const std::vector<Point> points = random_points(generator, 500, 20.);
        Verlet_list_grid verlet_list(1.);
        unsigned number_of_calls = 0;
        const bool stopped = verlet_list.any_pair(points.size(), 3., [&](std::size_t i) { return points[i]; }, [&](unsigned, unsigned, double) {
            ++number_of_calls;
            return true;
        });
        check("stop at the first pair", stopped && number_of_calls == 1);
    }

    // operator(): the pairs of a range of points, as a vector
    {
        std::mt19937 generator(6);
        const std::vector<Point> points = random_points(generator, 500, 20.);
        Verlet_list_grid verlet_list(1.);
        const Verlet_list_grid::Pairs pairs = verlet_list(points, 3.);
        check("operator(): the pairs of the range", Pairs(pairs.begin(), pairs.end()) == brute_force(points, 3.) && pairs.size() == brute_force(points, 3.).size());
    }

    if (number_of_failures > 0) {
        std::cerr << number_of_failures << " failure(s)" << std::endl;
        return 1;
    }
    std::cout << "All the Verlet list tests passed." << std::endl;
    return 0;
}
