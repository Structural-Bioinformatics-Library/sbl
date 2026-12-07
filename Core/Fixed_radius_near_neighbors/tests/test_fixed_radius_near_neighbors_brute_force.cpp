// Checks T_Fixed_radius_near_neighbors_brute_force against an independent loop over the n(n-1)/2 pairs
// and against the grid: random points, several radii, coincident points, points at exactly delta,
// degenerate inputs, the order of the pairs, and the stop of the traversal.

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_brute_force.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>

#include <iostream>
#include <random>
#include <set>
#include <string>
#include <vector>

using Point = SBL::GT::T_Point_xyz<double>;
using Pairs = std::set<std::pair<unsigned, unsigned>>;
using Brute_force_finder = SBL::GT::T_Fixed_radius_near_neighbors_brute_force<double>;
using Grid_finder = SBL::GT::T_Fixed_radius_near_neighbors_grid<double>;

static_assert(SBL::GT::FixedRadiusNearNeighbors<Brute_force_finder, double>);

static Pairs reference_pairs(const std::vector<Point> &points, double delta) {
    Pairs pairs;
    for (unsigned i = 0; i < points.size(); ++i)
        for (unsigned j = i + 1; j < points.size(); ++j) {
            const double dx = points[i].x() - points[j].x(), dy = points[i].y() - points[j].y(), dz = points[i].z() - points[j].z();
            if (dx * dx + dy * dy + dz * dz < delta * delta)
                pairs.emplace(i, j);
        }
    return pairs;
}

// The pairs reported by a finder; false if a pair is reported twice, or with i >= j, or with a wrong squared distance
template <class Finder>
static bool get_pairs(Finder &finder, const std::vector<Point> &points, double delta, Pairs &pairs) {
    bool ok = true;
    finder.for_each_pair(points.size(), delta, [&](std::size_t i) { return points[i]; }, [&](unsigned i, unsigned j, double squared_distance) {
        const double dx = points[i].x() - points[j].x(), dy = points[i].y() - points[j].y(), dz = points[i].z() - points[j].z();
        if (i >= j || !pairs.emplace(i, j).second || squared_distance != dx * dx + dy * dy + dz * dz)
            ok = false;
    });
    return ok;
}

static int number_of_failures = 0;

static void check(const std::string &what, bool ok) {
    std::cout << (ok ? "OK   " : "FAIL ") << what << std::endl;
    if (!ok)
        ++number_of_failures;
}

static void compare(const std::string &label, const std::vector<Point> &points, double delta) {
    const Pairs reference = reference_pairs(points, delta);
    Brute_force_finder brute_force;
    Pairs pairs;
    const bool well_formed = get_pairs(brute_force, points, delta, pairs);
    check(label + ", delta " + std::to_string(delta) + ": " + std::to_string(reference.size()) + " pairs", well_formed && pairs == reference);
    Grid_finder grid;
    Pairs grid_pairs;
    get_pairs(grid, points, delta, grid_pairs);
    check(label + ", delta " + std::to_string(delta) + ": brute force = grid", grid_pairs == pairs);
}

static std::vector<Point> random_points(unsigned seed, unsigned n, double box) {
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(0, box);
    std::vector<Point> points;
    for (unsigned i = 0; i < n; ++i)
        points.push_back({uniform(generator), uniform(generator), uniform(generator)});
    return points;
}

int main(void) {
    // Degenerate inputs
    {
        Brute_force_finder brute_force;
        const std::vector<Point> none, one{{0, 0, 0}}, two{{0, 0, 0}, {0.5, 0, 0}};
        Pairs pairs;
        get_pairs(brute_force, none, 1., pairs);
        get_pairs(brute_force, one, 1., pairs);
        get_pairs(brute_force, two, 0., pairs);
        get_pairs(brute_force, two, -1., pairs);
        check("no pair for 0 or 1 point, or delta <= 0", pairs.empty());
    }

    // Random points: sparse, dense, large and small radii
    compare("200 points in a box of 20", random_points(1, 200, 20.), 3.);
    compare("1000 points in a box of 30", random_points(2, 1000, 30.), 4.);
    compare("1000 points in a box of 30", random_points(3, 1000, 30.), 12.);
    compare("500 points in a box of 10", random_points(4, 500, 10.), 0.5);
    compare("300 points in a box of 5", random_points(5, 300, 5.), 50.);

    // Coincident points
    compare("coincident points", std::vector<Point>(20, Point{1, 2, 3}), 1.);

    // Distance exactly delta: not reported (strict)
    compare("distance exactly delta", {{0, 0, 0}, {2, 0, 0}, {0, 1.999, 0}}, 2.);

    // The pairs by increasing i, then increasing j
    {
        const std::vector<Point> points = random_points(6, 300, 15.);
        std::vector<std::pair<unsigned, unsigned>> visited;
        Brute_force_finder().for_each_pair(points.size(), 4., [&](std::size_t i) { return points[i]; }, [&](unsigned i, unsigned j, double) { visited.emplace_back(i, j); });
        bool sorted = true;
        for (std::size_t k = 1; k < visited.size(); ++k)
            sorted = sorted && visited[k - 1] < visited[k];
        check("pairs by increasing i, then j", sorted && !visited.empty());
    }

    // Stop of the traversal at the first pair
    {
        Brute_force_finder brute_force;
        const std::vector<Point> points = random_points(7, 500, 20.);
        unsigned number_of_calls = 0;
        const bool stopped = brute_force.any_pair(points.size(), 3., [&](std::size_t i) { return points[i]; }, [&](unsigned, unsigned, double) {
            ++number_of_calls;
            return true;
        });
        check("stop at the first pair", stopped && number_of_calls == 1);
        const bool not_found = brute_force.any_pair(points.size(), 1e-6, [&](std::size_t i) { return points[i]; }, [&](unsigned, unsigned, double) { return true; });
        check("no pair: returns false", !not_found);
    }

    // operator(): the pairs of a range of points, as a vector
    {
        const std::vector<Point> points = random_points(8, 500, 20.);
        const Brute_force_finder::Pairs pairs = Brute_force_finder()(points, 3.);
        check("operator(): the pairs of the range", Pairs(pairs.begin(), pairs.end()) == reference_pairs(points, 3.) && pairs.size() == reference_pairs(points, 3.).size());
    }

    if (number_of_failures > 0) {
        std::cerr << number_of_failures << " failure(s)" << std::endl;
        return 1;
    }
    std::cout << "All the brute force tests passed." << std::endl;
    return 0;
}
