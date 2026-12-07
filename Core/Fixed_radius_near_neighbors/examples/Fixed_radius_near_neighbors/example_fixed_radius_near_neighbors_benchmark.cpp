// Compares the running times of the finders, writing a CSV file (not run by ctest: a few minutes).
//
// Static: one query on fixed points, for the grid, the kd-tree (epsilon = 1 and 3), the Verlet list (its
// first query, which builds the list) and the brute force (the n(n-1)/2 pairs), for delta = 8 and 12 angstroms.
// Dynamic: a sequence of queries on points moving by a small random step (of length uniform in
// [0, amplitude], in a uniform direction), for the grid (which rebuilds its cells at each query) and the
// Verlet list (which rebuilds its list when a point has moved by more than skin / 2), for several
// amplitudes of the steps and skins, for delta = 8 angstroms.
//
// The points are random points at the density of a protein with its hydrogens (0.1 atom per cubic
// angstrom), and, if a PDB file is given, its atoms. The visitor only counts the pairs: the times are
// those of the finders alone, a potential energy adding the cost of its terms.
//
// Usage: example_fixed_radius_near_neighbors_benchmark.exe [-o file.csv] [-p file.pdb] [--quick]

#include <SBL/GT/Fixed_radius_near_neighbors.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_brute_force.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_grid.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_kd_tree.hpp>
#include <SBL/GT/Fixed_radius_near_neighbors_Verlet_list.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using Point = SBL::GT::T_Point_xyz<double>;
using Brute_force = SBL::GT::T_Fixed_radius_near_neighbors_brute_force<double>;
using Grid = SBL::GT::T_Fixed_radius_near_neighbors_grid<double>;
using Kd_tree = SBL::GT::T_Fixed_radius_near_neighbors_kd_tree<double>;
using Verlet_list = SBL::GT::T_Fixed_radius_near_neighbors_Verlet_list<double>;

// n random points in a cube, at the density of a protein with its hydrogens
static std::vector<Point> random_points(unsigned n, unsigned seed) {
    const double side = std::cbrt(n / 0.1);
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(0., side);
    std::vector<Point> points(n);
    for (Point &p : points)
        p = Point{uniform(generator), uniform(generator), uniform(generator)};
    return points;
}

// The atoms (ATOM and HETATM records) of a PDB file
static std::vector<Point> pdb_points(const std::string &file_name) {
    std::ifstream in(file_name);
    std::vector<Point> points;
    for (std::string line; std::getline(in, line);)
        if (line.size() >= 54 && (line.compare(0, 4, "ATOM") == 0 || line.compare(0, 6, "HETATM") == 0))
            points.push_back(Point{std::stod(line.substr(30, 8)), std::stod(line.substr(38, 8)), std::stod(line.substr(46, 8))});
    return points;
}

static double seconds_since(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// The median time of a query, repeated until 0.3 s (at least 3 times), or once if it takes more than 2 s;
// the query returns its number of pairs
static double median_time(const std::function<std::size_t(void)> &query, std::size_t &pairs) {
    std::vector<double> times;
    double total = 0.;
    while (times.size() < 50) {
        const auto start = std::chrono::steady_clock::now();
        pairs = query();
        times.push_back(seconds_since(start));
        total += times.back();
        if (times.back() > 2. || (times.size() >= 3 && total > 0.3))
            break;
    }
    std::sort(times.begin(), times.end());
    return times[times.size() / 2];
}

// The number of pairs closer than delta found by a finder
template <class Finder>
static std::size_t count_pairs(Finder &finder, const std::vector<Point> &points, double delta) {
    std::size_t pairs = 0;
    finder.for_each_pair(points.size(), delta, [&](std::size_t i) { return points[i]; }, [&](unsigned, unsigned, double) { ++pairs; });
    return pairs;
}

struct Row {
    std::string scenario, system;
    std::size_t n;
    double delta;
    std::string method;
    double parameter; // epsilon of the kd-tree, skin of the Verlet list
    double amplitude; // dynamic: the maximum displacement of a point at each step
    unsigned steps;
    double time; // static: of one query; dynamic: of all the steps
    std::size_t pairs; // static: of the query; dynamic: summed over the steps
    unsigned builds;  // of the Verlet list
};

static void print(std::ostream &out, const Row &row) {
    out << row.scenario << "," << row.system << "," << row.n << "," << row.delta << "," << row.method << "," << row.parameter << ","
        << row.amplitude << "," << row.steps << "," << row.time << "," << row.pairs << "," << row.builds << std::endl;
}

static void static_benchmark(const std::string &system, const std::vector<Point> &points, double delta, std::vector<Row> &rows) {
    const std::size_t n = points.size();
    std::size_t reference = 0, pairs = 0;
    auto add = [&](const std::string &method, double parameter, double time, unsigned builds) {
        rows.push_back(Row{"static", system, n, delta, method, parameter, 0., 1, time, pairs, builds});
        std::cout << "static  " << system << " n " << n << " delta " << delta << " " << method << " " << parameter << ": " << time << " s, "
                  << pairs << " pairs" << (pairs == reference ? "" : "  MISMATCH") << std::endl;
    };

    Grid grid;
    const double grid_time = median_time([&] { return count_pairs(grid, points, delta); }, pairs);
    reference = pairs;
    add("grid", 0., grid_time, 0);

    Brute_force brute_force;
    add("brute_force", 0., median_time([&] { return count_pairs(brute_force, points, delta); }, pairs), 0);

    for (double epsilon : {1., 3.}) {
        Kd_tree kd_tree(epsilon);
        add("kd_tree", epsilon, median_time([&] { return count_pairs(kd_tree, points, delta); }, pairs), 0);
    }

    // The first query of a Verlet list: the build of its list (radius delta + skin), then the filter
    for (double skin : {0.5, 1., 2.})
        add("Verlet_list", skin, median_time([&] {
                Verlet_list verlet_list(skin);
                return count_pairs(verlet_list, points, delta);
            }, pairs),
            1);
}

// The points move along a random walk: at each step, each point by a length uniform in [0, amplitude], in
// a uniform direction (a normalized gaussian vector), with the same seed for all the finders
template <class Finder>
static double run_trajectory(Finder &finder, const std::vector<Point> &start, double delta, double amplitude, unsigned steps, std::size_t &pairs) {
    std::vector<Point> points = start;
    std::mt19937 generator(17);
    std::normal_distribution<double> gaussian(0., 1.);
    std::uniform_real_distribution<double> length(0., amplitude);
    double time = 0.;
    pairs = 0;
    for (unsigned step = 0; step < steps; ++step) {
        for (Point &p : points) {
            const double ux = gaussian(generator), uy = gaussian(generator), uz = gaussian(generator);
            const double scale = length(generator) / std::sqrt(ux * ux + uy * uy + uz * uz);
            p = Point{p.x() + scale * ux, p.y() + scale * uy, p.z() + scale * uz};
        }
        const auto start_time = std::chrono::steady_clock::now();
        pairs += count_pairs(finder, points, delta);
        time += seconds_since(start_time);
    }
    return time;
}

static void dynamic_benchmark(const std::string &system, const std::vector<Point> &points, double delta, unsigned steps, std::vector<Row> &rows) {
    const std::size_t n = points.size();
    for (double amplitude : {0.01, 0.05, 0.2}) {
        std::size_t reference = 0, pairs = 0;
        Grid grid;
        const double grid_time = run_trajectory(grid, points, delta, amplitude, steps, reference);
        rows.push_back(Row{"dynamic", system, n, delta, "grid", 0., amplitude, steps, grid_time, reference, steps});
        std::cout << "dynamic " << system << " n " << n << " delta " << delta << " amplitude " << amplitude << " grid: " << grid_time << " s" << std::endl;

        for (double skin : {0.5, 1., 2.}) {
            Verlet_list verlet_list(skin);
            const double time = run_trajectory(verlet_list, points, delta, amplitude, steps, pairs);
            rows.push_back(Row{"dynamic", system, n, delta, "Verlet_list", skin, amplitude, steps, time, pairs, verlet_list.get_number_of_builds()});
            std::cout << "dynamic " << system << " n " << n << " delta " << delta << " amplitude " << amplitude << " Verlet_list " << skin << ": "
                      << time << " s, " << verlet_list.get_number_of_builds() << " builds" << (pairs == reference ? "" : "  MISMATCH") << std::endl;
        }
    }
}

int main(int argc, char *argv[]) {
    std::string output = "fixed-radius-near-neighbors-benchmark.csv", pdb;
    bool quick = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-o" && i + 1 < argc)
            output = argv[++i];
        else if (arg == "-p" && i + 1 < argc)
            pdb = argv[++i];
        else if (arg == "--quick")
            quick = true;
        else {
            std::cerr << "Usage: " << argv[0] << " [-o file.csv] [-p file.pdb] [--quick]" << std::endl;
            return 1;
        }
    }

    // The systems: random points, and the atoms of the PDB file
    std::vector<std::pair<std::string, std::vector<Point>>> static_systems, dynamic_systems;
    for (unsigned n : quick ? std::vector<unsigned>{1000} : std::vector<unsigned>{1000, 10000, 100000})
        static_systems.emplace_back("random", random_points(n, n));
    dynamic_systems.emplace_back("random", random_points(quick ? 1000 : 10000, 1));
    if (!pdb.empty()) {
        const std::vector<Point> atoms = pdb_points(pdb);
        if (atoms.empty()) {
            std::cerr << "No atom in " << pdb << std::endl;
            return 1;
        }
        const std::string name = pdb.substr(pdb.find_last_of('/') + 1);
        static_systems.emplace_back(name, atoms);
        dynamic_systems.emplace_back(name, atoms);
    }
    const unsigned steps = quick ? 20 : 200;

    std::vector<Row> rows;
    for (double delta : {8., 12.})
        for (const auto &[system, points] : static_systems)
            static_benchmark(system, points, delta, rows);
    for (const auto &[system, points] : dynamic_systems)
        dynamic_benchmark(system, points, 8., steps, rows);

    std::ofstream out(output);
    out << "scenario,system,n,delta,method,parameter,amplitude,steps,time,pairs,builds" << std::endl;
    for (const Row &row : rows)
        print(out, row);
    std::cout << "Wrote " << output << std::endl;
    return 0;
}
